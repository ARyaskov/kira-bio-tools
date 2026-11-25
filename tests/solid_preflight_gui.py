import argparse
from contextlib import ExitStack, closing
from hashlib import sha256
import http.client
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import tempfile
import threading

from solid_alignment_gui import PAIRS_PER_BATCH, READ_LENGTH, make_paired_fixture, run
from solid_server_gui import start, text, wait_for


def make_alternate_reference(reference):
    alternate = reference.with_name("alternate.fa")
    lines = reference.read_bytes().splitlines(keepends=True)
    for offset, line in enumerate(lines):
        if len(line) == 81 and all(base in b"ACGT" for base in line[:80]):
            lines[offset] = (b"C" if line.startswith(b"A") else b"A") + line[1:]
            break
    else:
        raise AssertionError("Fixture has no line of unambiguous bases")
    alternate.write_bytes(b"".join(lines))
    assert reference.stat().st_size == alternate.stat().st_size
    return alternate


def check_preflight(cli, gui, folder, jobs, reference, index, wrong_reference, wrong_index, whole, env):
    combined = folder / "combined.vcf"
    server_log = folder / "server.log"
    requests = []
    lock = threading.Lock()
    with ExitStack() as stack:
        server = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", combined,
                               "--listen", "127.0.0.1:0", "--workers", "3"], env, server_log)
        address = wait_for("coordinator to listen", lambda: re.search(r"listening on (127\.0\.0\.1:\d+)",
                           text(server_log)), [(server, server_log)])[1]

        class Proxy(BaseHTTPRequestHandler):
            def log_message(self, *_args):
                pass

            def forward(self):
                headers = {name: value for name, value in self.headers.items()
                           if name.lower() not in {"host", "connection", "accept-encoding"}}
                body = self.rfile.read(int(self.headers.get("Content-Length", "0")))
                worker, route = self.path.removeprefix("/v1/workers/").split("/", 1)
                with closing(http.client.HTTPConnection(address, timeout=15)) as connection:
                    connection.request(self.command, self.path, body, headers)
                    reply = connection.getresponse()
                    payload = reply.read()
                with lock:
                    requests.append((worker, self.command, route, reply.status))
                if reply.status == 200:
                    payload = self.change_response(worker, route, payload)
                self.send_response(reply.status)
                self.send_header("Content-Length", str(len(payload)))
                self.end_headers()
                self.wfile.write(payload)

            def change_response(self, worker, route, payload):
                if version_and_parameters.is_set() and worker == "0" and route == "assignment":
                    assignment = json.loads(payload)
                    assignment["preflight"]["kira_bt_version"] = "999.0.0"
                    return json.dumps(assignment).encode()
                if version_and_parameters.is_set() and worker == "1" and route == "files/alignment.json":
                    manifest = json.loads(payload)
                    assert manifest["settings"]["mpileup_max_depth"] == 12
                    manifest["settings"]["mpileup_max_depth"] = 13
                    return json.dumps(manifest).encode()
                return payload

            do_GET = do_POST = do_PUT = forward

        version_and_parameters = threading.Event()
        proxy = ThreadingHTTPServer(("127.0.0.1", 0), Proxy)
        threading.Thread(target=proxy.serve_forever, daemon=True).start()
        stack.callback(proxy.server_close)
        stack.callback(proxy.shutdown)

        def client(worker, label, fasta, kiraidx):
            profile = folder / label
            profile.mkdir()
            settings = dict(server_url=f"http://127.0.0.1:{proxy.server_port}", reference_path=str(fasta),
                            index_path=str(kiraidx), executable_path=str(cli), worker_index=str(worker),
                            server_work_directory=str(profile), verbose=True)
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            client_env = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
            return start(stack, [gui, "--start"], client_env, profile / "process.log"), profile

        def require_result(client, status, expected_error=None):
            child, profile = client
            history = profile / "history.json"
            log = profile / "client.log"
            wait_for(f"{profile.name} result", history.is_file, [(child, log), (server, server_log)])
            assert json.loads(text(history))[0]["status"] == status, text(log)
            if expected_error is not None:
                error = next((line for line in text(log).splitlines() if expected_error in line.lower()), None)
                assert error, text(log)
                assert "Computation limits:" not in text(log), text(log)
                print(f"{profile.name}: {error}", flush=True)
                return error

        version_and_parameters.set()
        version = client(0, "wrong-version", reference, index)
        parameters = client(1, "wrong-parameters", reference, index)
        version_error = require_result(version, "Failed", "kira-bt version does not match")
        assert 'Expected kira-bt 999.0.0, found "kira-bt ' in version_error, version_error
        require_result(parameters, "Failed", "solid parameters do not match")
        for child, _ in (version, parameters):
            child.terminate()
            child.wait(timeout=10)
        version_and_parameters.clear()

        fasta = client(0, "wrong-reference", wrong_reference, index)
        kiraidx = client(1, "wrong-index", reference, wrong_index)
        local_reference = folder / "client-reference.fa"
        local_index = folder / "client-index.kiraidx"
        shutil.copyfile(reference, local_reference)
        shutil.copyfile(index, local_index)
        valid = client(2, "valid", local_reference, local_index)
        assert len({child.pid for child, _ in (fasta, kiraidx, valid)}) == 3
        require_result(fasta, "Failed", "reference fasta does not match")
        require_result(kiraidx, "Failed", "alignment index does not match")
        require_result(valid, "Completed")
        valid_log = text(valid[1] / "client.log")
        for stage in ("alignment", "pileup"):
            assert valid_log.index(f"Verified {stage} inputs and parameters") < valid_log.index(f"Claimed {stage} job")
        wait_for("coordinator to publish VCF", combined.is_file, [(server, server_log)])
        assert all(child.poll() is None for child, _ in (fasta, kiraidx, valid))

    (folder / "requests.json").write_text(json.dumps(requests, indent=2), encoding="utf-8")
    assert not [(worker, method, route, status) for worker, method, route, status in requests
                if worker in {"0", "1"} and method in {"POST", "PUT"}], requests
    assert any(worker == "2" and route.startswith("alignment/results/") and status == 204
               for worker, _, route, status in requests), requests
    assert any(worker == "2" and route.startswith("results/") and status == 204
               for worker, _, route, status in requests), requests
    actual = combined.read_bytes()
    assert actual == whole.read_bytes(), "The preflight-validated VCF differs from ordinary SOLID"
    print(f"Three GUI processes tested. Invalid workers made no claims or uploads. "
          f"Valid worker finished. VCF SHA-256 {sha256(actual).hexdigest()}.")


def main():
    parser = argparse.ArgumentParser()
    for flag in ("cli", "gui", "index-builder", "workdir"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args()
    cli, gui, index_builder = (path.resolve(strict=True) for path in (args.cli, args.gui, args.index_builder))
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-preflight-gui-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=secrets.token_hex(24), KIRA_BT_NO_PROGRESS="1",
               KIRA_SOLID_ALIGN_THREADS="1", TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    env.pop("KIRA_SOLID_DUMP_BAM", None)

    reference, reads = make_paired_fixture(folder, job_count=2)
    wrong_reference = make_alternate_reference(reference)
    index, wrong_index = (fasta.with_suffix(".kiraidx") for fasta in (reference, wrong_reference))
    for fasta, kiraidx in ((reference, index), (wrong_reference, wrong_index)):
        run([index_builder, "index", fasta, "-o", kiraidx, "-x", "short"], env, kiraidx.with_suffix(".log"))
    assert sha256(index.read_bytes()).digest() != sha256(wrong_index.read_bytes()).digest()

    options = ["--aligner-ref", reference, "--aligner-index", index, "--aligner-r1", reads[0],
               "--aligner-r2", reads[1], "--aligner-batch", str(2 * READ_LENGTH * PAIRS_PER_BATCH),
               "--threads", "1", "--window-mb", "1", "--call", "--mpileup-max-depth", "12",
               "--mpileup-annotate", "AD,DP", "--mpileup-nm-weight", "off", "--mpileup-indel-realign", "off"]
    whole = folder / "ordinary.vcf"
    jobs = folder / "jobs"
    run([cli, "solid", *options, "-o", whole], env, folder / "ordinary.log")
    assert any(line and not line.startswith("#") for line in text(whole).splitlines())
    run([cli, "solid-jobs", "prepare", "--jobs", jobs, "--batches-per-job", "1", *options,
         "-o", folder / "unused.vcf"], env, folder / "prepare.log")
    check_preflight(cli, gui, folder, jobs, reference, index, wrong_reference, wrong_index, whole, env)


if __name__ == "__main__":
    main()
