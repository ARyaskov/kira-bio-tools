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
import tempfile
import threading
import time

from solid_alignment_gui import PAIRS_PER_BATCH, READ_LENGTH, make_paired_fixture, run
from solid_server_gui import start, text, wait_for


WORKERS = 3
JOBS = 4
TARGET = 3
WAIT_CLAIM = b'{"task":null,"lease":null,"ttl_seconds":null}'


def upload(address, worker, job, payload, headers, status):
    with closing(http.client.HTTPConnection(address, timeout=10)) as connection:
        connection.request("PUT", f"/v1/workers/{worker}/alignment/results/{job}", payload, headers)
        reply = connection.getresponse()
        assert reply.status == status, (reply.status, reply.read())


def check_recovery(cli, gui, folder, jobs, reference, whole, env):
    combined = folder / "combined.vcf"
    stalled = threading.Event()
    renewed = threading.Event()
    recover = threading.Event()
    unblock = threading.Event()
    begin_pileup = threading.Event()
    coordinator_unavailable = threading.Event()
    state_lock = threading.Lock()
    accepted = {}
    previous_lease = {}

    with ExitStack() as stack:
        def launch_server(label):
            log = folder / f"{label}.log"
            command = [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", combined, "--workers",
                       str(WORKERS), "--listen", "127.0.0.1:0", "--alignment-lease-seconds", "4"]
            server = start(stack, command, env, log)
            listening = wait_for("coordinator to listen",
                                 lambda: re.search(r"listening on (127\.0\.0\.1:\d+)", text(log)), [(server, log)])
            return server, log, listening[1]

        server, server_log, address = launch_server("server")

        class Proxy(BaseHTTPRequestHandler):
            def log_message(self, *_args):
                pass

            def respond(self, status, payload):
                try:
                    self.send_response(status)
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)
                except ConnectionError:
                    pass

            def forward(self):
                worker, _, route = self.path.removeprefix("/v1/workers/").partition("/")
                worker = int(worker) if worker.isdecimal() else None
                with state_lock:
                    first_results = set(accepted) - {TARGET}
                    already_worked = any(owner == worker for owner, _ in accepted.values())
                if (route == "alignment/claim" and already_worked and not recover.is_set()
                        and (worker != 0 or len(first_results) < WORKERS)):
                    self.respond(200, WAIT_CLAIM)
                    return
                if route == "pileup/claim" and not begin_pileup.is_set():
                    self.respond(200, WAIT_CLAIM)
                    return
                headers = {name: value for name, value in self.headers.items()
                           if name.lower() not in {"host", "connection", "accept-encoding"}}
                lease_headers = {name: self.headers[name] for name in
                                 ("Authorization", "X-Kira-Solid-Batch", "X-Kira-Solid-Lease")
                                 if self.headers.get(name)}
                if worker == 0 and route == f"alignment/reads/{TARGET}/1":
                    previous_lease.update(lease_headers)
                    stalled.set()
                    unblock.wait(30)
                body = self.rfile.read(int(self.headers.get("Content-Length", "0")))
                try:
                    with closing(http.client.HTTPConnection(address, timeout=15)) as connection:
                        connection.request(self.command, self.path, body, headers)
                        reply = connection.getresponse()
                        payload = reply.read()
                except OSError:
                    coordinator_unavailable.set()
                    self.respond(503, b"coordinator restarting")
                    return
                if reply.status == 204:
                    if worker == 0 and route == f"alignment/renew/{TARGET}":
                        renewed.set()
                    if route.startswith("alignment/results/"):
                        job = int(route.rsplit("/", 1)[1])
                        with state_lock:
                            accepted[job] = worker, lease_headers
                self.respond(reply.status, payload)

            do_GET = do_POST = do_PUT = do_DELETE = forward

        proxy = ThreadingHTTPServer(("127.0.0.1", 0), Proxy)
        threading.Thread(target=proxy.serve_forever, daemon=True).start()
        stack.callback(proxy.server_close)
        stack.callback(proxy.shutdown)
        stack.callback(unblock.set)

        def launch_client(worker):
            directory = folder / f"client-{worker}"
            directory.mkdir()
            settings = dict(server_url=f"http://127.0.0.1:{proxy.server_port}",
                            reference_path=str(reference), executable_path=str(cli),
                            worker_index=str(worker), verbose=True, server_work_directory=str(directory))
            (directory / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            process = start(stack, [gui, "--start"], dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(directory)),
                            directory / "process.log")
            return process, directory / "client.log"

        clients = [launch_client(0)]
        wait_for("first client to contribute", lambda: 0 in accepted, [*clients, (server, server_log)])
        clients.extend(launch_client(worker) for worker in range(1, WORKERS))
        wait_for("first client to download its second job", stalled.is_set, [*clients, (server, server_log)])
        wait_for("server to renew the stalled lease", renewed.is_set, [*clients, (server, server_log)])
        assert {owner for owner, _ in accepted.values()} == set(range(WORKERS)), accepted
        missing = jobs / "aligned" / f"{TARGET:08}.bam"
        assert not missing.exists()

        clients[0][0].terminate()
        clients[0][0].wait(timeout=10)
        recover.set()
        survivors = clients[1:]
        wait_for("a survivor to submit the interrupted job", lambda: TARGET in accepted,
                 [*survivors, (server, server_log)])
        unblock.set()
        owner, receipt = accepted[TARGET]
        assert owner in (1, 2) and receipt["X-Kira-Solid-Lease"] != previous_lease["X-Kira-Solid-Lease"]
        data = missing.read_bytes()
        upload(address, 0, TARGET, data, previous_lease, 412)
        upload(address, owner, TARGET, data, receipt, 204)
        assert missing.read_bytes() == data

        wait_for("coordinator to finish exporting pileup jobs", (jobs / "pileup" / "manifest.json").is_file,
                 [*survivors, (server, server_log)])
        assert not combined.exists()
        alignment_hashes = {path: sha256(path.read_bytes()).digest() for path in (jobs / "aligned").glob("*.bam")}
        assert len(alignment_hashes) == JOBS
        server.terminate()
        server.wait(timeout=10)
        begin_pileup.set()
        wait_for("clients to encounter the stopped coordinator", coordinator_unavailable.is_set, survivors)
        time.sleep(6)
        server, server_log, address = launch_server("server-restarted")
        for _, log in survivors:
            history = log.parent / "history.json"
            wait_for(f"{log.parent.name} to record completion", history.is_file,
                     [*survivors, (server, server_log)])
            assert json.loads(text(history))[0]["status"] == "Completed", text(log)
        assert all(sha256(path.read_bytes()).digest() == digest for path, digest in alignment_hashes.items())
        actual = combined.read_bytes()
        assert actual == whole.read_bytes(), "The recovered VCF differs from ordinary SOLID"
        print(f"Three clients contributed; client {owner} recovered job {TARGET}; stale upload rejected; "
              f"duplicate accepted once; coordinator resumed from disk; VCF SHA-256 {sha256(actual).hexdigest()}.")


def main():
    parser = argparse.ArgumentParser()
    for flag in ("cli", "gui", "workdir"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args()
    cli, gui = args.cli.resolve(strict=True), args.gui.resolve(strict=True)
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-three-client-gui-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    reference, reads = make_paired_fixture(folder, job_count=JOBS)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=secrets.token_hex(24), KIRA_BT_NO_PROGRESS="1",
               KIRA_SOLID_ALIGN_THREADS="1", TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    env.pop("KIRA_SOLID_DUMP_BAM", None)
    options = ["--aligner-ref", reference, "--aligner-r1", reads[0], "--aligner-r2", reads[1],
               "--aligner-batch", str(2 * READ_LENGTH * PAIRS_PER_BATCH), "--threads", "1",
               "--call", "--mpileup-max-depth", "12", "--mpileup-annotate", "AD,DP",
               "--mpileup-nm-weight", "off", "--mpileup-indel-realign", "off"]
    whole = folder / "ordinary.vcf"
    jobs = folder / "jobs"
    run([cli, "solid", *options, "-o", whole], env, folder / "ordinary.log")
    assert any(line and not line.startswith("#") for line in text(whole).splitlines())
    run([cli, "solid-jobs", "prepare", "--jobs", jobs, "--batches-per-job", "1", *options,
         "--window-mb", "1"], env, folder / "prepare.log")
    assert len(json.loads(text(jobs / "alignment.json"))["jobs"]) == JOBS
    check_recovery(cli, gui, folder, jobs, reference, whole, env)


if __name__ == "__main__":
    main()
