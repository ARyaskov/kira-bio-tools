import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
import random
import re
import secrets
import subprocess
import tempfile
from urllib.error import HTTPError
from urllib.request import Request, urlopen
from uuid import uuid4

from solid_server_gui import make_fixture, start, text, wait_for


def request(base, route, *, status=200, method="GET", headers=None, data=None):
    message = Request(base + route, data=data, headers=headers or {}, method=method)
    try:
        reply = urlopen(message, timeout=10)
    except HTTPError as error:
        reply = error
    with reply:
        body = reply.read()
        assert reply.status == status, (method, route, reply.status, body[:512])
        return reply.headers, body


def identity(name, token=None, client_id=None):
    headers = {"X-Kira-Client-Id": str(client_id or uuid4()), "X-Kira-Client-Name": name}
    if token is not None:
        headers["Authorization"] = f"Bearer {token}"
    return headers


def presence(base, path, headers, status=200):
    _, body = request(base, path, method="POST", data=b"", headers=headers, status=status)
    if status == 200:
        return json.loads(body)["online"]


def launch(stack, cli, folder, jobs, env, label, *extra):
    log = folder / f"{label}.log"
    output = folder / f"{label}.vcf"
    child = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", output,
                          "--listen", "127.0.0.1:0", "--workers", "2",
                          "--static-alignment", *extra], env, log)
    address = wait_for("coordinator", lambda: re.search(
        r"listening on (127\.0\.0\.1:\d+)", text(log)), [(child, log)]).group(1)
    return f"http://{address}"


def wasm_sha256(node, wasm, payload):
    script = """
        const fs = require("node:fs");
        const { exports: api } = new WebAssembly.Instance(
            new WebAssembly.Module(fs.readFileSync(process.argv[1])));
        const bytes = fs.readFileSync(0);
        if (bytes.length > api.input_limit()) throw Error("Input limit exceeded");
        new Uint8Array(api.memory.buffer, api.input_ptr(), bytes.length).set(bytes);
        console.log(Buffer.from(api.memory.buffer, api.sha256(bytes.length), 32).toString("hex"));
    """
    return subprocess.run([node, "-e", script, wasm], input=payload, capture_output=True,
                          check=True, timeout=15).stdout.strip()


def check_desktop_clients(stack, gui, cli, folder, reference, base, browser, env):
    pending = []
    for slot, name in enumerate(("friendly-fox", "")):
        profile = folder / f"desktop-{slot}"
        profile.mkdir()
        settings = {
            "client_name": name,
            "server_url": base,
            "server_work_directory": str(profile),
            "reference_path": str(reference),
            "executable_path": str(cli),
            "wait_for_work": True,
            "worker_index": str(slot),
        }
        (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
        gui_env = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
        child = start(stack, [gui, "--start"], gui_env, profile / "process.log")
        pending.append((child, profile / "client.log"))
    wait_for("two desktop clients and a browser client",
             lambda: presence(base, "/v1/web/presence", browser) == 3, pending)
    log = text(folder / "browser.log")
    assert "SOLID desktop client connected: friendly-fox" in log
    assert re.search(r"SOLID desktop client connected: [a-z]+-[a-z]+-"
                     r"[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}", log)


def check_protocol(cli, gui, node, folder, jobs, public_file, web_root, env, token):
    desktop = identity("quiet-panda", token)
    browser = identity("curious-otter")
    peer = identity("bright-quokka")
    with ExitStack() as stack:
        base = launch(stack, cli, folder, jobs, env, "native")
        request(base, "/v1/workers/0/assignment", status=401)
        _, assignment = request(base, "/v1/workers/0/assignment", headers=desktop)
        assert json.loads(assignment)["workers"] == 2
        presence(base, "/v1/presence", browser, 401)
        assert presence(base, "/v1/presence", desktop) == 1
        request(base, "/v1/web/task", status=401)

    with ExitStack() as stack:
        base = launch(stack, cli, folder, jobs, env, "browser", "--web-root", web_root,
                      "--web-input", public_file)
        headers, html = request(base, "/")
        assert headers.get_content_type() == "text/html" and b"Processing" in html
        headers, wasm = request(base, "/kira_bt_web_client.wasm")
        assert headers.get_content_type() == "application/wasm" and wasm.startswith(b"\0asm")
        wasm_path = folder / "served-client.wasm"
        wasm_path.write_bytes(wasm)
        request(base, "/v1/workers/0/assignment", headers=browser, status=401)
        request(base, "/v1/presence", headers=browser, status=401)
        request(base, "/v1/web/presence", headers=browser, status=405)
        presence(base, "/v1/presence", browser, 401)
        assert presence(base, "/v1/presence", desktop) == 1
        spoofed = identity("quiet-panda", client_id=desktop["X-Kira-Client-Id"])
        request(base, "/v1/web/presence", method="DELETE", headers=spoofed)
        assert presence(base, "/v1/presence", desktop) == 1
        assert presence(base, "/v1/web/presence", browser) == 2
        assert presence(base, "/v1/presence", desktop) == 2
        presence(base, "/v1/web/presence", identity("Curious-Otter"), 409)
        assert presence(base, "/v1/web/presence", peer) == 3
        presence(base, "/v1/presence", identity("Quiet-Panda", token), 409)
        assert presence(base, "/v1/presence", desktop) == 3
        _, body = request(base, "/v1/presence", headers=desktop)
        roster = json.loads(body)
        assert roster["online"] == 3
        assert {(client["kind"], client["name"]) for client in roster["clients"]} == {
            ("desktop", "quiet-panda"), ("browser", "curious-otter"), ("browser", "bright-quokka"),
        }
        request(base, "/v1/web/report", status=409)

        source = public_file.read_bytes()
        digest_by_chunk = {}
        seen_job = None
        while True:
            _, body = request(base, "/v1/web/task", headers=browser)
            task = json.loads(body)
            if task.get("done"):
                assert task["completed"] == task["total"] == len(digest_by_chunk)
                break
            assert task["completed"] == len(digest_by_chunk), task
            job, index = task["job"], task["chunk"]
            assert index not in digest_by_chunk, task
            assert seen_job in (None, job), task
            seen_job = job
            route = f"/v1/web/chunk/{job}/{index}"
            headers, payload = request(base, route, headers=browser)
            assert headers.get_content_type() == "application/octet-stream"
            assert len(payload) == task["bytes"]
            computed = wasm_sha256(node, wasm_path, payload)
            assert computed == sha256(payload).hexdigest().encode()
            first = not digest_by_chunk
            if first:
                request(base, route, headers=peer, status=409)
                request(base, route, method="PUT", headers=peer, data=computed, status=409)
                request(base, route, method="PUT", headers=browser, data=b"0" * 64, status=422)
                request(base, "/v1/web/report", status=409)
            _, body = request(base, route, method="PUT", headers=browser, data=computed)
            result = json.loads(body)
            assert result["completed"] == len(digest_by_chunk) + 1
            if first:
                _, repeated = request(base, route, method="PUT", headers=browser, data=computed)
                assert json.loads(repeated) == result
            digest_by_chunk[index] = computed.decode()

        _, body = request(base, "/v1/web/report")
        report = json.loads(body)
        chunk_size = report["chunk_size"]
        assert report["size"] == len(source) and report["job"] == seen_job
        assert report["sha256"] == [sha256(source[i:i + chunk_size]).hexdigest()
                                    for i in range(0, len(source), chunk_size)]
        assert report["sha256"] == [digest_by_chunk[i] for i in range(len(digest_by_chunk))]
        assert len(digest_by_chunk) > 1 and report["size"] % chunk_size != 0
        (folder / "checksum-report.json").write_bytes(body)
        request(base, "/v1/web/presence", method="DELETE", headers=browser)
        assert presence(base, "/v1/presence", desktop) == 2
        request(base, "/v1/web/presence", method="DELETE", headers=peer)
        assert presence(base, "/v1/presence", desktop) == 1
        request(base, "/v1/presence", method="DELETE", headers=desktop)
        assert "SOLID desktop client connected: quiet-panda" in text(folder / "browser.log")
        assert "SOLID browser client connected: curious-otter" in text(folder / "browser.log")
        if gui is not None:
            check_desktop_clients(stack, gui, cli, folder, public_file, base, browser, env)
    print("Native auth and combined presence verified. Served WebAssembly matched the independent SHA-256 oracle.")


def check_regional_ploidy(cli, node, folder, web_root, env):
    reference, reads, ploidy = (folder / f"ploidy.{suffix}" for suffix in ("fa", "fq", "txt"))
    rng = random.Random(72)
    sequence = "".join(rng.choices("ACGT", k=1600))
    reference.write_text(f">chrX\n{sequence}\n")
    ploidy.write_text("chrX 401 401 M 1\nchrX 801 801 F 0\nchrX 1201 1201 M 0\n* * * * 2\n")
    with reads.open("w") as out:
        for pos in [400, 800, 1200]:
            for offset in range(60, 76):
                read = list(sequence[pos-offset:pos-offset+150])
                read[offset] = "C" if read[offset] == "A" else "A"
                out.write(f"@r{pos}_{offset}\n{''.join(read)}\n+\n{'I' * 150}\n")
    jobs, merged = folder / "regional-jobs", folder / "regional.vcf"
    settings = [cli, "solid", "--aligner-ref", reference, "--aligner-r1", reads,
                "--threads", "1", "--call", "--call-ploidy-file", ploidy, "--call-sex", "M",
                "--call-annotate", "GP", "--mpileup-max-depth", "100"]
    native = subprocess.run(settings, env=env, check=True, capture_output=True, timeout=60).stdout
    assert [row.split(b"\t")[9].split(b":")[0] for row in native.splitlines()
            if not row.startswith(b"#")] == [b"1", b"1/1"]
    subprocess.run(settings + ["--window-mb", "1", "--export-jobs", jobs],
                   env=env, check=True, capture_output=True, timeout=60)
    with ExitStack() as stack:
        log = folder / "regional.log"
        child = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", merged,
                              "--listen", "127.0.0.1:0", "--workers", "2", "--web-root", web_root,
                              "--web-window", "0", "--web-reference", reference], env, log)
        address = wait_for("regional coordinator", lambda: re.search(
            r"listening on (127\.0\.0\.1:\d+)", text(log)), [(child, log)]).group(1)
        base = f"http://{address}"
        headers = identity("regional-test")
        task = json.loads(request(base, "/v1/web/task", headers=headers)[1])
        headers["X-Kira-Solid-Lease"] = task["lease"]
        path = f"/v1/web/chunk/{task['job']}/{task['chunk']}"
        payload = request(base, path, headers=headers)[1]
        script = """
            const fs = require("node:fs");
            const { exports: api } = new WebAssembly.Instance(new WebAssembly.Module(fs.readFileSync(process.argv[1])));
            const call = JSON.parse(process.argv[2]);
            const flags = +call.consensus | call.variants_only << 1 | call.emit_gq << 2 |
                          call.emit_gp << 3 | call.hide_pl << 4;
            const input = fs.readFileSync(0);
            new Uint8Array(api.memory.buffer, api.input_ptr(), input.length).set(input);
            const ptr = api.call_window(input.length, flags, call.theta, call.ploidy);
            if (!ptr) throw Error("WebAssembly rejected regional pileup");
            process.stdout.write(Buffer.from(api.memory.buffer, ptr, api.call_output_len()));
        """
        called = subprocess.run([node, "-e", script, web_root / "kira_bt_web_client.wasm",
                                 json.dumps(task["call"])], input=payload, stdout=subprocess.PIPE,
                                timeout=20, check=True).stdout
        request(base, path, headers=headers, method="PUT", data=called)
        wait_for("regional output", merged.is_file, [(child, log)])
        assert merged.read_bytes() == native
    print("Regional ploidy matched native SOLID byte for byte through the WebAssembly worker.")


def main():
    parser = argparse.ArgumentParser(description="Check native and browser worker coordination.")
    parser.add_argument("--cli", type=Path, required=True)
    parser.add_argument("--web-root", type=Path, required=True)
    parser.add_argument("--gui", type=Path)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--node", default="node")
    args = parser.parse_args()
    cli = args.cli.resolve(strict=True)
    web_root = args.web_root.resolve(strict=True)
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-web-server-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    reference, reads = make_fixture(folder)
    jobs = folder / "jobs"
    token = secrets.token_hex(24)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=token, KIRA_BT_NO_PROGRESS="1",
               TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    env.pop("KIRA_SOLID_DUMP_BAM", None)
    with (folder / "export.log").open("wb") as log:
        subprocess.run([cli, "solid", "--aligner-ref", reference, "--aligner-r1", reads,
                        "--threads", "1", "--call", "--window-mb", "1", "--mpileup-max-depth", "12",
                        "--export-jobs", jobs],
                       env=env, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
    gui = args.gui.resolve(strict=True) if args.gui else None
    check_protocol(cli, gui, args.node, folder, jobs, reference, web_root, env, token)
    check_regional_ploidy(cli, args.node, folder, web_root, env)


if __name__ == "__main__":
    main()
