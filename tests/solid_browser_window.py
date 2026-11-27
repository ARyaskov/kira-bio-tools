import argparse
from contextlib import ExitStack
import hashlib
import http.client
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import secrets
import subprocess
import tempfile
import threading

from solid_server_gui import make_fixture, start, text, wait_for


def relay_native(stack, address):
    first_claims = set()
    condition = threading.Condition()

    class Relay(BaseHTTPRequestHandler):
        def forward(self):
            with condition:
                match = re.fullmatch(r"/v1/workers/([01])/pileup/claim", self.path)
                if match and match[1] in first_claims:
                    if not condition.wait_for(lambda: len(first_claims) == 2, timeout=20):
                        self.send_error(503)
                        return
            headers = {key: value for key, value in self.headers.items()
                       if key.lower() not in {"host", "connection", "accept-encoding"}}
            body = self.rfile.read(int(self.headers.get("Content-Length", 0)))
            backend = http.client.HTTPConnection(address, timeout=10)
            try:
                backend.request(self.command, self.path, body, headers)
                reply = backend.getresponse()
                payload = reply.read()
            finally:
                backend.close()
            if match and reply.status == 200 and json.loads(payload).get("task") is not None:
                with condition:
                    first_claims.add(match[1])
                    condition.notify_all()
            self.send_response(reply.status)
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)

        do_GET = do_POST = do_PUT = do_DELETE = forward

        def log_message(self, *_args):
            pass

    proxy = ThreadingHTTPServer(("127.0.0.1", 0), Relay)
    threading.Thread(target=proxy.serve_forever, daemon=True).start()
    stack.callback(proxy.server_close)
    stack.callback(proxy.shutdown)
    return f"http://127.0.0.1:{proxy.server_port}"


def main():
    parser = argparse.ArgumentParser()
    for name in ("cli", "gui", "browser", "web-root", "workdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-browser-window-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    reference, reads = make_fixture(folder)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=secrets.token_hex(24), KIRA_BT_NO_PROGRESS="1",
               TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    env.pop("KIRA_SOLID_DUMP_BAM", None)
    jobs, ordinary, combined = (folder / name for name in ("jobs", "ordinary.vcf", "combined.vcf"))
    options = [args.cli, "solid", "--aligner-ref", reference, "--aligner-r1", reads, "--threads", "1",
               "--call", "--mpileup-max-depth", "12", "--mpileup-annotate", "AD,DP",
               "--mpileup-nm-weight", "off", "--mpileup-indel-realign", "off"]
    for log, extra in (("ordinary", ["-o", ordinary]), ("export", ["--window-mb", "1", "--export-jobs", jobs])):
        with (folder / f"{log}.log").open("wb") as output:
            subprocess.run(options + extra, env=env, stdout=output, stderr=subprocess.STDOUT,
                           check=True, timeout=120)
    with ExitStack() as stack:
        server_log = folder / "server.log"
        coordinator = start(stack, [args.cli, "solid-jobs", "serve", "--jobs", jobs, "--output", combined,
                                    "--listen", "127.0.0.1:0", "--workers", "2", "--web-root", args.web_root,
                                    "--web-window", "0", "--web-reference", reference], env, server_log)
        address = wait_for("coordinator", lambda: re.search(r"listening on (127\.0\.0\.1:\d+)",
                           text(server_log)), [(coordinator, server_log)])[1]
        native_origin = relay_native(stack, address)
        desktops = []
        for worker in range(2):
            profile = folder / f"desktop-{worker}"
            profile.mkdir()
            (profile / "settings.json").write_text(json.dumps(dict(
                server_url=native_origin, executable_path=str(args.cli.resolve()), reference_path=str(reference),
                worker_index=str(worker), server_work_directory=str(profile), client_name=f"desktop-{worker}",
                wait_for_work=True, verbose=True)), encoding="utf-8")
            environment = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
            child = start(stack, [args.gui, "--start"], environment, profile / "process.log")
            desktops.append((child, profile / "client.log"))
        browser_profile = folder / "browser"
        origin = f"http://{address}"
        browser_env = {key: value for key, value in env.items() if key != "KIRA_SOLID_SERVER_TOKEN"}
        start(stack, [args.browser, "--headless=new", "--disable-background-networking", "--no-first-run",
                      "--remote-debugging-port=0", f"--user-data-dir={browser_profile}", origin],
              browser_env, folder / "browser.log")
        with (folder / "browser-check.json").open("wb") as output:
            subprocess.run(["node", Path(__file__).with_suffix(".mjs"), browser_profile, origin],
                           env=browser_env, stdout=output, check=True, timeout=85)
        pending = [*desktops, (coordinator, server_log)]
        wait_for("combined VCF", combined.is_file, pending)
        wait_for("desktop completion logged",
                 lambda: all("Run Completed" in text(log) for _, log in desktops), pending)
        desktop_tasks = [re.findall(r"Server accepted pileup job (\d+)", text(log)) for _, log in desktops]
        assert all(desktop_tasks) and sorted(int(job) for tasks in desktop_tasks for job in tasks) == [1, 2, 3]
        assert re.search(r"SOLID browser client .+ completed window 0", text(server_log))
        browser_result = jobs / "results" / "00000000.vcf"
        count = sum(not line.startswith(b"#") for line in browser_result.read_bytes().splitlines())
        assert count > 0
        actual = combined.read_bytes()
        assert actual == ordinary.read_bytes()
        records = sum(not line.startswith(b"#") for line in actual.splitlines())
        assert records == 4
        (folder / "result.json").write_text(json.dumps(dict(
            byte_identical=True, sha256=hashlib.sha256(actual).hexdigest(), browser_window=0,
            browser_variants=count, desktop_windows=desktop_tasks, vcf_records=records), indent=2), encoding="utf-8")
        print(f"Browser called window 0 ({count} variants), desktop windows {desktop_tasks}; "
              f"byte-identical VCF with {records} records.")


if __name__ == "__main__":
    main()
