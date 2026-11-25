import http.client
import json
import re
import threading
from collections import Counter
from contextlib import ExitStack, closing
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from solid_server_gui import start, text, wait_for


def check_disconnected_worker(cli, gui, folder, jobs, reference, expected, env, pileup=False):
    merged = folder / "distributed.vcf"
    server_log = folder / "server.log"
    with ExitStack() as stack:
        server = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", merged,
                               "--listen", "127.0.0.1:0", "--workers", "2",
                               "--alignment-lease-seconds", "4"], env, server_log)
        address = wait_for("server socket", lambda: re.search(r"listening on (127\.0\.0\.1:\d+)",
                           text(server_log)), [(server, server_log)]).group(1)
        delayed = threading.Event()
        renewed = threading.Event()
        unblock = threading.Event()
        captured = {}
        survivor_claims = {}
        survivor_downloads = Counter()

        class DelayDownload(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass

            def forward(self):
                if self.path.startswith("/v1/workers/0/") and (
                        pileup and "/files/" in self.path and self.path.endswith(".bam")
                        or not pileup and "/alignment/reads/0/1" in self.path):
                    captured.update({k: v for k, v in self.headers.items()
                                     if k.lower() in {"authorization", "x-kira-solid-batch", "x-kira-solid-lease"}})
                    delayed.set()
                    unblock.wait(40)
                headers = {k: v for k, v in self.headers.items()
                           if k.lower() not in {"host", "connection", "accept-encoding"}}
                body = self.rfile.read(int(headers.get("Content-Length", self.headers.get("content-length", "0"))))
                with closing(http.client.HTTPConnection(address, timeout=30)) as conn:
                    conn.request(self.command, self.path, body, headers)
                    reply = conn.getresponse()
                    data = reply.read()
                    if pileup and self.path.startswith("/v1/workers/1/") and reply.status == 200:
                        if self.path.endswith("/pileup/claim"):
                            claim = json.loads(data)
                            if claim.get("task") is not None:
                                survivor_claims[claim["lease"]] = set(claim["files"])
                        elif "/files/" in self.path and self.path.endswith(".bam"):
                            name = self.path.split("/files/", 1)[1]
                            survivor_downloads[self.headers["X-Kira-Solid-Lease"], name] += 1
                    stage = "pileup" if pileup else "alignment"
                    if f"/{stage}/renew/0" in self.path and reply.status == 204:
                        renewed.set()
                    try:
                        self.send_response(reply.status)
                        self.send_header("Content-Length", str(len(data)))
                        self.end_headers()
                        self.wfile.write(data)
                    except (ConnectionError, OSError):
                        pass

            do_POST = do_GET = do_PUT = forward

        proxy = ThreadingHTTPServer(("127.0.0.1", 0), DelayDownload)
        thread = threading.Thread(target=proxy.serve_forever, daemon=True)
        thread.start()
        stack.callback(proxy.server_close)
        stack.callback(proxy.shutdown)
        stack.callback(unblock.set)

        def client(worker, url):
            profile = folder / f"client-{worker}"
            profile.mkdir()
            settings = dict(server_url=url, reference_path=str(reference), executable_path=str(cli),
                            worker_index=str(worker), verbose=True, server_work_directory=str(profile))
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            child = start(stack, [gui, "--start"], dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile)),
                          profile / "process.log")
            return child, profile / "client.log"

        slow = client(0, f"http://127.0.0.1:{proxy.server_port}")
        wait_for("first GUI to download leased task 0", delayed.is_set, [slow])
        fast = client(1, f"http://127.0.0.1:{proxy.server_port}" if pileup else f"http://{address}")
        second = jobs / ("results/00000001.vcf" if pileup else "aligned/00000001.bam")
        first = jobs / ("results/00000000.vcf" if pileup else "aligned/00000000.bam")
        wait_for("second GUI to finish task 1", second.is_file,
                 [slow, fast, (server, server_log)])
        wait_for("heartbeat during stalled download", renewed.is_set, [slow, fast])
        assert not first.exists()
        route = "/v1/workers/0/results/0" if pileup else "/v1/workers/0/alignment/results/0"
        if pileup:
            manifest_jobs = json.loads(text(jobs / "manifest.json"))["jobs"]
            assert manifest_jobs[0]["ref_id"] == manifest_jobs[1]["ref_id"]
            assert any(line and not line.startswith("#") for line in text(second).splitlines())
            with closing(http.client.HTTPConnection(address, timeout=10)) as conn:
                conn.request("PUT", route, second.read_bytes(), captured)
                assert conn.getresponse().status == 422
            assert not first.exists()
        slow[0].terminate()
        slow[0].wait(timeout=10)
        unblock.set()
        wait_for("surviving GUI to finish disconnected worker's task", first.is_file, [fast, (server,server_log)])
        wait_for("surviving GUI to finish all jobs", merged.is_file, [fast, (server,server_log)])
        wait_for("surviving GUI history", (fast[1].parent / "history.json").is_file, [fast])
        assert json.loads(text(fast[1].parent / "history.json"))[0]["status"] == "Completed"
        if not pileup:
            assert len(re.findall(r"Alignment session ready \(PID \d+\)", text(fast[1]))) == 1, text(fast[1])
        with closing(http.client.HTTPConnection(address, timeout=10)) as conn:
            conn.request("PUT", route, first.read_bytes(), captured)
            assert conn.getresponse().status == 412
        assert merged.read_bytes() == expected.read_bytes()
        if pileup:
            previous = set()
            expected_downloads = Counter()
            reused = 0
            for lease, files in survivor_claims.items():
                expected_downloads.update((lease, name) for name in files - previous)
                reused += len(files & previous)
                previous = files
            assert reused > 0, "fixture must include overlapping inputs on consecutive claims"
            assert survivor_downloads == expected_downloads, (survivor_downloads, expected_downloads)
            print(f"Surviving GUI reused {reused} window BAMs without another HTTP download.")
    print("The surviving GUI completed the reassigned task. The stale upload was rejected and the final VCF is byte-identical.")
