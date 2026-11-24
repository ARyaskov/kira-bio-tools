import http.client
import json
import re
import threading
from contextlib import ExitStack, closing
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from solid_server_gui import start, text, wait_for


def check_disconnected_worker(cli, gui, folder, jobs, reference, expected, env):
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

        class DelayDownload(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass

            def forward(self):
                if "/alignment/reads/0/1" in self.path:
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
                    if "/alignment/renew/0" in self.path and reply.status == 204:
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
        fast = client(1, f"http://{address}")
        wait_for("second GUI to finish task 1", lambda: "Server accepted alignment job 1" in text(fast[1]),
                 [slow, fast, (server, server_log)])
        wait_for("heartbeat during stalled download", renewed.is_set, [slow, fast])
        assert not (jobs / "aligned/00000000.bam").exists()
        slow[0].terminate()
        slow[0].wait(timeout=10)
        unblock.set()
        wait_for("surviving GUI to finish disconnected worker's shard",
                 lambda: "Server accepted alignment job 0" in text(fast[1]), [fast, (server,server_log)])
        wait_for("surviving GUI to process both contigs", merged.is_file, [fast, (server,server_log)])
        wait_for("surviving GUI history", (fast[1].parent / "history.json").is_file, [fast])
        assert json.loads(text(fast[1].parent / "history.json"))[0]["status"] == "Completed"
        assert len(re.findall(r"Alignment session ready \(PID \d+\)", text(fast[1]))) == 1, text(fast[1])
        with closing(http.client.HTTPConnection(address, timeout=10)) as conn:
            conn.request("PUT", "/v1/workers/0/alignment/results/0", b"stale", captured)
            assert conn.getresponse().status == 412
        assert merged.read_bytes() == expected.read_bytes()
    print("Stalled GUI renewed its lease. After termination the other GUI completed both shards and both contigs with one alignment process; VCF is byte-identical.")
