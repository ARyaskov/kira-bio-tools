import http.client
import json
import re
import threading
from collections import defaultdict
from contextlib import ExitStack, closing, nullcontext
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from solid_server_gui import start, text, wait_for


def change_first_qual(vcf):
    lines = vcf.splitlines(keepends=True)
    for index, line in enumerate(lines):
        if not line.startswith(b"#"):
            fields = line.split(b"\t")
            fields[5] = b"13" if fields[5] != b"13" else b"14"
            lines[index] = b"\t".join(fields)
            return b"".join(lines)
    raise ValueError("verification fixture requires a variant in job 0")


def check_verification(cli, gui, folder, jobs, reference, whole, env):
    combined = folder / "verified.vcf"
    server_log = folder / "server.log"
    votes = defaultdict(list)
    errors = []
    lock = threading.Lock()
    with ExitStack() as stack:
        server = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", combined,
                               "--listen", "127.0.0.1:0", "--workers", "3", "--verify-percent", "100"],
                       env, server_log)
        address = wait_for("coordinator", lambda: re.search(r"listening on (127\.0\.0\.1:\d+)",
                           text(server_log)), [(server, server_log)])[1]

        class Proxy(BaseHTTPRequestHandler):
            def log_message(self, *_):
                pass

            def forward(self):
                match = re.fullmatch(r"/v1/workers/(\d+)/results/(\d+)", self.path)
                submit = self.command == "PUT" and match is not None
                with lock if submit else nullcontext():
                    payload = self.rfile.read(int(self.headers.get("Content-Length", "0")))
                    if submit:
                        worker, task = map(int, match.groups())
                        if task == 0 and not votes[task]:
                            payload = change_first_qual(payload)
                    headers = {k: v for k, v in self.headers.items()
                               if k.lower() not in {"host", "connection", "content-length", "accept-encoding"}}
                    with closing(http.client.HTTPConnection(address, timeout=30)) as conn:
                        conn.request(self.command, self.path, payload, headers)
                        reply = conn.getresponse()
                        data = reply.read()
                        if submit and reply.status == 204:
                            votes[task].append(worker)
                            if task == 0 and len(votes[task]) < 3 and combined.exists():
                                errors.append("VCF was published before resolving the disagreement")
                        self.send_response(reply.status)
                        self.send_header("Content-Length", str(len(data)))
                        self.end_headers()
                        self.wfile.write(data)

            do_GET = do_POST = do_PUT = forward

        proxy = ThreadingHTTPServer(("127.0.0.1", 0), Proxy)
        threading.Thread(target=proxy.serve_forever, daemon=True).start()
        stack.callback(proxy.server_close)
        stack.callback(proxy.shutdown)
        pending = [(server, server_log)]
        for worker in range(3):
            profile = folder / f"client-{worker}"
            profile.mkdir()
            settings = dict(server_url=f"http://127.0.0.1:{proxy.server_port}", reference_path=str(reference),
                            executable_path=str(cli), worker_index=str(worker), verbose=True,
                            server_work_directory=str(profile))
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            process = start(stack, [gui, "--start"], dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile)),
                            profile / "process.log")
            pending.append((process, profile / "client.log"))
        wait_for("quorum-verified VCF", combined.is_file, pending)
        for _, log in pending[1:]:
            history = log.parent / "history.json"
            wait_for("client completion", history.is_file, pending)
            assert json.loads(text(history))[0]["status"] == "Completed", text(log)
        assert not errors, errors
        assert combined.read_bytes() == whole.read_bytes()
        tasks = len(json.loads(text(jobs / "manifest.json"))["jobs"])
        assert set(votes) == set(range(tasks)), votes
        for task, workers in votes.items():
            assert len(workers) == len(set(workers)) == (3 if task == 0 else 2), votes
        print(f"Verified {tasks} ranges. Altered QUAL in job 0 resolved by three workers: {votes[0]}. VCF byte-identical.")
