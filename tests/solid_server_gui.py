import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import socket
import subprocess
import tempfile
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen


BOUNDARY = 1_000_000
CONTIGS = ("chrZ", "chrA")


def make_fixture(folder):
    reference = folder / "reference.fa"
    reads = folder / "reads.fq"
    state = 0x2A3344
    with reference.open("w", newline="\n") as fasta, reads.open("w", newline="\n") as fastq:
        for contig in CONTIGS:
            bases = ["N"] * (BOUNDARY - 400)
            for _ in range(800):
                state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
                bases.append("ACGT"[state >> 62])
            sequence = "".join(bases)
            fasta.write(f">{contig}\n")
            for offset in range(0, len(sequence), 80):
                fasta.write(sequence[offset:offset + 80] + "\n")
            for position in [BOUNDARY - 10, BOUNDARY + 10]:
                bases[position] = "C" if bases[position] == "A" else "A"
            donor = "".join(bases)
            coverage = [("early", -175, 12), ("bridge", -100, 16), ("late", -30, 1), ("next", 80, 1)]
            for label, offset, count in coverage:
                for index in range(count):
                    source = donor if label in ("bridge", "late") and index == 0 else sequence
                    start = BOUNDARY + offset
                    fastq.write(f"@{contig}-{label}{index}\n{source[start:start + 150]}\n+\n{'I' * 150}\n")
    return reference, reads


def text(path):
    return path.read_text(encoding="utf-8", errors="replace") if path.exists() else ""


def start(stack, command, env, log):
    stream = stack.enter_context(log.open("wb"))
    child = subprocess.Popen(command, env=env, stdout=stream, stderr=subprocess.STDOUT)

    def stop():
        if child.poll() is None:
            child.terminate()
        child.wait(timeout=10)

    stack.callback(stop)
    return child


def wait_for(description, condition, pending, timeout=90):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if value := condition():
            return value
        for process, log in pending:
            if process.poll() is not None:
                raise RuntimeError(f"Process exited while waiting for {description}: {text(log)}")
        time.sleep(0.1)
    raise TimeoutError(f"Timed out waiting for {description}")


def request(url, token=None, batch=None, expected=200, data=None):
    headers = {}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    if batch:
        headers["X-Kira-Solid-Batch"] = batch
    try:
        query = Request(url, data=data, headers=headers, method="PUT" if data is not None else "GET")
        with urlopen(query, timeout=10) as response:
            assert response.status == expected, response.status
            return response.read()
    except HTTPError as error:
        assert error.code == expected, error.code


def check_waiting(cli, gui, folder, jobs, reference, ordinary, env):
    second = folder / "second-jobs"
    shutil.copytree(jobs, second)
    with socket.socket() as port:
        port.bind(("127.0.0.1", 0))
        address = "127.0.0.1:" + str(port.getsockname()[1])
    with ExitStack() as stack:
        pending = []
        profiles = []
        for worker in range(3):
            profile = folder / f"waiting-{worker}"
            profile.mkdir()
            profiles.append(profile)
            settings = dict(
                server_url=f"http://{address}", wait_for_work=True, worker_index=str(worker),
                reference_path=str(reference), executable_path=str(cli), server_work_directory=str(profile),
            )
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            env_client = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
            gui_process = start(stack, [gui, "--start"], env_client, profile / "process.log")
            pending.append((gui_process, profile / "client.log"))
        for _, log in pending:
            wait_for("worker to start before the coordinator", lambda: "Started server worker" in text(log), pending)
        time.sleep(4)
        assert all(not (profile / "history.json").exists() for profile in profiles)

        def history(profile):
            return json.loads(text(profile / "history.json") or "[]")

        for count, batch in enumerate((jobs, second), start=1):
            output = folder / f"waiting-{count}.vcf"
            log = folder / f"waiting-{count}-server.log"
            advertised = "https://192.168.254.100:8443"
            coordinator = start(stack, [cli, "solid-jobs", "serve", "--jobs", batch, "--output", output,
                                       "--listen", address, "--workers", "3", "--verify-percent", "100",
                                       "--advertise-lan", advertised], env, log)
            wait_for("coordinator listener", lambda: "server listening" in text(log), [(coordinator, log)])
            with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as udp:
                udp.settimeout(3)
                udp.sendto(b"kira-solid-discover/1", ("127.0.0.1", 39020))
                packet, peer = udp.recvfrom(256)
                assert peer == ("127.0.0.1", 39020)
                assert packet == f"kira-solid-server/1 {advertised}".encode()
            wait_for("all workers to finish batch", lambda: all(
                len(history(profile)) == count for profile in profiles
            ), [*pending, (coordinator, log)])
            assert all(all(run["status"] == "Completed" for run in history(profile)) for profile in profiles)
            assert output.read_bytes() == ordinary.read_bytes()
            time.sleep(4)
            assert all(len(history(profile)) == count for profile in profiles)
            coordinator.terminate()
            coordinator.wait(timeout=10)
        assert all(process.poll() is None for process, _ in pending)
    print("Three waiting GUI processes completed two distinct batches, both byte-identical to ordinary SOLID.")


def main():
    parser = argparse.ArgumentParser()
    for flag in ["cli", "gui", "workdir"]:
        parser.add_argument(f"--{flag}", required=True, type=Path)
    scenario = parser.add_mutually_exclusive_group()
    scenario.add_argument("--disconnect", action="store_true")
    scenario.add_argument("--verify", action="store_true")
    scenario.add_argument("--waiting", action="store_true")
    args = parser.parse_args()
    cli, gui = args.cli.resolve(strict=True), args.gui.resolve(strict=True)
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-server-gui-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    reference, reads = make_fixture(folder)
    token = secrets.token_hex(24)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=token, KIRA_BT_NO_PROGRESS="1")
    env.pop("KIRA_SOLID_DUMP_BAM", None)
    whole = folder / "whole.vcf"
    jobs = folder / "jobs"
    command = [cli, "solid", "--aligner-ref", reference, "--aligner-r1", reads,
               "--threads", "1", "--call", "--mpileup-max-depth", "12", "--mpileup-annotate", "AD,DP",
               "--mpileup-nm-weight", "off", "--mpileup-indel-realign", "off"]
    for label, options in [("whole", ["-o", whole]), ("export", ["--window-mb", "1", "--export-jobs", jobs])]:
        with (folder / f"{label}.log").open("wb") as log:
            subprocess.run(command + options, env=env, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)

    if args.verify:
        from solid_worker_verification import check_verification
        check_verification(cli, gui, folder, jobs, reference, whole, env)
        return

    if args.waiting:
        check_waiting(cli, gui, folder, jobs, reference, whole, env)
        return

    if args.disconnect:
        from solid_worker_disconnect import check_disconnected_worker
        check_disconnected_worker(cli, gui, folder, jobs, reference, whole, env, pileup=True)
        return

    manifest = json.loads(text(jobs / "manifest.json"))
    assert manifest["version"] == 2
    task_count = len(manifest["jobs"])
    assert task_count > len(CONTIGS), manifest
    merged = folder / "distributed.vcf"
    log = folder / "server.log"
    with ExitStack() as stack:
        server = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", merged,
                               "--listen", "127.0.0.1:0", "--workers", "2", "--static-alignment"], env, log)
        socket = wait_for(
            "server to listen", lambda: re.search(r"listening on (127\.0\.0\.1:\d+)", text(log)), [(server, log)]
        )
        url = f"http://{socket.group(1)}"
        request(f"{url}/v1/workers/0/assignment", expected=401)
        shards = [json.loads(request(f"{url}/v1/workers/{index}/assignment", token)) for index in range(2)]
        assert [shard["tasks"] for shard in shards] == [list(range(i, task_count, 2)) for i in range(2)], shards
        assert all(not shard["completed"] for shard in shards)
        for i in range(2):
            foreign = set(shards[1 - i]["files"]) - set(shards[i]["files"])
            for name in foreign:
                request(f"{url}/v1/workers/{i}/files/{name}", token, shards[i]["batch"], expected=404)
        request(f"{url}/v1/workers/0/files/manifest.json", token, "stale-batch", expected=409)
        request(f"{url}/v1/workers/0/results/0", token, shards[0]["batch"], expected=422, data=b"partial VCF\n")
        clients = []
        for index in range(2):
            profile = folder / f"client-{index}"
            profile.mkdir()
            settings = {"server_url": url, "reference_path": str(reference), "executable_path": str(cli),
                        "worker_index": str(index), "verbose": True}
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            profile_env = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
            child = start(stack, [gui, "--start"], profile_env, profile / "process.log")
            clients.append((child, profile))

        pending = [(child, profile / "client.log") for child, profile in clients]
        wait_for("both clients to record completion",
                 lambda: all((profile / "history.json").is_file() for _, profile in clients),
                 [(server, log), *pending])
        for index, (_, profile) in enumerate(clients):
            assert json.loads(text(profile / "history.json"))[0]["status"] == "Completed", text(profile / "client.log")
            for task in shards[index]["tasks"]:
                assert f"Server accepted pileup job {task}" in text(profile / "client.log")
        wait_for("server to publish the VCF", merged.is_file, [(server, log)])
        resumed = json.loads(request(f"{url}/v1/workers/0/assignment", token))
        assert resumed["completed"] == shards[0]["tasks"] and not any(name.endswith(".bam") for name in resumed["files"])
        result_url = f"{url}/v1/workers/0/results/0"
        data = request(result_url, token, resumed["batch"])
        request(result_url, token, resumed["batch"], expected=204, data=data)
        header, last_record = data.rstrip(b"\n").rsplit(b"\n", 1)
        columns = last_record.split(b"\t")
        columns[5] = b"1" if columns[5] != b"1" else b"2"
        request(result_url, token, resumed["batch"], expected=409, data=header + b"\n" + b"\t".join(columns) + b"\n")

    actual, reference_vcf = merged.read_bytes(), whole.read_bytes()
    assert actual == reference_vcf, "The combined VCF differs from ordinary SOLID"
    positions = []
    for line in actual.decode().splitlines():
        if not line.startswith("#"):
            contig, position, _ = line.split("\t", 2)
            positions.append((contig, int(position)))
    expected = [(contig, position) for contig in CONTIGS for position in (BOUNDARY - 9, BOUNDARY + 11)]
    assert positions == expected, positions
    print(f"Two clients, {len(positions)} variants, identical VCF SHA-256 {sha256(actual).hexdigest()}")


if __name__ == "__main__":
    main()
