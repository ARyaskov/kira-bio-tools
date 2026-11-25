import argparse
from contextlib import ExitStack
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import secrets
import subprocess
import tempfile

from solid_server_gui import BOUNDARY, CONTIGS, request, start, text, wait_for


READ_LENGTH = 150
PAIRS_PER_BATCH = 1024
CALIBRATION_PAIRS = 4096
SITES = (BOUNDARY - 10, BOUNDARY + 10)
REVERSE_COMPLEMENT = str.maketrans("ACGT", "TGCA")
QUALITY = "I" * READ_LENGTH


def make_paired_fixture(folder, markdup=False, job_count=2):
    reference = folder / "reference.fa"
    reads = [folder / f"R{mate}.fq.gz" for mate in (1, 2)]
    sequences = {}
    donors = {}
    state = 0x2A3344
    with reference.open("w", newline="\n") as fasta:
        for contig in CONTIGS:
            bases = ["N"] * (BOUNDARY - 400)
            for _ in range(2200):
                state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
                bases.append("ACGT"[state >> 62])
            sequence = "".join(bases)
            sequences[contig] = sequence
            fasta.write(f">{contig}\n")
            for offset in range(0, len(sequence), 80):
                fasta.write(sequence[offset:offset + 80] + "\n")
            for position in SITES:
                bases[position] = "C" if bases[position] == "A" else "A"
            donors[contig] = "".join(bases)

    with gzip.open(reads[0], "wt", newline="\n") as r1, gzip.open(reads[1], "wt", newline="\n") as r2:
        def pair(name, contig, pos, alternate=False, insert_size=380):
            left_sequence = donors[contig] if alternate else sequences[contig]
            left = left_sequence[pos:pos + READ_LENGTH]
            right_end = pos + insert_size
            right = sequences[contig][right_end - READ_LENGTH:right_end]
            right = right.translate(REVERSE_COMPLEMENT)[::-1]
            r1.write(f"@{name}/1\n{left}\n+\n{QUALITY}\n")
            r2.write(f"@{name}/2\n{right}\n+\n{QUALITY}\n")

        for index in range(CALIBRATION_PAIRS):
            pair(f"calibration-{index}", CONTIGS[index % 2], BOUNDARY + 700 + index % 47)
        for job in range(job_count):
            count = 0
            for contig in CONTIGS:
                for index in range(12):
                    pair(
                        f"{contig}-site-{job}-{index}", contig, BOUNDARY - 100,
                        alternate=job == 0 and index < 6,
                        insert_size=380 + index % 10 if markdup else 380,
                    )
                    count += 1
            for index in range(PAIRS_PER_BATCH - count):
                pair(f"job-{job}-background-{index}", CONTIGS[index % 2], BOUNDARY + 700 + index % 47)
    return reference, reads


def run(command, env, log, timeout=120):
    with log.open("wb") as stream:
        result = subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT, timeout=timeout)
    assert result.returncode == 0, text(log)


def depth_and_ad(vcf, positions):
    values = {}
    for line in vcf.splitlines():
        if line.startswith("#"):
            continue
        columns = line.split("\t")
        position = (columns[0], int(columns[1]))
        if position in positions:
            fields = dict(zip(columns[8].split(":"), columns[9].split(":")))
            ad = tuple(map(int, fields["AD"].split(",")))
            if columns[4].endswith(",<*>"):
                assert ad[-1] == 0, (position, ad)
                ad = ad[:-1]
            values[position] = (int(fields["DP"]), ad)
    return values


def oracle_command(native, wsl, reference, bam, oracle):
    command = [native.resolve(strict=True)] if native else ["wsl.exe", "--exec", "bcftools"]
    if wsl:
        paths = [
            subprocess.run(
                ["wsl.exe", "--exec", "wslpath", "-a", str(path.resolve())],
                check=True, capture_output=True, text=True, timeout=10,
            ).stdout.strip()
            for path in [reference, bam, oracle]
        ]
        reference, bam, oracle = paths
    return command + ["mpileup", "-B", "-Q", "13", "-d", "12", "-a", "FORMAT/DP,FORMAT/AD",
                      "-Ov", "-f", reference, "-o", oracle, bam]


def main():
    parser = argparse.ArgumentParser()
    for flag in ["cli", "gui", "workdir"]:
        parser.add_argument(f"--{flag}", required=True, type=Path)
    oracle = parser.add_mutually_exclusive_group()
    oracle.add_argument("--bcftools", type=Path)
    oracle.add_argument("--wsl-bcftools", action="store_true")
    parser.add_argument("--markdup", action="store_true")
    parser.add_argument("--disconnect", action="store_true")
    args = parser.parse_args()
    cli, gui = args.cli.resolve(strict=True), args.gui.resolve(strict=True)
    args.workdir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="solid-alignment-gui-", dir=args.workdir.resolve()))
    print(f"Artifacts: {folder}", flush=True)
    reference, reads = make_paired_fixture(folder, args.markdup)
    token = secrets.token_hex(24)
    env = dict(os.environ, KIRA_SOLID_SERVER_TOKEN=token, KIRA_BT_NO_PROGRESS="1")
    env.pop("KIRA_SOLID_DUMP_BAM", None)
    env.pop("KIRA_SOLID_PROGRESS", None)
    options = [
        "--aligner-ref", reference, "--aligner-r1", reads[0], "--aligner-r2", reads[1],
        "--aligner-batch", str(2 * READ_LENGTH * PAIRS_PER_BATCH), "--threads", "1",
        "--call", "--mpileup-annotate", "AD,DP", "--mpileup-nm-weight", "off",
        "--mpileup-indel-realign", "off",
    ]
    if args.markdup:
        options.append("--bam-markdup")
    whole = folder / "whole.vcf"
    uncapped = folder / "uncapped.vcf"
    bam = folder / "whole.bam"
    run([cli, "solid", *options, "--mpileup-max-depth", "12", "-o", whole],
        dict(env, KIRA_SOLID_DUMP_BAM=str(bam)), folder / "whole.log")
    run([cli, "solid", *options, "--mpileup-max-depth", "0", "-o", uncapped],
        env, folder / "uncapped.log")
    positions = {(contig, pos + 1) for contig in CONTIGS for pos in SITES}
    capped_depth = depth_and_ad(text(whole), positions)
    expected_capped = (10, (4, 6)) if args.markdup else (12, (6, 6))
    assert capped_depth == dict.fromkeys(positions, expected_capped), capped_depth
    uncapped_depth = depth_and_ad(text(uncapped), positions)
    expected_uncapped = expected_capped if args.markdup else (24, (18, 6))
    assert uncapped_depth == dict.fromkeys(positions, expected_uncapped), uncapped_depth
    if args.bcftools is not None or args.wsl_bcftools:
        oracle = folder / "bcftools.vcf"
        run(oracle_command(args.bcftools, args.wsl_bcftools, reference, bam, oracle),
            env, folder / "bcftools.log")
        assert depth_and_ad(text(oracle), positions) == capped_depth
        print(f"bcftools agrees on DP and AD at all {len(positions)} SNVs.", flush=True)

    jobs = folder / "jobs"
    run([cli, "solid-jobs", "prepare", "--jobs", jobs, "--batches-per-job", "1", *options,
         "--mpileup-max-depth", "12", "--window-mb", "1", "-o", folder / "unused.vcf"],
        env, folder / "prepare.log")
    manifest = json.loads(text(jobs / "alignment.json"))
    assert manifest["calibrated_pairs"] == CALIBRATION_PAIRS, manifest["calibrated_pairs"]
    assert manifest["model"]["mean"] == 380, manifest["model"]
    assert [job["pair_count"] for job in manifest["jobs"]] == [PAIRS_PER_BATCH] * 2
    if args.disconnect:
        from solid_worker_disconnect import check_disconnected_worker
        check_disconnected_worker(cli, gui, folder, jobs, reference, whole, env)
        return
    merged = folder / "distributed.vcf"
    server_log = folder / "server.log"
    with ExitStack() as stack:
        server = start(stack, [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", merged,
                               "--listen", "127.0.0.1:0", "--workers", "2", "--static-alignment"], env, server_log)
        socket = wait_for(
            "server to listen",
            lambda: re.search(r"listening on (127\.0\.0\.1:\d+)", text(server_log)),
            [(server, server_log)],
        )
        url = f"http://{socket.group(1)}"
        assignments = [
            json.loads(request(f"{url}/v1/workers/{index}/assignment", token))
            for index in range(2)
        ]
        assert all(item["stage"] == "alignment" for item in assignments), assignments
        assert all(len(item["tasks"]) == 1 for item in assignments), assignments
        assert len({item["tasks"][0] for item in assignments}) == 2, assignments
        order = sorted(range(2), key=lambda index: assignments[index]["tasks"][0], reverse=True)
        first, second = order
        first_task = assignments[first]["tasks"][0]
        batch = assignments[first]["batch"]
        first_result = f"{url}/v1/workers/{first}/alignment/results/{first_task}"
        request(f"{url}/v1/workers/{second}/alignment/reads/{first_task}/1", token, batch, expected=404)
        request(first_result, token, "stale-batch", expected=409, data=b"invalid")
        request(first_result, token, batch, expected=422, data=b"invalid")
        clients = []
        for index in order:
            profile = folder / f"client-{index}"
            profile.mkdir()
            settings = {
                "server_url": url, "reference_path": str(reference), "executable_path": str(cli),
                "worker_index": str(index), "verbose": True,
            }
            (profile / "settings.json").write_text(json.dumps(settings), encoding="utf-8")
            profile_env = dict(env, KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR=str(profile))
            child = start(stack, [gui, "--start"], profile_env, profile / "process.log")
            clients.append((child, profile))
            alignment_id = assignments[index]["tasks"][0]
            wait_for(
                f"client {index} to submit alignment job {alignment_id}",
                lambda: f"Server accepted alignment job {alignment_id}" in text(profile / "client.log"),
                [(server, server_log), (child, profile / "client.log")],
            )
            if index == first:
                result = jobs / "aligned" / f"{first_task:08}.bam"
                accepted = result.read_bytes()
                request(first_result, token, batch, expected=204, data=accepted)
                conflict = bytearray(accepted)
                conflict[4] ^= 1
                request(first_result, token, batch, expected=409, data=bytes(conflict))
                assert result.read_bytes() == accepted
                completed = json.loads(request(f"{url}/v1/workers/{first}/assignment", token))
                assert completed["completed"] == [first_task], completed
        pending = [(child, profile / "client.log") for child, profile in clients]
        wait_for(
            "both clients to record completion",
            lambda: all((profile / "history.json").is_file() for _, profile in clients),
            [(server, server_log), *pending],
        )
        for _, profile in clients:
            assert json.loads(text(profile / "history.json"))[0]["status"] == "Completed", text(profile / "client.log")
        wait_for("server to publish the VCF", merged.is_file, [(server, server_log)])

    actual = merged.read_bytes()
    assert actual == whole.read_bytes(), "The distributed VCF differs from ordinary SOLID"
    print(f"Two GUI clients submitted alignment jobs in reverse order. Identical VCF SHA-256 {sha256(actual).hexdigest()}")


if __name__ == "__main__":
    main()
