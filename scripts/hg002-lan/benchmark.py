import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


BUFFER_SIZE = 1024 * 1024
CLI_NAME = "kira-bt.exe" if os.name == "nt" else "kira-bt"


def write_report(path, report):
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def common_options(data, threads):
    inputs = {
        "--aligner-ref": data / "chr20.fa",
        "--aligner-index": data / "chr20.w19.kiraidx",
        "--aligner-r1": data / "HG002_R1.fq.gz",
        "--aligner-r2": data / "HG002_R2.fq.gz",
    }
    for path in [*inputs.values(), data / "chr20.fa.fai"]:
        if not path.is_file():
            raise FileNotFoundError(f"Missing input file: {path}")
    return [
        *(value for flag, path in inputs.items() for value in (flag, str(path))),
        "--aligner-rg", r"ID:HG002\tSM:HG002",
        "--threads", str(threads),
        "--window-mb", "8",
        "--mpileup-max-depth", "12",
        "--call",
        "--mpileup-annotate", "AD,DP,SP",
        "--mpileup-nm-weight", "off",
        "--mpileup-indel-realign", "off",
    ]


def stop(process):
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()


def run_ordinary(cli, options, directory, env, events, start):
    output = directory / "whole.vcf"
    staging = directory / "whole.vcf.partial"
    with (directory / "ordinary.log").open("wb") as log:
        subprocess.run(
            [cli, "solid", *options, "--window-tmpdir", directory, "-o", staging],
            stdout=log, stderr=subprocess.STDOUT, env=env, check=True,
        )
    staging.rename(output)
    events["vcf_published"] = time.perf_counter() - start
    return output, None


def run_distributed(cli, options, directory, env, events, start, port, advertise_lan):
    jobs = directory / "jobs"
    output = directory / "combined.vcf"
    prepare_env = env.copy()
    prepare_env.pop("KIRA_SOLID_SERVER_TOKEN", None)
    with (directory / "prepare.log").open("wb") as log:
        setup = subprocess.Popen(
            [cli, "solid-jobs", "prepare", "--jobs", jobs, "--batches-per-job", "64",
             *options, "-o", output],
            stdout=log, stderr=subprocess.STDOUT, env=prepare_env,
        )
    server = None
    try:
        while not (jobs / "alignment.json").is_file():
            if setup.poll() is not None:
                raise RuntimeError("The alignment manifest was not published. See prepare.log.")
            time.sleep(0.1)
        events["alignment_manifest_published"] = time.perf_counter() - start
        server_log = directory / "server.log"
        discovery = ["--advertise-lan", advertise_lan] if advertise_lan else []
        with server_log.open("wb") as log:
            server = subprocess.Popen(
                [cli, "solid-jobs", "serve", "--jobs", jobs, "--output", output, "--listen",
                 f"127.0.0.1:{port}", "--workers", "3", "--alignment-lease-seconds", "60",
                 "--verify-percent", "25", *discovery],
                stdout=log, stderr=subprocess.STDOUT, env=env,
            )
        while not output.is_file():
            elapsed = time.perf_counter() - start
            if server.poll() is not None:
                raise RuntimeError(f"The coordinator exited ({server.returncode}). See server.log.")
            if setup.poll() is not None:
                if setup.returncode != 0:
                    raise RuntimeError(f"FASTQ preparation failed ({setup.returncode}). See prepare.log.")
                events.setdefault("fastq_prepared", elapsed)
            if "coordinator_listening" not in events:
                if "SOLID job server listening" in server_log.read_text(encoding="utf-8", errors="replace"):
                    events["coordinator_listening"] = elapsed
                    print("Coordinator is ready. Waiting worker launchers can now start their GUIs.", flush=True)
            if (jobs / "pileup" / "manifest.json").is_file():
                events.setdefault("pileup_manifest_published", elapsed)
            time.sleep(0.1)
        events["vcf_published"] = time.perf_counter() - start
        if setup.wait() != 0:
            raise RuntimeError(f"FASTQ preparation failed ({setup.returncode}). See prepare.log.")
        return output, server
    except BaseException:
        if server is not None:
            stop(server)
        stop(setup)
        raise


def run_benchmark(args, run_dir):
    kit = args.kit_root.resolve()
    cli = kit / "bin" / CLI_NAME
    if not cli.is_file():
        raise FileNotFoundError(f"Missing executable: {cli}")
    data = args.data_dir.resolve() if args.data_dir else kit / "data"
    ordinary = args.mode == "ordinary"
    options = common_options(data, 16 if ordinary else 5)
    env = dict(os.environ, KIRA_BT_NO_PROGRESS="1", KIRA_BT_TIMING="1", KIRA_HYBRID_DISABLE="1")
    for key in ("KIRA_SOLID_DUMP_BAM", "KIRA_SOLID_PROGRESS", "KIRA_SOLID_ALIGN_THREADS"):
        env.pop(key, None)
    if ordinary:
        env.pop("KIRA_SOLID_SERVER_TOKEN", None)
    elif not env.get("KIRA_SOLID_SERVER_TOKEN", "").strip():
        raise RuntimeError("Set KIRA_SOLID_SERVER_TOKEN before starting the coordinator.")
    directory = run_dir / args.mode
    directory.mkdir(parents=True)
    for key in ("TMP", "TEMP", "TMPDIR"):
        env[key] = str(directory)
    started = datetime.now(timezone.utc)
    events = {}
    server = None
    print(f"Starting {args.mode} FASTQ to VCF. Logs: {directory}", flush=True)
    start = time.perf_counter()
    try:
        if ordinary:
            output, server = run_ordinary(cli, options, directory, env, events, start)
        else:
            output, server = run_distributed(cli, options, directory, env, events, start, args.port, args.advertise_lan)
        seconds = round(events["vcf_published"], 3)
        report = {
            "mode": args.mode,
            "started_utc": started.isoformat(),
            "seconds": seconds,
            "events_seconds_since_start": {key: round(value, 3) for key, value in events.items()},
            "vcf": str(output),
            "kira_bt_sha256": hashlib.sha256(cli.read_bytes()).hexdigest(),
            "solid_options": options,
        }
        if not ordinary:
            report.update(worker_count=3, verification_percent=25, batches_per_job=64)
        write_report(directory / "report.json", report)
        print(f"VCF published in {seconds:.3f} s: {output}", flush=True)
        if server is not None:
            print("Wait for all three GUIs to finish, then press Ctrl+C to stop the coordinator.", flush=True)
            try:
                exit_code = server.wait()
            except KeyboardInterrupt:
                return 0
            raise RuntimeError(f"The coordinator exited ({exit_code}). See server.log.")
        return 0
    finally:
        if server is not None:
            stop(server)


def compare(run_dir):
    ordinary_dir = run_dir / "ordinary"
    distributed_dir = run_dir / "distributed"
    ordinary = json.loads((ordinary_dir / "report.json").read_text(encoding="utf-8"))
    distributed = json.loads((distributed_dir / "report.json").read_text(encoding="utf-8"))
    left_hash, right_hash = hashlib.sha256(), hashlib.sha256()
    first_difference = None
    offset = 0
    with (ordinary_dir / "whole.vcf").open("rb") as left, (distributed_dir / "combined.vcf").open("rb") as right:
        while True:
            a = left.read(BUFFER_SIZE)
            b = right.read(BUFFER_SIZE)
            if not a and not b:
                break
            left_hash.update(a)
            right_hash.update(b)
            if first_difference is None and a != b:
                relative = next((index for index, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                first_difference = offset + relative
            offset += len(a)
    report = {
        "byte_identical": first_difference is None,
        "first_difference_byte_offset": first_difference,
        "ordinary_sha256": left_hash.hexdigest(),
        "distributed_sha256": right_hash.hexdigest(),
        "ordinary_seconds": ordinary["seconds"],
        "distributed_seconds": distributed["seconds"],
        "speedup": round(ordinary["seconds"] / distributed["seconds"], 3),
    }
    write_report(run_dir / "comparison.json", report)
    print(json.dumps(report, indent=2))
    return 0 if report["byte_identical"] else 1


def main():
    parser = argparse.ArgumentParser(description="Time an HG002 chr20 FASTQ to VCF experiment on the coordinator.")
    parser.add_argument("mode", choices=("ordinary", "distributed", "compare"))
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--kit-root", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--data-dir", type=Path)
    parser.add_argument("--port", type=int, default=9020)
    parser.add_argument("--advertise-lan", metavar="HTTPS_ORIGIN")
    args = parser.parse_args()
    if not 1 <= args.port <= 65535:
        parser.error("--port must be between 1 and 65535")
    try:
        directory = args.run_dir.resolve()
        if args.mode == "compare":
            return compare(directory)
        return run_benchmark(args, directory)
    except FileExistsError:
        print("This run directory already contains the requested mode. Choose a new experiment directory.", file=sys.stderr)
        return 2
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        print(f"{error}\nSee benchmark logs under {args.run_dir}.", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("Benchmark interrupted.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
