#!/usr/bin/env python3
import argparse
from collections import Counter, defaultdict
import json
import math
import os
from pathlib import Path
import subprocess

from haplotypes import Reference, Regions, clusters, compare_cluster, load_vcf, open_text


CLASSES = ("ALL", "SNP", "INDEL", "MNP")


def ratio(n, d):
    return n / d if d else None


def metric(counts):
    truth, query = counts["truth"], counts["query"]
    tp_truth, tp_query = counts["tp_truth"], counts["tp_query"]
    precision, recall = ratio(tp_query, query), ratio(tp_truth, truth)
    return dict(truth=truth, query=query, tp_truth=tp_truth, tp_query=tp_query,
                fn=truth - tp_truth, fp=query - tp_query, precision=precision,
                recall=recall, f1=(2 * precision * recall / (precision + recall)
                                   if precision and recall else
                                   0.0 if precision is not None and recall is not None else None),
                gt_concordance=ratio(counts["gt_correct"], tp_truth))


def calibration(pairs):
    bins = defaultdict(list)
    for score, correct in pairs:
        if math.isfinite(score) and score >= 0:
            bins[int(score) // 10 * 10].append((score, correct))
    return [
        dict(q_min=start, q_max=start + 9, observations=len(scores),
             errors=sum(not ok for _, ok in scores),
             observed_error_rate=sum(not ok for _, ok in scores) / len(scores),
             expected_error_rate=sum(10 ** (-q / 10) for q, _ in scores) / len(scores))
        for start, scores in sorted(bins.items())
    ]


def indel_context(ref, chrom, edit, length):
    key = "INDEL_length_1" if length == 1 else "INDEL_length_2_5" if length <= 5 else "INDEL_length_6_plus"
    lo = max(0, edit.start - 18)
    hi = min(max(edit.end, edit.start) + 18, ref.lengths()[chrom])
    seq = ref.fetch(chrom, lo, hi)
    span_start = edit.start - lo
    span_end = max(edit.end, edit.start + 1) - lo
    for period in range(1, 7):
        repeat_length = 4 if period == 1 else period * 3
        for start in range(max(0, span_start - repeat_length + 1),
                           min(span_end, len(seq) - repeat_length + 1)):
            run = seq[start:start + repeat_length]
            if "N" not in run and all(run[i] == run[i % period] for i in range(period, len(run))):
                return [key, "homopolymer" if period == 1 else "tandem_repeat"]
    return [key, "other"]


def compare(ref, mask, strata, left, right, args):
    totals = {kind: Counter() for kind in CLASSES}
    stratified = {name: {kind: Counter() for kind in CLASSES} for name in strata}
    details, skipped = defaultdict(Counter), Counter()
    genotype_quality = []
    retained = set()
    assessed_truth = set()

    def count(tally, side, matched, correct):
        tally[side] += 1
        if matched:
            tally["tp_" + side] += 1
            if correct and side == "truth":
                tally["gt_correct"] += 1

    for chrom in sorted(left.keys() | right.keys()):
        for start, end, sites in clusters(left.get(chrom, []), right.get(chrom, []), args.cluster_gap):
            if not mask.contains(chrom, start, end):
                skipped["mask_boundary"] += sum(len(s.edits) for rows in sites for s in rows)
                continue
            if all(sites) and (max(map(len, sites)) > args.max_records or end - start > args.max_span):
                skipped["cluster_limit"] += sum(len(s.edits) for rows in sites for s in rows)
                continue
            try:
                matches = compare_cluster(ref.fetch(chrom, start, end), start, *sites, args.phase_budget)
            except OverflowError:
                skipped["ambiguous_cluster"] += sum(len(s.edits) for rows in sites for s in rows)
                continue
            for i, side in enumerate(("truth", "query")):
                for row, site in enumerate(sites[i]):
                    norm = dict(site.normalized)
                    correct_site = True
                    for a, edit in site.edits:
                        key = (row, a)
                        matched = key in matches[i]
                        correct = matches[i].get(key, False)
                        kind = edit.kind()
                        count(totals["ALL"], side, matched, correct)
                        count(totals[kind], side, matched, correct)
                        footprint = norm[a]
                        lo = min(footprint.start, ref.lengths()[chrom] - 1)
                        hi = max(footprint.end, lo + 1)
                        for name, region in strata.items():
                            if region.contains(chrom, lo, hi):
                                count(stratified[name]["ALL"], side, matched, correct)
                                count(stratified[name][kind], side, matched, correct)
                        if kind == "INDEL":
                            length = abs(edit.end - edit.start - len(edit.alt))
                            for context in indel_context(ref, chrom, norm[a], length):
                                count(details[context], side, matched, correct)
                        identity = (chrom, norm[a])
                        if side == "truth":
                            assessed_truth.add(identity)
                            if matched:
                                retained.add(identity)
                        correct_site &= matched and correct
                    if side == "query" and site.gq is not None:
                        genotype_quality.append((site.gq, correct_site))
    return dict(classes={kind: metric(rows) for kind, rows in totals.items()},
                strata={name: {k: metric(v) for k, v in rows.items()} for name, rows in stratified.items()},
                indel_context={name: metric(rows) for name, rows in sorted(details.items())},
                excluded=dict(skipped), gq_calibration=calibration(genotype_quality)), retained, assessed_truth


def alignment_scores(path, truth_path, samtools, tolerance):
    truth = {}
    with open_text(truth_path) as source:
        if source.readline().rstrip() != "qname\tmate\tchrom\tpos1\tstrand":
            raise ValueError("read truth must have qname, mate, chrom, pos1, strand columns")
        for line in source:
            name, mate, chrom, pos, strand = line.split()
            key = (name, int(mate))
            if key in truth or int(mate) not in (0, 1, 2) or int(pos) < 1 or strand not in ("+", "-"):
                raise ValueError(f"invalid or duplicate read truth for {name}/{mate}")
            truth[key] = (chrom, int(pos), strand)
    if not truth:
        raise ValueError("read truth is empty")

    observed, pairs = set(), []
    outcomes = Counter()

    def parse(sam):
        for line in sam:
            if line.startswith("@"):
                continue
            name, flags, chrom, pos, mapq, *_ = line.split("\t")
            flags = int(flags)
            if flags & 0x900:
                continue
            mate = 1 if flags & 0x40 else 2 if flags & 0x80 else 0
            key = name, mate
            if key not in truth:
                outcomes["without_origin_truth"] += 1
                continue
            if key in observed:
                raise ValueError(f"duplicate primary alignment for {name}/{mate}")
            observed.add(key)
            if flags & 4:
                outcomes["unmapped"] += 1
                continue
            t_chrom, t_pos, strand = truth[key]
            correct = chrom == t_chrom and (strand == "-") == bool(flags & 16) and abs(int(pos) - t_pos) <= tolerance
            outcomes["mapped"] += 1
            outcomes["correctly_mapped"] += int(correct)
            outcomes["mapq_missing"] += int(int(mapq) == 255)
            if int(mapq) != 255:
                pairs.append((int(mapq), correct))

    if Path(path).suffix.lower() == ".sam":
        with open_text(path) as sam:
            parse(sam)
    else:
        command = [samtools, "view", str(path)]
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
            parse(process.stdout)
            if process.wait():
                raise subprocess.CalledProcessError(process.returncode, command)
    outcomes["absent"] = len(truth) - len(observed)
    return dict(origin_truth=len(truth), position_tolerance=tolerance, outcomes=outcomes,
                calibration=calibration(pairs))


def fastq_profile(paths):
    profiles = []
    for path in paths:
        counts = Counter()
        with open_text(path) as fastq:
            for number, line in enumerate(fastq):
                if number % 4 == 0 and not line.startswith("@"):
                    raise ValueError(f"{path}: expected a FASTQ read header")
                if number % 4 == 1:
                    length = len(line.rstrip("\r\n"))
                    counts[length] += 1
                if number % 4 == 2 and not line.startswith("+"):
                    raise ValueError(f"{path}: expected a FASTQ quality header")
                if number % 4 == 3 and len(line.rstrip("\r\n")) != length:
                    raise ValueError(f"{path}: sequence and quality lengths disagree")
            if not counts or number % 4 != 3:
                raise ValueError(f"{path}: empty or truncated FASTQ")
        profiles.append(dict(path=str(path.resolve()), reads=sum(counts.values()),
                             bases=sum(k * v for k, v in counts.items()), lengths=dict(sorted(counts.items()))))
    if len(profiles) == 2 and profiles[0]["reads"] != profiles[1]["reads"]:
        raise ValueError("paired FASTQ files have different read counts")
    return profiles


def assignments(items, kind):
    values = {}
    for item in items:
        name, sep, path = item.partition("=")
        if not sep or not name or not path or name in values:
            raise ValueError(f"invalid {kind}: expected unique NAME=PATH")
        values[name] = Path(path)
    return values


def execute(args):
    with Reference(args.reference) as ref:
        mask = Regions(args.bed, ref.lengths())
        strata = {name: Regions(path, ref.lengths())
                  for name, path in assignments(args.stratum, "stratum").items()}
        truth, truth_counts = load_vcf(args.truth, ref, mask, args.truth_sample, args.max_span, args.ploidy)
        if not truth:
            raise ValueError("truth contains no evaluable nonreference genotypes inside the confidence BED")
        query_path = args.query
        alignments = args.alignments
        command, sequence_profiles = None, []
        pileup_command = None
        if args.r1:
            reads = [args.r1] + ([args.r2] if args.r2 else [])
            sequence_profiles = fastq_profile(reads) if args.profile_reads or args.read_length else []
            if args.read_length and any(set(p["lengths"]) != {args.read_length} for p in sequence_profiles):
                raise ValueError("FASTQ read lengths differ from the requested read length")
            if any(a.split("=")[0] in {"-o", "--output", "--aligner-ref", "--aligner-r1",
                                        "--aligner-r2", "--call", "--call-ploidy", "--export-jobs"}
                   for a in args.solid_arg):
                raise ValueError("use the validation options for input, output and ploidy")
            args.work_dir.mkdir(parents=True, exist_ok=True)
            query_path = args.work_dir / "solid.vcf"
            if query_path.exists():
                raise ValueError(f"work directory contains an existing {query_path.name}")
            command = [args.kira_bt, "solid", "--aligner-ref", str(args.reference),
                       "--aligner-r1", str(args.r1), "-o", str(query_path), "--call",
                       "--call-annotate", "GQ", "--threads", str(args.threads)]
            if args.r2:
                command += ["--aligner-r2", str(args.r2)]
            if args.ploidy:
                command += ["--call-ploidy", str(args.ploidy)]
            command += args.solid_arg
            env = dict(os.environ)
            env.pop("KIRA_SOLID_DUMP_BAM", None)
            if args.read_truth and not alignments:
                alignments = args.work_dir / "solid.bam"
                if alignments.exists():
                    raise ValueError(f"work directory contains an existing {alignments.name}")
                env["KIRA_SOLID_DUMP_BAM"] = str(alignments)
            subprocess.run(command, env=env, check=True)
            if args.read_truth and not alignments.is_file():
                raise ValueError("alignment origins require a BAM dump from non-windowed SOLID or --alignments")
        elif args.bam:
            args.work_dir.mkdir(parents=True, exist_ok=True)
            likelihoods = args.work_dir / "pileup.bcf"
            query_path = args.work_dir / "bam-call.vcf"
            for path in (likelihoods, query_path):
                if path.exists() or path.is_symlink():
                    raise ValueError(f"work directory contains an existing {path.name}")
            pileup_command = [args.kira_bt, "mpileup", "--bcftools-layout", "-Ob",
                              "-f", str(args.reference), "--threads", str(args.threads),
                              "-o", str(likelihoods), str(args.bam)]
            command = [args.kira_bt, "call", "-mv", "-a", "GQ",
                       "--threads", str(args.threads), "-o", str(query_path)]
            if args.ploidy:
                command += ["--ploidy", str(args.ploidy)]
            command += [str(likelihoods)]
            subprocess.run(pileup_command, check=True)
            subprocess.run(command, check=True)
            if not alignments:
                alignments = args.bam
        query, query_counts = load_vcf(query_path, ref, mask, args.query_sample, args.max_span,
                                       args.ploidy, args.min_qual)
        report, retained, assessed = compare(ref, mask, strata, truth, query, args)
        if not assessed:
            raise ValueError("no truth variants remain after confidence and comparison limits")
        report.update(metadata=dict(dataset=args.dataset, reference=str(args.reference.resolve()),
                                    truth=str(args.truth.resolve()), query=str(query_path.resolve()),
                                    confidence_bed=str(args.bed.resolve()), confidence_bases=mask.size(),
                                    strata={n: str(p.resolve()) for n, p in assignments(args.stratum, "stratum").items()},
                                    read_length=args.read_length, target_depth=args.target_depth,
                                    ploidy=args.ploidy, min_qual=args.min_qual,
                                    limits=dict(max_records=args.max_records, max_span=args.max_span,
                                                cluster_gap=args.cluster_gap, phase_budget=args.phase_budget),
                                    fastq=sequence_profiles, command=command),
                      excluded_inputs=dict(truth=truth_counts, query=query_counts))
        if args.bam:
            report["metadata"].update(bam=str(args.bam.resolve()), pileup_command=pileup_command)
        if command is not None:
            version = subprocess.run([args.kira_bt, "--version"], capture_output=True, text=True, check=True)
            report["metadata"]["kira_bt_version"] = version.stdout.strip()
        if args.read_truth:
            report["mapq"] = alignment_scores(alignments, args.read_truth, args.samtools, args.mapq_tolerance)
        previous = None
        report["stages"] = {}
        for name, path in assignments(args.stage, "stage").items():
            sites, counts = load_vcf(path, ref, mask, args.query_sample, args.max_span, args.ploidy)
            stats, present, eligible = compare(ref, mask, strata, truth, sites, args)
            report["stages"][name] = dict(truth_assessed=len(eligible), truth_recovered=len(present),
                                          previous_recovered_now_missing=(None if previous is None else
                                                                          len((previous & eligible) - present)),
                                          excluded=stats["excluded"], excluded_inputs=counts)
            previous = present
        report["stages"]["final"] = dict(truth_assessed=len(assessed), truth_recovered=len(retained),
                                          previous_recovered_now_missing=(None if previous is None else
                                                                          len((previous & assessed) - retained)))
    with args.report.open("x") as result:
        json.dump(report, result, indent=2, sort_keys=True, allow_nan=False)
        result.write("\n")


def main():
    parser = argparse.ArgumentParser(description="Validate germline SOLID calls against independent genotype truth.")
    parser.add_argument("--dataset", required=True, help="Dataset and release label such as HG002-GIAB-v4.2.1")
    for name in ("reference", "truth", "bed", "report"):
        parser.add_argument("--" + name, required=True, type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--query", type=Path)
    inputs.add_argument("--r1", type=Path)
    inputs.add_argument("--bam", type=Path, help="Call variants from a fixed, coordinate-sorted BAM or SAM")
    parser.add_argument("--r2", type=Path)
    parser.add_argument("--kira-bt", default="kira-bt")
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--solid-arg", action="append", default=[], metavar="ARG")
    parser.add_argument("--truth-sample")
    parser.add_argument("--query-sample")
    parser.add_argument("--min-qual", type=float)
    parser.add_argument("--ploidy", type=int, choices=(1, 2))
    parser.add_argument("--read-length", type=int)
    parser.add_argument("--target-depth", type=float)
    parser.add_argument("--profile-reads", action="store_true")
    parser.add_argument("--stratum", action="append", default=[], metavar="NAME=BED")
    parser.add_argument("--stage", action="append", default=[], metavar="NAME=VCF")
    parser.add_argument("--max-records", type=int, default=6, choices=range(1, 11))
    parser.add_argument("--phase-budget", type=int, default=256)
    parser.add_argument("--max-span", type=int, default=2048)
    parser.add_argument("--cluster-gap", type=int, default=0)
    parser.add_argument("--read-truth", type=Path)
    parser.add_argument("--alignments", type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--mapq-tolerance", type=int, default=5)
    args = parser.parse_args()
    if (args.r1 or args.bam) and args.work_dir is None:
        parser.error("--r1 and --bam require --work-dir")
    if not args.r1 and (args.r2 or args.profile_reads or args.solid_arg):
        parser.error("FASTQ options require --r1")
    if args.work_dir and not (args.r1 or args.bam):
        parser.error("--work-dir requires --r1 or --bam")
    if args.read_truth and not (args.r1 or args.bam or args.alignments):
        parser.error("--read-truth requires --alignments, --r1 or --bam")
    if min(args.threads, args.phase_budget, args.max_span) <= 0 or min(args.cluster_gap, args.mapq_tolerance) < 0:
        parser.error("invalid comparison limits or thread count")
    if args.read_length is not None and args.read_length <= 0:
        parser.error("read length must be positive")
    if any(n is not None and (not math.isfinite(n) or n < 0) for n in (args.min_qual, args.target_depth)):
        parser.error("quality and target depth must be finite and nonnegative")
    if any(label == "final" for label in (item.partition("=")[0] for item in args.stage)):
        parser.error("stage label 'final' is reserved")
    if args.report.exists():
        parser.error("the report already exists")
    try:
        execute(args)
    except (ValueError, IndexError, OSError, subprocess.CalledProcessError) as ex:
        parser.exit(1, f"{ex}\n")


if __name__ == "__main__":
    main()
