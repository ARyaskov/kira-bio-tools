import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


DRIVER = Path(__file__).resolve().parents[1] / "bench/accuracy/validate_solid.py"
HEADER = ("##fileformat=VCFv4.3\n##contig=<ID=chr1,length=20>\n"
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
          '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")


class ValidationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.reference = self.root / "ref.fa"
        self.reference.write_text(">chr1\nAACCCTTTTTGGACCTAGCA\n")
        self.bed = self.root / "confident.bed"
        self.bed.write_text("chr1\t0\t18\n")
        self.truth = self.root / "truth.vcf"
        self.query = self.root / "query.vcf"

    def vcf(self, path, rows, length=20):
        records = [f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ:PS\t{gt}"
                   for pos, ref, alt, gt in rows]
        path.write_text(HEADER.replace("length=20", f"length={length}") + "\n".join(records) + "\n")

    def run_driver(self, extra, output="report.json"):
        report = self.root / output
        completed = subprocess.run([sys.executable, str(DRIVER), "--dataset", "synthetic",
                                    "--reference", str(self.reference), "--bed", str(self.bed),
                                    "--truth", str(self.truth), "--report", str(report), *extra],
                                   text=True, capture_output=True)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        return json.loads(report.read_text())

    def test_representation_shift_strata_and_stage_dropout(self):
        self.vcf(self.truth, [(3, "CC", "AG", "1|0:40:1"), (8, "TT", "T", "1|0:40:1"),
                              (15, "C", "A", "0/1:40:."), (19, "C", "G", "1/1:40:.")])
        self.vcf(self.query, [(3, "C", "A", "1|0:30:1"), (4, "C", "G", "1|0:30:1"),
                              (5, "C", "G", "1/1:20:."), (6, "TT", "T", "1/0:45:."),
                              (19, "C", "A", "0/1:50:.")])
        stratum = self.root / "repeat.bed"
        stratum.write_text("chr1\t5\t10\n")
        report = self.run_driver(["--query", str(self.query), "--stratum", f"repeat={stratum}",
                                  "--stage", f"candidates={self.truth}"])
        all_calls = report["classes"]["ALL"]
        self.assertEqual((all_calls["truth"], all_calls["query"]), (3, 4))
        self.assertEqual((all_calls["tp_truth"], all_calls["tp_query"]), (2, 3))
        self.assertEqual((all_calls["fp"], all_calls["fn"]), (1, 1))
        self.assertEqual(all_calls["gt_concordance"], 1)
        self.assertEqual(report["classes"]["MNP"]["recall"], 1)
        self.assertEqual(report["strata"]["repeat"]["INDEL"]["f1"], 1)
        self.assertEqual(report["indel_context"]["INDEL_length_1"]["f1"], 1)
        self.assertEqual(report["stages"]["final"]["previous_recovered_now_missing"], 1)
        self.assertEqual(report["excluded_inputs"]["query"]["outside_mask"], 1)
        self.assertEqual(report["gq_calibration"][0]["errors"], 1)
        self.assertEqual(report["gq_calibration"][-1]["errors"], 0)

    def test_trans_substitutions_do_not_equal_a_cis_mnp(self):
        self.vcf(self.truth, [(3, "CC", "AG", "1|0:40:1")])
        self.vcf(self.query, [(3, "C", "A", "1|0:30:1"), (4, "C", "G", "0|1:30:1")])
        report = self.run_driver(["--query", str(self.query)])
        self.assertEqual((report["classes"]["ALL"]["tp_truth"], report["classes"]["ALL"]["tp_query"]),
                         (0, 0))
        self.assertEqual(report["gq_calibration"][0]["errors"], 2)

    def test_insertion_can_precede_an_adjacent_substitution(self):
        self.vcf(self.truth, [(5, "CT", "CAG", "1/1:40:.")])
        self.vcf(self.query, [(5, "C", "CA", "1/1:30:."), (6, "T", "G", "1/1:30:.")])
        report = self.run_driver(["--query", str(self.query)])
        self.assertEqual((report["classes"]["ALL"]["tp_truth"], report["classes"]["ALL"]["tp_query"]),
                         (1, 2))
        self.assertEqual(report["classes"]["ALL"]["gt_concordance"], 1)

    def test_insertion_and_substitution_must_be_on_the_same_haplotype(self):
        self.vcf(self.truth, [(5, "CT", "CAG", "1|0:40:1")])
        for name, gt, expected in [("cis", "1|0", (1, 2)), ("trans", "0|1", (0, 0))]:
            with self.subTest(phase=name):
                self.vcf(self.query, [(5, "C", "CA", "1|0:30:1"), (6, "T", "G", f"{gt}:30:1")])
                report = self.run_driver(["--query", str(self.query)], output=f"{name}.json")
                metrics = report["classes"]["ALL"]
                self.assertEqual((metrics["tp_truth"], metrics["tp_query"]), expected)
                self.assertEqual(metrics["gt_concordance"], 1 if name == "cis" else None)

    def test_compound_allele_matches_multiple_indels_in_repeats(self):
        self.vcf(self.truth, [(4, "CCTT", "GAT", "1|0:40:1")])
        self.vcf(self.query, [(3, "CC", "C", "1|0:30:1"), (5, "C", "G", "1|0:30:1"),
                              (5, "C", "CA", "1|0:30:1"), (5, "CT", "C", "1|0:30:1"),
                              (8, "T", "G", "1|0:30:1")])
        report = self.run_driver(["--query", str(self.query)])
        metrics = report["classes"]["ALL"]
        self.assertEqual((metrics["tp_truth"], metrics["tp_query"], metrics["fp"], metrics["fn"]),
                         (1, 4, 1, 0))
        self.assertEqual(metrics["gt_concordance"], 1)

    def test_haploid_genotype_and_mapping_quality(self):
        self.vcf(self.truth, [(3, "C", "A", "1:40:."), (15, "C", "A", "1:40:.")])
        self.vcf(self.query, [(3, "C", "A", "0/1:30:."), (15, "C", "A", "1:60:.")])
        origins = self.root / "origins.tsv"
        sam = self.root / "map.sam"
        origins.write_text("qname\tmate\tchrom\tpos1\tstrand\n"
                           "single\t0\tchr1\t2\t-\npair\t1\tchr1\t9\t+\n"
                           "pair\t2\tchr1\t12\t-\nabsent\t0\tchr1\t3\t+\n")
        sam.write_text("@SQ\tSN:chr1\tLN:20\nsingle\t16\tchr1\t3\t60\t1M\t*\t0\t0\tC\tI\n"
                       "pair\t65\tchr1\t2\t20\t1M\t*\t0\t0\tA\tI\n"
                       "pair\t133\t*\t0\t0\t*\t*\t0\t0\tA\tI\n")
        report = self.run_driver(["--query", str(self.query), "--ploidy", "1", "--read-truth", str(origins),
                                  "--alignments", str(sam)])
        self.assertEqual(report["classes"]["ALL"]["gt_concordance"], 0.5)
        self.assertEqual(report["excluded_inputs"]["query"]["ploidy_disagreement"], 1)
        self.assertEqual(report["mapq"]["outcomes"],
                         dict(mapped=2, correctly_mapped=1, unmapped=1, absent=1, mapq_missing=0))
        self.assertEqual([r["errors"] for r in report["mapq"]["calibration"]], [1, 0])

    def test_disagreeing_reference_and_empty_mask_are_rejected(self):
        self.vcf(self.truth, [(3, "G", "A", "1/1:40:.")])
        self.vcf(self.query, [(3, "C", "A", "1/1:30:.")])
        command = [sys.executable, str(DRIVER), "--dataset", "wrong", "--reference", str(self.reference),
                   "--truth", str(self.truth), "--query", str(self.query), "--bed", str(self.bed),
                   "--report", str(self.root / "wrong.json")]
        for text, error in [("chr1\t0\t18\n", "REF disagrees with FASTA"), ("", "empty BED")]:
            self.bed.write_text(text)
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
            self.assertFalse((self.root / "wrong.json").exists())

    @unittest.skipUnless(os.environ.get("ACCURACY_KIRA_BT") and os.environ.get("NA12878_TESTDATA"),
                         "set ACCURACY_KIRA_BT and NA12878_TESTDATA to DeepVariant r1.10 testdata/input")
    def test_na12878_paired_chr20_nist_confidence_regions(self):
        inputs = Path(os.environ["NA12878_TESTDATA"]).resolve()
        bam = inputs / "NA12878_S1.chr20.10_10p1mb.bam"
        fasta = inputs / "ucsc.hg19.chr20.unittest.fasta.gz"
        self.truth = inputs / "test_nist.b37_chr20_100kbp_at_10mb.vcf.gz"
        self.bed = inputs / "test_nist.b37_chr20_100kbp_at_10mb.bed"
        for path, digest in [
            (bam, "0b82858821bd8817df03b35f90cdfcb2bae53af5ab46e61b8bcff1ad9ba49643"),
            (fasta, "ec79703b6819d323c1f2da6a15c259384bb3b678914ab34176ea5d11af60988d"),
            (self.truth, "50cf21fa136216c6aa92d71120d275965cbc0507d82ec1e98800713d92ef3044"),
            (self.bed, "7105c5d3a7b0efb726562f9ec22b1a3ca31e0ef1c568e1d6f1f703e0407a9553"),
        ]:
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest, path.name)
        with gzip.open(fasta) as src:
            self.reference.write_bytes(src.read())
        samtools = os.environ.get("SAMTOOLS", "samtools")
        subprocess.run([samtools, "faidx", self.reference], check=True)
        pairs = self.root / "pairs.bam"
        subprocess.run([samtools, "collate", "-u", "-o", pairs, bam], cwd=self.root, check=True)
        r1, r2 = self.root / "r1.fq", self.root / "r2.fq"
        subprocess.run([samtools, "fastq", "-n", "-1", r1, "-2", r2,
                        "-0", os.devnull, "-s", os.devnull, pairs], check=True)
        work = self.root / "solid"
        report = self.run_driver(["--r1", str(r1), "--r2", str(r2), "--ploidy", "2",
                                  "--kira-bt", os.environ["ACCURACY_KIRA_BT"], "--work-dir", str(work)])
        self.assertEqual(report["metadata"]["confidence_bases"], 8999)
        metrics = report["classes"]["ALL"]
        self.assertEqual((metrics["tp_truth"], metrics["fn"], metrics["fp"], metrics["gt_concordance"]),
                         (49, 0, 0, 1.0))
        calls = set()
        for line in (work / "solid.vcf").read_text().splitlines():
            if not line.startswith("#"):
                chrom, pos, _, ref, alt, _, _, _, keys, sample = line.split("\t")
                calls.add((chrom, pos, ref, alt, dict(zip(keys.split(":"), sample.split(":")))["GT"]))
        self.assertIn(("chr20", "10001019", "T", "G", "0/1"), calls)
        self.assertIn(("chr20", "10006819", "AAAAC", "A", "1/1"), calls)

    @unittest.skipUnless(os.environ.get("ACCURACY_KIRA_BT"), "set ACCURACY_KIRA_BT to a built kira-bt")
    def test_fastq_and_fixed_alignments_recover_known_haploid_variant(self):
        rng = random.Random(32)
        reference = ''.join(rng.choices("ACGT", k=1500))
        pos = 700
        alt = next(b for b in "ACGT" if b != reference[pos])
        hap = reference[:pos] + alt + reference[pos + 1:]
        reads = self.root / "r1.fq"
        lengths = 100
        starts = range(640, 667)
        reads.write_text("".join(f"@r{i}\n{hap[i:i + lengths]}\n+\n{'I' * lengths}\n" for i in starts))
        self.reference.write_text(f">chr1\n{reference}\n")
        self.bed.write_text("chr1\t650\t730\n")
        self.vcf(self.truth, [(pos + 1, reference[pos], alt, "1:50:.")], length=len(reference))
        report = self.run_driver(["--r1", str(reads), "--ploidy", "1", "--read-length", str(lengths),
                                  "--kira-bt", str(Path(os.environ["ACCURACY_KIRA_BT"]).resolve()),
                                  "--work-dir", str(self.root / "solid")])
        self.assertEqual(report["classes"]["SNP"]["f1"], 1)
        self.assertEqual(report["classes"]["SNP"]["gt_concordance"], 1)
        self.assertEqual(report["metadata"]["fastq"][0]["lengths"], {"100": 27})
        sam = self.root / "reads.sam"
        sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1500\n"
                       + "".join(f"r{i}\t0\tchr1\t{i+1}\t60\t{lengths}M\t*\t0\t0\t{hap[i:i+lengths]}"
                                 f"\t{'I' * lengths}\n" for i in starts))
        origins = self.root / "origins.tsv"
        origins.write_text("qname\tmate\tchrom\tpos1\tstrand\n"
                           + "".join(f"r{i}\t0\tchr1\t{i+1}\t+\n" for i in starts))
        bam_report = self.run_driver(["--bam", str(sam), "--ploidy", "1", "--read-truth", str(origins),
                                      "--kira-bt", str(Path(os.environ["ACCURACY_KIRA_BT"]).resolve()),
                                      "--work-dir", str(self.root / "bam")], output="bam.json")
        self.assertEqual(bam_report["classes"], report["classes"])
        self.assertEqual(bam_report["mapq"]["outcomes"]["correctly_mapped"], len(starts))
        self.assertEqual(bam_report["metadata"]["bam"], str(sam.resolve()))
        self.assertEqual(bam_report["metadata"]["kira_bt_version"], report["metadata"]["kira_bt_version"])

    @unittest.skipUnless(os.environ.get("ACCURACY_KIRA_BT"), "set ACCURACY_KIRA_BT to a built kira-bt")
    def test_fastq_recovers_diploid_snp_and_indel(self):
        rng = random.Random(70)
        reference = "".join(rng.choices("ACGT", k=2500))
        snp, deleted = 700, 1400
        alt = "A"
        alternate = reference[:snp] + alt + reference[snp + 1:deleted] + reference[deleted + 1:]
        self.reference.write_text(f">chr1\n{reference}\n")
        intervals = [(650, 750), (1350, 1450)]
        self.bed.write_text("".join(f"chr1\t{lo}\t{hi}\n" for lo, hi in intervals))
        self.vcf(self.truth, [(snp + 1, reference[snp], alt, "0/1:50:."),
                              (deleted, reference[deleted - 1:deleted + 1], reference[deleted - 1], "0/1:50:.")],
                 length=len(reference))
        reads = self.root / "r1.fq"
        reads.write_text("".join(f"@r{haplotype}_{i}\n{seq[i:i+100]}\n+\n{'I' * 100}\n"
                                 for haplotype, seq in enumerate((reference, alternate))
                                 for lo, _ in intervals for i in range(lo - 7, lo + 20)))
        report = self.run_driver(["--r1", str(reads), "--ploidy", "2", "--read-length", "100",
                                  "--kira-bt", str(Path(os.environ["ACCURACY_KIRA_BT"]).resolve()),
                                  "--work-dir", str(self.root / "solid")])
        for kind in ("SNP", "INDEL"):
            self.assertEqual(report["classes"][kind]["f1"], 1)
            self.assertEqual(report["classes"][kind]["gt_concordance"], 1)


    @unittest.skipUnless(os.environ.get("ACCURACY_KIRA_BT"), "set ACCURACY_KIRA_BT to a built kira-bt")
    def test_cis_deletion_and_adjacent_snp_compete_with_simple_deletion(self):
        rng = random.Random(70)
        reference = "".join(rng.choices("ACGT", k=2500))
        self.assertEqual(reference[700:702], "GG")
        alternate = reference[:700] + "A" + reference[702:]
        self.reference.write_text(f">chr1\n{reference}\n")
        self.bed.write_text("chr1\t650\t750\n")
        for label, quality, expected in [("compound", "I", "A"), ("low", "!", "G")]:
            with self.subTest(label=label):
                self.vcf(self.truth, [(701, "GG", expected, "0/1:50:.")], length=len(reference))
                reads = self.root / f"{label}.fq"
                with reads.open("w") as out:
                    for h, seq in enumerate((reference, alternate)):
                        for i in range(643, 670):
                            quals = list("I" * 100)
                            if h:
                                quals[700 - i] = quality
                            out.write(f"@r{h}_{i}\n{seq[i:i+100]}\n+\n{''.join(quals)}\n")
                report = self.run_driver(["--r1", str(reads), "--ploidy", "2",
                                          "--kira-bt", str(Path(os.environ["ACCURACY_KIRA_BT"]).resolve()),
                                          "--work-dir", str(self.root / label)], output=label + ".json")
                self.assertEqual(report["classes"]["ALL"]["f1"], 1)
                self.assertEqual(report["classes"]["ALL"]["gt_concordance"], 1)
                calls = (self.root / label / "solid.vcf").read_text().splitlines()
                variants = [line.split("\t") for line in calls if not line.startswith("#")]
                self.assertEqual(len(variants), 1)
                sample = dict(zip(variants[0][8].split(":"), variants[0][9].split(":")))
                self.assertEqual(sample["AD"], "27,27")
                self.assertEqual(len(sample["PL"].split(",")), 3)


if __name__ == "__main__":
    unittest.main()
