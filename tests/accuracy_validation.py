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

    @unittest.skipUnless(os.environ.get("ACCURACY_KIRA_BT"), "set ACCURACY_KIRA_BT to a built kira-bt")
    def test_fastq_to_solid_recovers_known_haploid_variant(self):
        rng = random.Random(32)
        reference = ''.join(rng.choices("ACGT", k=1500))
        pos = 700
        alt = next(b for b in "ACGT" if b != reference[pos])
        hap = reference[:pos] + alt + reference[pos + 1:]
        reads = self.root / "r1.fq"
        lengths = 100
        reads.write_text("".join(f"@r{i}\n{hap[i:i + lengths]}\n+\n{'I' * lengths}\n"
                                 for i in range(640, 667)))
        self.reference.write_text(f">chr1\n{reference}\n")
        self.bed.write_text("chr1\t650\t730\n")
        self.vcf(self.truth, [(pos + 1, reference[pos], alt, "1:50:.")], length=len(reference))
        report = self.run_driver(["--r1", str(reads), "--ploidy", "1", "--read-length", str(lengths),
                                  "--kira-bt", str(Path(os.environ["ACCURACY_KIRA_BT"]).resolve()),
                                  "--work-dir", str(self.root / "solid")])
        self.assertEqual(report["classes"]["SNP"]["f1"], 1)
        self.assertEqual(report["classes"]["SNP"]["gt_concordance"], 1)
        self.assertEqual(report["metadata"]["fastq"][0]["lengths"], {"100": 27})


if __name__ == "__main__":
    unittest.main()
