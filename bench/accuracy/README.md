# Germline SOLID validation

`validate_solid.py` evaluates a single sample against a genotyped truth VCF and
a confidence BED on the same reference assembly. Use a plain FASTA with its
matching `.fai` for human references. VCF and BED accept plain or gzip text.
The existing `run.sh` continues to exercise the BAM-based pileup configurations.

Score an existing call set:

```bash
python3 bench/accuracy/validate_solid.py \
  --dataset HG002-GIAB-v4.2.1 --reference GRCh38.fa \
  --truth HG002.truth.vcf.gz --bed HG002.confident.bed \
  --query HG002.solid.vcf --report HG002.json
```

Exercise alignment, pileup and calling on the same truth:

```bash
python3 bench/accuracy/validate_solid.py \
  --dataset HG003-GIAB-v4.2.1-PE150-20x --reference GRCh38.fa \
  --truth HG003.truth.vcf.gz --bed HG003.confident.bed \
  --r1 HG003.R1.fq.gz --r2 HG003.R2.fq.gz --kira-bt target/release/kira-bt \
  --read-length 150 --target-depth 20 --threads 8 \
  --solid-arg=--bam-markdup --work-dir HG003-run --report HG003.json \
  --stratum segmental_duplications=segdups.bed --stratum low_complexity=repeats.bed
```

Call from fixed alignments to evaluate the caller independently of alignment:

```bash
python3 bench/accuracy/validate_solid.py \
  --dataset HG003-GIAB-v4.2.1-fixed-alignments --reference GRCh38.fa \
  --truth HG003.truth.vcf.gz --bed HG003.confident.bed \
  --bam HG003.sorted.bam --kira-bt target/release/kira-bt \
  --work-dir HG003-fixed --report HG003-fixed.json
```

This path records the version and commands for `kira-bt mpileup` and
`kira-bt call`. Use the same BAM for comparison with another caller, then
score its VCF with `--query`. The fixed-alignment path runs the standalone
caller. The FASTQ path exercises SOLID's integrated caller and aligner.

Use separate reports for HG002, HG003 and HG004, each with its own truth and
confidence files. Keep sample, assembly, read source, truth release and
preprocessing fixed when comparing configurations. Use independent samples
or regions to evaluate parameters selected on HG002. For each read length
(75, 100, 150 or 250), supply reads prepared at the intended experimental
depth. `--read-length` checks every read and records the input count and bases.
`--target-depth` records the intended input depth. Supply separate BED strata
for PAR, non-PAR X and Y, MT, STRs or other contexts present in the truth
release. Run a uniform ploidy with `--ploidy 1` or `--ploidy 2`. Pass the
caller ploidy file with two `--solid-arg` values for mixed-ploidy validation
and record metrics by region. For a synthetic experiment, use the generating
haplotype and known read origins as independent truth.

The comparator applies edits to a local reference sequence, compares possible
haplotype sequences in overlapping or adjacent records and respects GT and
phase sets. It searches bounded subsets, so a false positive next to an
equivalent MNP and its decomposed SNPs need not erase the true positives. It
tracks truth-side and call-side true positives separately for precision and
recall, and reports genotype concordance for matched truth alleles. MNPs
have their own class. INDEL results include length, homopolymer and tandem
repeat breakdowns. Optional BED strata use normalized allele coordinates.
The confidence mask requires the original record and normalized edit span
to be contained in a confident interval.

Limits and exclusions appear in the JSON report. The default cluster bound
is six records per side and a 2,048-base span. The scorer handles haploid
and diploid small sequence alleles. It excludes unresolved comparisons,
symbolic alleles, missing genotypes, over-limit overlap clusters and
normalization shifts beyond the scan limit. Zero denominators are JSON null.
Local comparison covers limited complex representations and phase sets.
Use audited large-scale haplotype benchmarking for whole-genome performance
claims.

Genotype quality calibration compares reported confidence with variant
genotype agreement against the truth VCF. It covers evaluated variant
records with GQ. MAPQ requires independent read-origin truth in a TSV with
header `qname<TAB>mate<TAB>chrom<TAB>pos1<TAB>strand`. Use mate 0 for
unpaired reads and 1 or 2 for paired reads. Supply primary SAM alignments
with `--alignments`, or a BAM with an available `--samtools` executable.
For non-windowed FASTQ runs, `--read-truth` also enables a SOLID BAM dump.
Position matching allows a configurable tolerance and requires the
expected contig and orientation. The results include unmapped and absent
truth reads. Variant truth alone cannot calibrate MAPQ.

Provide ordered `--stage name=genotyped.vcf` inputs for candidate or
intermediate sets. The report counts retained truth variants and the loss
from each preceding stage among jointly assessable variants. Use stages
with the same reference, confidence regions and sample.

Run the local regression tests with:

```bash
ACCURACY_KIRA_BT=target/debug/kira-bt python3 -m unittest discover -s tests -p accuracy_validation.py
```

Calling regressions use a known haploid SNP in both generated FASTQ and fixed
alignments, and a diploid FASTQ case with a SNP and an indel. The other tests
exercise shifted deletions, local haplotype equivalence, cis and trans
substitutions adjacent to insertions, multiple indels in repeats, genotype
disagreement, quality calibration and confidence masks with small independent
fixtures.

### Small human regression dataset

The [DeepVariant r1.10 test inputs](https://github.com/google/deepvariant/tree/r1.10/deepvariant/testdata/input)
include a matched NA12878 sample and NIST truth. Use the uncompressed
`ucsc.hg19.chr20.unittest.fasta.gz` reference, `NA12878_S1.chr20.10_10p1mb.bam`,
and the `test_nist.b37_chr20_100kbp_at_10mb` BED and compressed VCF.
The BED covers 8,999 bases and 49 evaluable variants. Compare the fixed BAM
with paired reads recovered using `samtools collate -u -O` followed by
`samtools fastq -n -1 r1.fq -2 r2.fq -0 /dev/null -s /dev/null -`.
This recovers 25,839 pairs of 101-base reads. The FASTQ comparison excludes
singletons and uses a regional reference, so it cannot measure whole-genome
mapping accuracy. Independent read origins are unavailable for this sample.
