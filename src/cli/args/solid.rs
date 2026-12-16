use std::path::PathBuf;

use clap::Parser;

use super::IndelRealignment;
use crate::bam::baq::NmWeight;

/// Fused single-binary pipeline: align → coordinate-sort → markdup → mpileup →
/// call.
///
/// Aligner-stage options use the `--aligner-*` prefix (mirroring kira-ls-aligner
/// `mem`), the in-memory BAM stage uses `--bam-*`, mpileup uses `--mpileup-*`,
/// and the optional caller uses `--call-*`.
#[derive(Parser, Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct SolidArgs {
    #[arg(
        long,
        value_name = "JSON",
        help = "Write a JSON report with provenance, alignment, coverage, calls, timings and output checksums (after collection for distributed jobs)"
    )]
    #[serde(skip)]
    pub aligner_report: Option<PathBuf>,

    #[arg(skip)]
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub(crate) collect_metrics: bool,

    #[arg(
        long,
        help = "Build both minimizer tables for reads of 500 bases or longer"
    )]
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub aligner_mixed_lengths: bool,

    #[arg(
        long = "aligner-mapq-calibration",
        value_name = "TSV",
        help = "Empirical MAPQ profile from aligner eval"
    )]
    #[serde(skip)]
    pub aligner_mapq_file: Option<PathBuf>,

    #[arg(skip)]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aligner_mapq_calibration: Option<String>,

    /// Reference FASTA (shared by the aligner and mpileup/BAQ).
    #[arg(long = "aligner-ref", value_name = "REF")]
    pub aligner_ref: PathBuf,

    /// Prebuilt kira-ls-aligner index (`.kiraidx`). Built in memory if omitted.
    #[arg(long = "aligner-index", value_name = "IDX")]
    pub aligner_index: Option<PathBuf>,

    /// R1 FASTQ(.gz).
    #[arg(long = "aligner-r1", value_name = "R1")]
    pub aligner_r1: PathBuf,

    /// R2 FASTQ(.gz) for paired-end. Omit for single-end.
    #[arg(long = "aligner-r2", value_name = "R2")]
    pub aligner_r2: Option<PathBuf>,

    /// Read group fields, e.g. `ID:hg002\tSM:HG002\tLB:lib1\tPL:ILLUMINA`.
    #[arg(long = "aligner-rg", value_name = "RG")]
    pub aligner_rg: Option<String>,

    /// Proper-pair window `MIN,MAX[,MEAN,SD]`; the run-time estimator refines it.
    #[arg(long = "aligner-insert-size", default_value = "0,1000,200,50")]
    pub aligner_insert_size: String,

    /// Aligner batch size in bases.
    #[arg(long = "aligner-batch", default_value_t = 1_000_000)]
    pub aligner_batch: usize,

    /// Mark PCR/optical duplicates during the in-memory coordinate sort.
    #[arg(long = "bam-markdup", default_value_t = false)]
    pub bam_markdup: bool,

    /// mpileup FORMAT/INFO annotations.
    #[arg(long = "mpileup-annotate", default_value = "AD,DP,SP")]
    pub mpileup_annotate: String,

    /// mpileup max depth (0 = unlimited).
    #[arg(long = "mpileup-max-depth", default_value_t = 0)]
    pub mpileup_max_depth: u32,

    /// Emit variant sites only (skip ref-only positions).
    #[arg(long = "mpileup-variants-only", default_value_t = true)]
    pub mpileup_variants_only: bool,

    /// Minimum read mapping quality for the mpileup stage. Applied IN-STREAM during the in-memory
    /// pileup (no intermediate BAM is written). 20 matches the validated `samtools view -q 20` step.
    #[arg(long = "mpileup-min-mq", default_value_t = 0, value_parser = clap::value_parser!(u32).range(0..=255))]
    pub mpileup_min_mq: u32,

    /// Minimum base quality for the mpileup stage. 6 is the validated chr20 optimum
    /// (with NM-aware weighting) for SNP recall; 13 is the samtools default.
    #[arg(long = "mpileup-min-bq", default_value_t = 13, value_parser = clap::value_parser!(u32).range(0..=255))]
    pub mpileup_min_bq: u32,

    /// NM-aware quality weighting for the mpileup stage: `off`, `auto`, or
    /// `FULL,SLOPE`. Suppresses paralog misplacements the aligner still lets
    /// through. `KIRA_NM_WEIGHT` sets it when the flag is absent.
    #[arg(
        long = "mpileup-nm-weight",
        env = "KIRA_NM_WEIGHT",
        default_value = "off"
    )]
    pub mpileup_nm_weight: NmWeight,

    /// Pair-HMM realignment of indel candidates in the mpileup stage: `off`,
    /// `ins` or `all`. `KIRA_INDEL_REALIGN` sets it when the flag is absent.
    #[arg(
        long = "mpileup-indel-realign",
        env = "KIRA_INDEL_REALIGN",
        default_value = "off"
    )]
    pub mpileup_indel_realign: IndelRealignment,

    /// Run the variant caller on the pileup, in-stream, so the pipeline emits a
    /// called VCF instead of the pileup's per-site maximum-likelihood genotypes.
    /// Off by default: it changes what the output VCF means.
    #[arg(long = "call", default_value_t = false)]
    pub call: bool,

    #[arg(
        long,
        requires = "call",
        help = "Apply the historical diploid candidate caller before the requested caller"
    )]
    #[serde(default = "legacy_manifest", skip_serializing_if = "is_legacy")]
    pub legacy_call: bool,

    /// Ploidy for the call stage: 1 (haploid), 2 (diploid) or 0 (no call).
    #[arg(long = "call-ploidy", value_name = "N", default_value_t = 2, requires = "call", value_parser = clap::value_parser!(u8).range(0..=2))]
    pub call_ploidy: u8,

    /// Region-dependent ploidy for the call stage: `chrom beg end sex ploidy`,
    /// as in `bcftools call --ploidy-file`. Supply `--call-sex` to select sex-specific rows.
    #[arg(long = "call-ploidy-file", value_name = "FILE", requires = "call")]
    pub call_ploidy_file: Option<PathBuf>,

    #[arg(long, value_name = "LABEL", requires_all = ["call", "call_ploidy_file"], help = "Sex label of the sample in the ploidy file")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub call_sex: Option<String>,

    /// Use the consensus caller (`call -c`) instead of the multiallelic one.
    #[arg(long = "call-consensus", default_value_t = false, requires = "call")]
    pub call_consensus: bool,

    /// Extra FORMAT tags from the call stage, e.g. `GQ` or `GQ,GP`.
    #[arg(long = "call-annotate", value_name = "TAGS", requires = "call")]
    pub call_annotate: Option<String>,

    /// Mutation rate prior for the call stage (`bcftools call -P`).
    #[arg(
        long = "call-prior",
        value_name = "FLOAT",
        default_value_t = 1.1e-3,
        requires = "call"
    )]
    pub call_prior: f64,

    /// Number of threads.
    #[arg(short = 't', long = "threads", default_value_t = 8)]
    pub threads: usize,

    /// Process the genome in reference windows of this many megabases instead of
    /// holding every alignment in memory at once.
    ///
    /// The default (0) keeps the whole run resident — fastest, but peak memory
    /// scales with the input (~12 GB for a 30x human chr20). With a window size
    /// set, alignments are spilled to temporary BAMs bucketed by reference window
    /// and each window is sorted, deduplicated and called on its own, bounding
    /// peak memory by one window's depth. Smaller windows mean lower peak memory
    /// and more temporary I/O; 32 is a reasonable starting point.
    #[arg(long = "window-mb", value_name = "MB", default_value_t = 0)]
    pub window_mb: u32,

    /// Directory for the windowed mode's temporary BAMs (default: alongside the
    /// output VCF).
    #[arg(long = "window-tmpdir", value_name = "DIR")]
    pub window_tmpdir: Option<PathBuf>,

    #[arg(
        long,
        value_name = "DIR",
        help = "Export coordinate windows as jobs for solid-jobs"
    )]
    pub export_jobs: Option<PathBuf>,

    #[arg(short = 'O', long, value_parser = ["v", "z", "b", "u"], help = "Output format (v VCF, z BGZF VCF, b BGZF BCF, u raw BCF)")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output_type: Option<String>,

    #[arg(short = 'W', long, num_args = 0..=1, default_missing_value = "csi", value_parser = ["csi", "tbi"], help = "Index compressed output after writing")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub write_index: Option<String>,

    #[arg(
        short = 'g',
        long,
        value_name = "INT[,INT...]",
        conflicts_with = "mpileup_variants_only",
        help = "Group covered reference sites by minimum depth thresholds"
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gvcf: Option<String>,

    #[arg(
        short = 'o',
        long,
        value_name = "FILE",
        default_value = "-",
        default_value_if("export_jobs", clap::builder::ArgPredicate::IsPresent, "calls.vcf"),
        help = "Output file or - for stdout"
    )]
    pub output: PathBuf,
}

impl SolidArgs {
    pub(crate) fn load_mapq_profile(&mut self) -> anyhow::Result<()> {
        if let Some(path) = &self.aligner_mapq_file {
            use anyhow::Context;
            self.aligner_mapq_calibration =
                Some(std::fs::read_to_string(path).with_context(|| {
                    format!("read --aligner-mapq-calibration {}", path.display())
                })?);
        }
        Ok(())
    }

    pub(crate) fn validate(&self) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.mpileup_min_bq <= 255,
            "--mpileup-min-bq must be between 0 and 255"
        );
        anyhow::ensure!(
            self.mpileup_min_mq <= 255,
            "--mpileup-min-mq must be between 0 and 255"
        );
        anyhow::ensure!(
            self.call
                || !(self.call_annotate.is_some()
                    || self.call_consensus
                    || self.call_ploidy_file.is_some()
                    || self.call_sex.is_some()
                    || self.call_ploidy != 2
                    || self.call_prior != 1.1e-3),
            "--call-* options require --call"
        );
        anyhow::ensure!(
            self.call_sex.is_none() || self.call_ploidy_file.is_some(),
            "--call-sex requires --call-ploidy-file"
        );
        Ok(())
    }
}

fn legacy_manifest() -> bool {
    true
}

fn is_legacy(value: &bool) -> bool {
    *value
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn old_manifests_retain_their_call_stage() {
        let args = SolidArgs::try_parse_from([
            "solid",
            "--aligner-ref",
            "ref.fa",
            "--aligner-r1",
            "r1.fq",
            "--call",
            "-o",
            "out.vcf",
        ])
        .unwrap();
        let mut manifest = serde_json::to_value(&args).unwrap();
        assert_eq!(manifest["legacy_call"], false);
        manifest.as_object_mut().unwrap().remove("legacy_call");
        let legacy: SolidArgs = serde_json::from_value(manifest.clone()).unwrap();
        assert!(legacy.legacy_call);
        assert_eq!(serde_json::to_value(legacy).unwrap(), manifest);
    }

    #[test]
    fn mapping_quality_must_fit_in_one_byte() {
        let parse = |quality| {
            SolidArgs::try_parse_from([
                "solid",
                "--aligner-ref",
                "reference.fa",
                "--aligner-r1",
                "reads.fq",
                "--output",
                "output.vcf",
                "--mpileup-min-mq",
                quality,
            ])
        };
        assert_eq!(parse("255").unwrap().mpileup_min_mq, 255);
        assert!(parse("256").is_err());
    }
}
