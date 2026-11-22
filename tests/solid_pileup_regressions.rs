#![cfg(feature = "cli")]

use std::path::Path;

use clap::Parser;
use kira_bio_tools::bam::{BamReader, pileup::LiveRead};
use kira_bio_tools::cli::{args::MpileupArgs, commands::mpileup::run_mpileup_from_bams};
use noodles_sam::alignment::record::cigar::op::Kind;

fn pileup_with_reference(fasta: &Path) -> anyhow::Result<Vec<u8>> {
    let args = MpileupArgs::try_parse_from([
        "mpileup",
        "--native-layout",
        "--threads",
        "1",
        "--fasta-ref",
        fasta.to_str().unwrap(),
        "<memory>",
    ])?;
    let read = LiveRead::new(
        b"ACGT",
        &[30; 4],
        [(Kind::Match, 4)].into_iter().collect(),
        0,
        0,
        60,
        0,
        0,
    );
    let header = noodles_sam::io::Reader::new(&b"@SQ\tSN:chr1\tLN:16\n"[..]).read_header()?;
    let bam = BamReader::from_parts(
        vec![read],
        header,
        vec!["sample".into()],
        vec!["chr1".into()],
    );
    let mut out = Vec::new();
    run_mpileup_from_bams(vec![bam], &args, &mut out)?;
    Ok(out)
}

#[test]
fn fused_pileup_reports_reference_read_errors_and_missing_contigs() {
    let dir = tempfile::tempdir().unwrap();
    let truncated = dir.path().join("truncated.fa");
    std::fs::write(&truncated, b">chr1\nACGT\nAA\n").unwrap();
    std::fs::write(dir.path().join("truncated.fa.fai"), b"chr1\t16\t6\t4\t5\n").unwrap();
    let error = pileup_with_reference(&truncated).unwrap_err();
    assert!(format!("{error:#}").contains("read contig chr1"));

    let missing = dir.path().join("missing.fa");
    std::fs::write(&missing, b">other\nNNNN\n").unwrap();
    let error = pileup_with_reference(&missing).unwrap_err();
    assert!(format!("{error:#}").contains("reference contig chr1 is missing"));

    let ambiguous = dir.path().join("ambiguous.fa");
    std::fs::write(&ambiguous, b">chr1\nNNNNNNNNNNNNNNNN\n").unwrap();
    let vcf = String::from_utf8(pileup_with_reference(&ambiguous).unwrap()).unwrap();
    assert!(vcf.lines().all(|line| line.starts_with('#')));
}
