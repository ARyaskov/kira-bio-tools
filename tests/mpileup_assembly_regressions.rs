#![cfg(feature = "cli")]

use std::path::Path;
use std::process::Command;

use anyhow::Result;
use clap::Parser;
use kira_bio_tools::bam::{BamReader, pileup::LiveRead};
use kira_bio_tools::cli::{args::MpileupArgs, commands::mpileup::run_mpileup_from_bams};
use noodles_sam::alignment::record::cigar::op::Kind;

const CONTIGS: [&str; 2] = ["chr2", "chr1"];

fn assembly_fixture(reference_path: &Path, threads: usize) -> Result<String> {
    let mut state = 33u64;
    let mut reference: Vec<_> = (0..120)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect();
    reference[58] = b'A';
    reference[59..63].copy_from_slice(b"CTAG");
    let bases = std::str::from_utf8(&reference)?;
    std::fs::write(reference_path, format!(">chr2\n{bases}\n>chr1\n{bases}\n"))?;
    let header = noodles_sam::io::Reader::new(
        &b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:120\n@SQ\tSN:chr1\tLN:120\n"[..],
    )
    .read_header()?;
    let mut reads = Vec::new();
    let mut insertion = reference.clone();
    insertion.splice(59..59, *b"GATC");
    for tid in 0..2 {
        for _ in 0..8 {
            reads.push(LiveRead::new(
                &insertion,
                &[40; 124],
                [(Kind::Match, 67), (Kind::Insertion, 4), (Kind::Match, 53)]
                    .into_iter()
                    .collect(),
                0,
                tid,
                60,
                0,
                0,
            ));
        }
    }
    let reader = BamReader::from_parts(
        reads,
        header,
        vec!["sample".into()],
        CONTIGS.iter().map(ToString::to_string).collect(),
    );
    let args = MpileupArgs::try_parse_from([
        "mpileup",
        "--assemble",
        "--no-BAQ",
        "--threads",
        &threads.to_string(),
        "-f",
        reference_path.to_str().unwrap(),
        "<memory>",
    ])?;
    let mut bytes = Vec::new();
    run_mpileup_from_bams(vec![reader], &args, &mut bytes)?;
    Ok(String::from_utf8(bytes)?)
}

#[test]
fn assembly_is_sorted_and_deduplicated_across_chunks_contigs_and_runs() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let reference = dir.path().join("ref.fa");
    let serial = assembly_fixture(&reference, 1)?;
    let parallel = assembly_fixture(&reference, 24)?;
    let repeated = assembly_fixture(&reference, 1)?;
    assert_eq!(serial, parallel);
    assert_eq!(serial, repeated);
    let mut preceding = (0, 0);
    let mut recovered = Vec::new();
    for row in serial.lines().filter(|line| !line.starts_with('#')) {
        let cols = row.split('\t').collect::<Vec<_>>();
        let reference_id = CONTIGS.iter().position(|chrom| *chrom == cols[0]).unwrap();
        let pos = cols[1].parse::<usize>()?;
        let curr = (reference_id, pos);
        assert!(preceding <= curr, "{preceding:?} precedes {row}");
        preceding = curr;
        if cols[7].split(';').any(|key| key == "ASSEMBLED") && cols[3] == "A" && cols[4] == "AGATC"
        {
            recovered.push((cols[0], pos));
        }
    }
    assert_eq!(recovered, [("chr2", 59), ("chr1", 59)], "{serial}");
    Ok(())
}

#[test]
#[ignore = "requires bcftools"]
fn bcftools_can_index_and_query_assembled_calls() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let reference = dir.path().join("ref.fa");
    let vcf = dir.path().join("calls.vcf");
    let bcf = dir.path().join("calls.bcf");
    std::fs::write(&vcf, assembly_fixture(&reference, 24)?)?;
    let tool = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let converted = Command::new(&tool)
        .args(["view", "-Ob", "-W=csi", "-o"])
        .arg(&bcf)
        .arg(&vcf)
        .output()?;
    assert!(
        converted.status.success(),
        "{}",
        String::from_utf8_lossy(&converted.stderr)
    );
    let queried = Command::new(tool)
        .args([
            "query",
            "-i",
            "INFO/ASSEMBLED=1",
            "-r",
            "chr2:59,chr1:59",
            "-f",
            "%CHROM\t%POS\t%REF\t%ALT\n",
        ])
        .arg(&bcf)
        .output()?;
    assert!(
        queried.status.success(),
        "{}",
        String::from_utf8_lossy(&queried.stderr)
    );
    assert_eq!(
        std::str::from_utf8(&queried.stdout)?,
        "chr2\t59\tA\tAGATC\nchr1\t59\tA\tAGATC\n"
    );
    Ok(())
}
