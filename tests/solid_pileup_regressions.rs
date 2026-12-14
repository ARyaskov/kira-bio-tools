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

#[test]
fn fused_pileup_with_reordered_fasta_uses_the_named_contig() {
    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let chr2_header = format!(">chr2 {}\r\n", "description".repeat(128));
    let chr2 = format!("{chr2_header}TTTT\r\nTTTT\r\nTTTT\r\nTTTT\r\n");
    let chr1_header = ">chr1 description\r\n";
    let chr1 = format!("{chr1_header}ACGT\r\nAAAA\r\nCCCC\r\nGGGG\r\n");
    std::fs::write(&reference, format!("{chr2}{chr1}")).unwrap();

    let expected = pileup_with_reference(&reference).unwrap();
    assert!(
        std::str::from_utf8(&expected)
            .unwrap()
            .lines()
            .any(|line| line.starts_with("chr1\t1\t.\tA\t"))
    );

    let chr1_offset = chr2.len() + chr1_header.len();
    let chr2_offset = chr2_header.len();
    std::fs::write(&fai, format!("chr2\t16\t{chr2_offset}\t4\t6\n")).unwrap();
    assert_eq!(pileup_with_reference(&reference).unwrap(), expected);
    std::fs::write(
        &fai,
        format!("chr2\t16\t{chr2_offset}\t4\t6\nchr1\t16\t{chr1_offset}\t4\t6\n"),
    )
    .unwrap();
    assert_eq!(pileup_with_reference(&reference).unwrap(), expected);

    std::fs::write(
        &fai,
        format!("chr1\t16\t{chr2_offset}\t4\t6\nchr2\t16\t{chr1_offset}\t4\t6\n"),
    )
    .unwrap();
    assert_eq!(pileup_with_reference(&reference).unwrap(), expected);
}

#[test]
fn fused_pileup_rejects_a_fai_that_truncates_a_contig() {
    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fa");
    std::fs::write(&reference, b">chr1\nACGT\nAAAA\nCCCC\nGGGG\n").unwrap();
    std::fs::write(dir.path().join("ref.fa.fai"), b"chr1\t4\t6\t4\t5\n").unwrap();
    let error = pileup_with_reference(&reference).unwrap_err();
    assert!(format!("{error:#}").contains("FASTA sequence length differs from indexed length 4"));
}

#[test]
fn solid_nm_weighting_uses_one_length_estimate_across_windows() {
    use kira_bio_tools::cli::{args::SolidArgs, commands::solid::cmd_solid};
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fa");
    let fastq = dir.path().join("reads.fq");
    let mut state = 314159u64;
    let mut sequence = || {
        (0..2000)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect::<Vec<_>>()
    };
    let first = sequence();
    let second = sequence();
    let mut bases = first.clone();
    bases.resize(1_000_000, b'N');
    bases.extend_from_slice(&second);
    let mut fasta = std::io::BufWriter::new(std::fs::File::create(&reference).unwrap());
    writeln!(fasta, ">chr1").unwrap();
    for line in bases.chunks(80) {
        fasta.write_all(line).unwrap();
        fasta.write_all(b"\n").unwrap();
    }
    fasta.flush().unwrap();
    drop(fasta);
    let mut fq = std::io::BufWriter::new(std::fs::File::create(&fastq).unwrap());
    for i in 0..32 {
        let start = 100 + i;
        for (name, reference, len) in [("short", &first, 150), ("long", &second, 400)] {
            let mut read = reference[start..start + len].to_vec();
            let step = if len == 150 { 200 } else { 20 };
            for pos in (150..250).step_by(step) {
                if let Some(base) = read.get_mut(pos - start) {
                    *base = if *base == b'A' { b'T' } else { b'A' };
                }
            }
            writeln!(
                fq,
                "@{name}{i}\n{}\n+\n{}",
                std::str::from_utf8(&read).unwrap(),
                "I".repeat(len)
            )
            .unwrap();
        }
    }
    fq.flush().unwrap();
    drop(fq);
    let run = |filename: &str, window_mb: &str| {
        let out = dir.path().join(filename);
        let args = SolidArgs::try_parse_from([
            "solid",
            "--aligner-ref",
            reference.to_str().unwrap(),
            "--aligner-r1",
            fastq.to_str().unwrap(),
            "--mpileup-nm-weight",
            "2,0.18",
            "--mpileup-min-bq",
            "25",
            "--window-mb",
            window_mb,
            "--threads",
            "1",
            "-o",
            out.to_str().unwrap(),
        ])
        .unwrap();
        cmd_solid(args).unwrap();
        std::fs::read_to_string(out).unwrap()
    };
    let whole = run("whole.vcf", "0");
    let windowed = run("windowed.vcf", "1");
    assert!(whole.lines().any(|line| line.starts_with("chr1\t151\t")));
    assert!(
        whole
            .lines()
            .any(|line| line.starts_with("chr1\t1000151\t"))
    );
    assert_eq!(whole, windowed);
}
