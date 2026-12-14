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

fn native_indels(bq: u8, mq: u8, deletion: bool, threads: &str) -> anyhow::Result<String> {
    let dir = tempfile::tempdir()?;
    let fasta = dir.path().join("ref.fa");
    let reference = b"GACATCGGATACTAGACGATCGACGTACGGATCAGGTCATCCGTTTAGCATATCTAACTG";
    std::fs::write(
        &fasta,
        format!(">chr1\n{}\n", std::str::from_utf8(reference)?),
    )?;
    let args = MpileupArgs::try_parse_from([
        "mpileup",
        "--native-layout",
        "-B",
        "-v",
        "-a",
        "AD,DP,PL,ADF,ADR,INFO/QS",
        "--threads",
        threads,
        "--fasta-ref",
        fasta.to_str().unwrap(),
        "<memory>",
    ])?;
    let mut reads = Vec::new();
    for i in 0..10 {
        let mut seq = reference.to_vec();
        let gap = if i >= 6 && deletion {
            seq.remove(30);
            Kind::Deletion
        } else {
            seq.insert(30, if i < 6 { b'C' } else { b'T' });
            Kind::Insertion
        };
        reads.push(LiveRead::new(
            &seq,
            &vec![bq; seq.len()],
            [
                (Kind::Match, 30),
                (gap, 1),
                (
                    Kind::Match,
                    (reference.len() - 30 - usize::from(gap == Kind::Deletion)) as u32,
                ),
            ]
            .into_iter()
            .collect(),
            0,
            0,
            mq,
            0,
            0,
        ));
    }
    let header =
        noodles_sam::io::Reader::new(format!("@SQ\tSN:chr1\tLN:{}\n", reference.len()).as_bytes())
            .read_header()?;
    let bam = BamReader::from_parts(reads, header, vec!["sample".into()], vec!["chr1".into()]);
    let mut out = Vec::new();
    run_mpileup_from_bams(vec![bam], &args, &mut out)?;
    Ok(String::from_utf8(out)?)
}

#[test]
fn native_indel_likelihoods_compete_and_respond_to_read_quality() -> anyhow::Result<()> {
    let mut likelihoods = Vec::new();
    for (bq, mq, del) in [
        (35, 60, false),
        (16, 60, false),
        (35, 19, false),
        (35, 60, true),
    ] {
        let out = native_indels(bq, mq, del, "1")?;
        let records = out
            .lines()
            .filter(|l| !l.starts_with('#'))
            .collect::<Vec<_>>();
        assert_eq!(records.len(), 1, "{out}");
        let fields = records[0].split('\t').collect::<Vec<_>>();
        assert_eq!(fields[1], "30");
        assert_eq!(
            (fields[3], fields[4]),
            if del { ("GA", "GCA,G") } else { ("G", "GC,GT") },
            "{bq} {mq} {del} {records:?}"
        );
        let sample = fields[8]
            .split(':')
            .zip(fields[9].split(':'))
            .collect::<std::collections::HashMap<_, _>>();
        assert_eq!(sample["GT"], "1/2", "{out}");
        assert_eq!(sample["AD"], "0,6,4");
        assert_eq!(sample["DP"], "10");
        let pls = sample["PL"]
            .split(',')
            .map(str::parse::<i32>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(pls.len(), 6);
        assert_eq!(pls[4], 0);
        likelihoods.push(pls);
        let parallel = native_indels(bq, mq, del, "3")?;
        assert_eq!(
            records,
            parallel
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
        );
    }
    assert_ne!(likelihoods[0], likelihoods[1]);
    assert_ne!(likelihoods[0], likelihoods[2]);
    Ok(())
}

#[test]
#[ignore = "requires bcftools"]
fn bcftools_recalls_competing_native_indels_from_their_likelihoods() -> anyhow::Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("native.vcf");
    for deletion in [false, true] {
        let input = native_indels(35, 60, deletion, "1")?;
        std::fs::write(&path, &input)?;
        let output = std::process::Command::new(
            std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into()),
        )
        .args(["call", "-m", "-v", "-Ov"])
        .arg(&path)
        .output()?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let fields = |text: &str| {
            let line = text.lines().find(|l| !l.starts_with('#')).unwrap();
            let parts = line.split('\t').collect::<Vec<_>>();
            let sample = parts[8]
                .split(':')
                .zip(parts[9].split(':'))
                .collect::<std::collections::HashMap<_, _>>();
            [
                parts[0],
                parts[1],
                parts[3],
                parts[4],
                sample["GT"],
                sample["PL"],
                sample["AD"],
            ]
            .map(str::to_owned)
        };
        assert_eq!(fields(&input), fields(std::str::from_utf8(&output.stdout)?));
    }
    Ok(())
}
