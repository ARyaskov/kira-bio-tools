#![cfg(feature = "cli")]

use std::io::Write;
use std::path::{Path, PathBuf};

use clap::Parser;

use kira_bio_tools::VcfReader;
use kira_bio_tools::call::stream::{CallConfig, call_stream};
use kira_bio_tools::cli::args::SolidArgs;
use kira_bio_tools::cli::commands::solid::cmd_solid;

/// Deterministic pseudo-random DNA.
fn dna(len: usize, mut state: u64) -> Vec<u8> {
    let alphabet = b"ACGT";
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            alphabet[(state >> 60) as usize & 3]
        })
        .collect()
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn substitute(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

/// Reads sampled from a donor copy of the reference carrying substitutions at
/// fixed positions, so the pileup sees real variant sites.
fn make_fixture(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let reference = dna(50_000, 0xC0FFEE);
    let ref_path = dir.join("ref.fa");
    let mut f = std::fs::File::create(&ref_path).unwrap();
    writeln!(f, ">chrT").unwrap();
    for _ in 0..16_333 {
        writeln!(f, "{}", "N".repeat(60)).unwrap();
    }
    writeln!(f, "{}", "N".repeat(20)).unwrap();
    for chunk in reference.chunks(60) {
        f.write_all(chunk).unwrap();
        f.write_all(b"\n").unwrap();
    }
    drop(f);

    let mut donor = reference.clone();
    for pos in [5_000usize, 12_500, 20_000, 31_000, 44_000] {
        donor[pos] = substitute(donor[pos]);
    }

    let r1_path = dir.join("r1.fq");
    let r2_path = dir.join("r2.fq");
    let mut f1 = std::fs::File::create(&r1_path).unwrap();
    let mut f2 = std::fs::File::create(&r2_path).unwrap();
    let qual: String = "I".repeat(150);
    let mut state = 0x1234_5678u64;
    for i in 0..2_000 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let frag = 300 + (state >> 55) as usize % 100;
        let start = (state >> 20) as usize % (donor.len() - frag - 1);
        let r1 = donor[start..start + 150].to_vec();
        let r2: Vec<u8> = donor[start + frag - 150..start + frag]
            .iter()
            .rev()
            .map(|&b| complement(b))
            .collect();
        writeln!(f1, "@rd{i}/1\n{}\n+\n{qual}", String::from_utf8_lossy(&r1)).unwrap();
        writeln!(f2, "@rd{i}/2\n{}\n+\n{qual}", String::from_utf8_lossy(&r2)).unwrap();
    }
    drop(f1);
    drop(f2);
    (ref_path, r1_path, r2_path)
}

fn run_solid(ref_path: &Path, r1: &Path, r2: &Path, out: &Path, extra: &[&str]) {
    let mut argv: Vec<String> = vec![
        "solid".into(),
        "--aligner-ref".into(),
        ref_path.display().to_string(),
        "--aligner-r1".into(),
        r1.display().to_string(),
        "--aligner-r2".into(),
        r2.display().to_string(),
        "--aligner-rg".into(),
        "ID:t\\tSM:testsample".into(),
        "--threads".into(),
        "2".into(),
        "--output".into(),
        out.display().to_string(),
    ];
    argv.extend(extra.iter().map(|s| s.to_string()));
    let args = SolidArgs::try_parse_from(&argv).unwrap();
    cmd_solid(args).unwrap();
}

fn data_lines(vcf: &str) -> Vec<&str> {
    vcf.lines().filter(|l| !l.starts_with('#')).collect()
}

#[test]
fn solid_applies_max_depth_in_whole_and_windowed_runs() {
    let dir = tempfile::tempdir().unwrap();
    let (reference, r1, r2) = make_fixture(dir.path());
    let unlimited = dir.path().join("unlimited.vcf");
    let capped = dir.path().join("capped.vcf");
    let windowed = dir.path().join("windowed-capped.vcf");
    run_solid(&reference, &r1, &r2, &unlimited, &[]);
    run_solid(&reference, &r1, &r2, &capped, &["--mpileup-max-depth", "2"]);
    run_solid(
        &reference,
        &r1,
        &r2,
        &windowed,
        &["--mpileup-max-depth", "2", "--window-mb", "1"],
    );
    let unlimited = std::fs::read_to_string(unlimited).unwrap();
    let capped = std::fs::read_to_string(capped).unwrap();
    let windowed = std::fs::read_to_string(windowed).unwrap();
    assert!(!data_lines(&unlimited).is_empty());
    assert_ne!(data_lines(&capped), data_lines(&unlimited));
    assert_eq!(data_lines(&capped), data_lines(&windowed));
}

fn sample_col(line: &str) -> &str {
    line.split('\t').nth(9).expect("sample column")
}

/// Apply the caller to an already-written pileup VCF, the step-by-step way.
fn call_separately(pileup: &Path, cfg: CallConfig) -> String {
    let mut reader = VcfReader::open(pileup).unwrap();
    let headers = reader.header().unwrap();
    let mut records = Vec::new();
    while let Some(rec) = reader.next_record().unwrap() {
        records.push(rec);
    }
    let mut out: Vec<u8> = Vec::new();
    call_stream(records, &headers, cfg, &mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn legacy_call_matches_the_separate_call_step() {
    let dir = tempfile::tempdir().unwrap();
    let (ref_path, r1, r2) = make_fixture(dir.path());

    // Pileup only — what the pipeline emitted before the call stage existed.
    let raw = dir.path().join("raw.vcf");
    run_solid(&ref_path, &r1, &r2, &raw, &[]);
    let raw_text = std::fs::read_to_string(&raw).unwrap();
    assert!(
        !data_lines(&raw_text).is_empty(),
        "fixture produced no pileup sites"
    );

    let fused = dir.path().join("called.vcf");
    run_solid(&ref_path, &r1, &r2, &fused, &["--call", "--legacy-call"]);
    let fused_text = std::fs::read_to_string(&fused).unwrap();

    let expected = call_separately(
        &raw,
        CallConfig {
            variants_only: true,
            ..CallConfig::default()
        },
    );
    assert_eq!(
        fused_text, expected,
        "fused call differs from the separate call step"
    );
    assert!(!data_lines(&fused_text).is_empty(), "no sites called");
}

#[test]
fn haploid_call_stage_emits_single_allele_genotypes() {
    let dir = tempfile::tempdir().unwrap();
    let (ref_path, r1, r2) = make_fixture(dir.path());

    let diploid = dir.path().join("diploid.vcf");
    run_solid(&ref_path, &r1, &r2, &diploid, &["--call"]);
    let diploid_text = std::fs::read_to_string(&diploid).unwrap();
    let diploid_calls = data_lines(&diploid_text);
    assert!(!diploid_calls.is_empty());
    assert!(
        diploid_calls.iter().all(|l| sample_col(l).contains('/')),
        "diploid run should emit paired genotypes"
    );

    let haploid = dir.path().join("haploid.vcf");
    run_solid(
        &ref_path,
        &r1,
        &r2,
        &haploid,
        &["--call", "--call-ploidy", "1"],
    );
    let haploid_text = std::fs::read_to_string(&haploid).unwrap();
    let haploid_calls = data_lines(&haploid_text);
    assert!(!haploid_calls.is_empty());
    for line in &haploid_calls {
        let gt = sample_col(line);
        assert!(
            !gt.contains('/'),
            "haploid run emitted a diploid genotype: {gt} in {line}"
        );
    }
    // The two runs see the same reads, so a ploidy change must not silently
    // change which sites are called.
    assert_eq!(haploid_calls.len(), diploid_calls.len());
}

#[test]
fn windowed_mode_runs_the_call_stage_too() {
    let dir = tempfile::tempdir().unwrap();
    let (ref_path, r1, r2) = make_fixture(dir.path());

    let whole = dir.path().join("whole.vcf");
    run_solid(
        &ref_path,
        &r1,
        &r2,
        &whole,
        &["--call", "--call-ploidy", "1", "--bam-markdup"],
    );
    let whole_text = std::fs::read_to_string(&whole).unwrap();

    let windowed = dir.path().join("windowed.vcf");
    run_solid(
        &ref_path,
        &r1,
        &r2,
        &windowed,
        &[
            "--call",
            "--call-ploidy",
            "1",
            "--bam-markdup",
            "--window-mb",
            "1",
        ],
    );
    let windowed_text = std::fs::read_to_string(&windowed).unwrap();

    let calls = data_lines(&whole_text);
    assert!(!calls.is_empty());
    let positions: Vec<u32> = calls
        .iter()
        .map(|line| line.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert!(positions.iter().any(|p| *p < 1_000_000));
    assert!(positions.iter().any(|p| *p > 1_000_000));
    assert!(positions.contains(&1_000_001));
    assert_eq!(
        positions,
        [985_001, 992_501, 1_000_001, 1_011_001, 1_024_001]
    );
    for call in &calls {
        assert_eq!(sample_col(call).split(':').next(), Some("1"));
    }
    assert_eq!(data_lines(&windowed_text), calls);
    assert_eq!(windowed_text, whole_text);
}

#[test]
fn windowed_call_emits_a_boundary_insertion_once() {
    boundary_insertion(32, false);
}

#[test]
fn haploid_indel_is_normalized_before_phred_clipping() {
    boundary_insertion(20, true);
}

fn boundary_insertion(inserted: usize, haploid: bool) {
    let dir = tempfile::tempdir().unwrap();
    let reference = dna(2000, 0x7C45AD);
    let prefix = 999_000;
    let reference_path = dir.path().join("ref.fa");
    let mut fasta = std::io::BufWriter::new(std::fs::File::create(&reference_path).unwrap());
    writeln!(fasta, ">chrT").unwrap();
    let mut bases = vec![b'N'; prefix];
    bases.extend_from_slice(&reference);
    for line in bases.chunks(80) {
        fasta.write_all(line).unwrap();
        fasta.write_all(b"\n").unwrap();
    }
    fasta.flush().unwrap();
    drop(fasta);

    let insertion = [substitute(reference[999]); 3];
    let mut donor = reference.clone();
    donor.splice(1000..1000, insertion);
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let mut first = std::fs::File::create(&r1).unwrap();
    let mut second = std::fs::File::create(&r2).unwrap();
    let quality = "I".repeat(150);
    for i in 0..32 {
        let start = 900 + i;
        let donor = if i < inserted { &donor } else { &reference };
        let forward = &donor[start..start + 150];
        let reverse: Vec<u8> = donor[start + 50..start + 200]
            .iter()
            .rev()
            .map(|&base| complement(base))
            .collect();
        writeln!(
            first,
            "@p{i}/1\n{}\n+\n{quality}",
            std::str::from_utf8(forward).unwrap()
        )
        .unwrap();
        writeln!(
            second,
            "@p{i}/2\n{}\n+\n{quality}",
            std::str::from_utf8(&reverse).unwrap()
        )
        .unwrap();
    }
    drop((first, second));

    let whole = dir.path().join("whole.vcf");
    let mut args = vec!["--call"];
    if haploid {
        args.extend(["--call-ploidy", "1", "--call-annotate", "GQ,GP"]);
    }
    run_solid(&reference_path, &r1, &r2, &whole, &args);
    args.extend(["--window-mb", "1"]);
    let windowed = dir.path().join("windowed.vcf");
    run_solid(&reference_path, &r1, &r2, &windowed, &args);
    let whole = std::fs::read_to_string(whole).unwrap();
    let windowed = std::fs::read_to_string(windowed).unwrap();
    assert_eq!(windowed, whole);
    let matching_calls = data_lines(&windowed)
        .into_iter()
        .filter(|line| {
            let mut columns = line.split('\t');
            columns.nth(1) == Some("1000000")
                && columns.nth(1).is_some_and(|allele| allele.len() == 1)
                && columns.next().is_some_and(|allele| {
                    allele.ends_with(std::str::from_utf8(&insertion).unwrap())
                })
        })
        .collect::<Vec<_>>();
    assert_eq!(matching_calls.len(), 1, "{windowed}");
    if haploid {
        assert_eq!(sample_field(matching_calls[0], "GT"), "1");
        assert_eq!(sample_field(matching_calls[0], "GP").split(',').count(), 2);
        assert!(sample_field(matching_calls[0], "PL").ends_with(",0"));
    }
    assert_eq!(
        sample_field(matching_calls[0], "AD"),
        format!("{},{}", 32 - inserted, inserted)
    );
    assert_eq!(sample_field(matching_calls[0], "DP"), "32");
}

#[test]
fn all_unmapped_windowed_input_still_emits_a_header() {
    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fa");
    std::fs::write(
        &reference,
        format!(">chrT\n{}\n", String::from_utf8(dna(5000, 123)).unwrap()),
    )
    .unwrap();
    let reads = dir.path().join("unmapped.fq");
    std::fs::write(
        &reads,
        format!("@u\n{}\n+\n{}\n", "N".repeat(150), "I".repeat(150)),
    )
    .unwrap();
    let out = dir.path().join("out.vcf");
    let args = SolidArgs::try_parse_from([
        "solid",
        "--aligner-ref",
        reference.to_str().unwrap(),
        "--aligner-r1",
        reads.to_str().unwrap(),
        "--threads",
        "1",
        "--window-mb",
        "1",
        "--call",
        "-o",
        out.to_str().unwrap(),
    ])
    .unwrap();
    cmd_solid(args).unwrap();
    let output = std::fs::read_to_string(out).unwrap();
    assert!(output.contains("#CHROM\t"));
    assert!(data_lines(&output).is_empty());
}

#[test]
fn windowed_solid_without_markdup_matches_the_unwindowed_calls() {
    let dir = tempfile::tempdir().unwrap();
    let (reference, r1, r2) = make_fixture(dir.path());
    let whole = dir.path().join("whole.vcf");
    let windowed = dir.path().join("windowed.vcf");
    run_solid(
        &reference,
        &r1,
        &r2,
        &whole,
        &["--call", "--mpileup-nm-weight", "off"],
    );
    run_solid(
        &reference,
        &r1,
        &r2,
        &windowed,
        &["--call", "--mpileup-nm-weight", "off", "--window-mb", "1"],
    );
    let whole = std::fs::read_to_string(whole).unwrap();
    let windowed = std::fs::read_to_string(windowed).unwrap();
    let expected = data_lines(&whole);
    assert!(!expected.is_empty());
    assert_eq!(data_lines(&windowed), expected);
}

fn sample_field<'a>(line: &'a str, key: &str) -> &'a str {
    let keys = line.split('\t').nth(8).unwrap();
    let index = keys.split(':').position(|k| k == key).unwrap();
    sample_col(line).split(':').nth(index).unwrap()
}

#[test]
fn solid_resolves_an_inverted_copy_and_a_deletion_in_a_long_repeat() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let first = dir.path().join("r1.fq");
    let second = dir.path().join("r2.fq");
    let mut reference = dna(2400, 37);
    reference[500] = b'T';
    reference[1400] = b'T';
    reference[1401..1433].copy_from_slice(&b"AAAC".repeat(8));
    reference[1433..1437].copy_from_slice(b"AATG");
    let reverse = |bases: &[u8]| {
        bases
            .iter()
            .rev()
            .copied()
            .map(complement)
            .collect::<Vec<_>>()
    };
    let mut copy = reverse(&reference[400..601]);
    copy[100] = complement(b'G');
    reference[2000..2201].copy_from_slice(&copy);
    std::fs::write(&fasta, [b">chrT\n".as_slice(), &reference, b"\n"].concat()).unwrap();
    let calibration = dir.path().join("identity.tsv");
    let mut profile = String::from("# kira-mapq-calibration v1\n");
    for q in 0..255 {
        profile.push_str(&format!("{q}\t{q}\n"));
    }
    std::fs::write(&calibration, profile).unwrap();
    for variant in [false, true] {
        let mut reads = [Vec::new(), Vec::new()];
        for i in 0..42 {
            let mut donor = reference.clone();
            if variant {
                if i % 3 == 1 {
                    donor[500] = b'G';
                }
                donor.drain(1401..1405);
            }
            for locus in [500, 1400] {
                let start = locus - 10 - i * 19 % 82 - (i % 2) * 220;
                let mate = reverse(&donor[start + 220..start + 321]);
                for (out, seq) in reads.iter_mut().zip([&donor[start..start + 101], &mate]) {
                    writeln!(
                        out,
                        "@pair{locus}_{i}\n{}\n+\n{}",
                        std::str::from_utf8(seq).unwrap(),
                        "I".repeat(101)
                    )
                    .unwrap();
                }
            }
        }
        std::fs::write(&first, &reads[0]).unwrap();
        std::fs::write(&second, &reads[1]).unwrap();
        if variant {
            let path = dir.path().join("calibrated.vcf");
            run_solid(
                &fasta,
                &first,
                &second,
                &path,
                &[
                    "--call",
                    "--aligner-mapq-calibration",
                    calibration.to_str().unwrap(),
                ],
            );
            let vcf = std::fs::read_to_string(path).unwrap();
            let records = data_lines(&vcf);
            assert_eq!(records.len(), 1, "{records:?}");
            assert!(records[0].starts_with("chrT\t1401\t.\tTAAAC\tT\t"));
        }
        for (label, options) in [
            ("default", &[][..]),
            ("call", &["--call"][..]),
            (
                "window",
                &[
                    "--call",
                    "--window-mb",
                    "1",
                    "--mpileup-indel-realign",
                    "all",
                ][..],
            ),
        ] {
            let path = dir.path().join(format!("{label}-{variant}.vcf"));
            run_solid(&fasta, &first, &second, &path, options);
            let vcf = std::fs::read_to_string(path).unwrap();
            let records = data_lines(&vcf);
            if !variant {
                assert!(records.is_empty(), "{label}: {records:?}");
                continue;
            }
            let calls: Vec<_> = records
                .iter()
                .map(|row| {
                    let cols: Vec<_> = row.split('\t').collect();
                    (cols[1], cols[3], cols[4], sample_field(row, "GT"))
                })
                .collect();
            assert_eq!(
                calls,
                [("501", "T", "G", "0/1"), ("1401", "TAAAC", "T", "1/1")],
                "{label}: {records:?}"
            );
        }
    }
}

fn mixed_depth_fixture(dir: &Path) {
    let reference = dna(2500, 0x77ef7c);
    std::fs::write(
        dir.join("ref.fa"),
        format!(">chrT\n{}\n", std::str::from_utf8(&reference).unwrap()),
    )
    .unwrap();
    let mut fastq = std::fs::File::create(dir.join("r1.fq")).unwrap();
    for (pos, depth, alt) in [(500, 25, 4), (1000, 18, 18), (1500, 1, 1), (2000, 12, 6)] {
        for i in 0..depth {
            let start = pos - 75 + i;
            let mut read = reference[start..start + 150].to_owned();
            if i < alt {
                read[pos - start] = substitute(reference[pos]);
            }
            writeln!(
                fastq,
                "@{pos}_{i}\n{}\n+\n{}",
                std::str::from_utf8(&read).unwrap(),
                "I".repeat(150)
            )
            .unwrap();
        }
    }
}

fn mixed_calls(dir: &Path, extra: &[&str], dump: bool) -> String {
    let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_kira-bt"));
    command
        .current_dir(dir)
        .args([
            "solid",
            "--aligner-ref",
            "ref.fa",
            "--aligner-r1",
            "r1.fq",
            "--call",
            "-t",
            "2",
            "-o",
            "out.vcf",
        ])
        .args(extra);
    if dump {
        command.env("KIRA_SOLID_DUMP_BAM", "aligned.bam");
    }
    let result = command.output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    std::fs::read_to_string(dir.join("out.vcf")).unwrap()
}

#[test]
fn solid_calls_low_fraction_and_single_observations_without_diploid_preselection() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let positions = |vcf: &str| {
        data_lines(vcf)
            .iter()
            .map(|line| line.split('\t').nth(1).unwrap().parse::<usize>().unwrap())
            .collect::<Vec<_>>()
    };
    let direct = mixed_calls(path, &[], false);
    assert_eq!(positions(&direct), [501, 1001, 1501, 2001]);
    let calls = data_lines(&direct);
    assert_eq!(sample_field(calls[0], "AD"), "21,4");
    assert_eq!(sample_field(calls[0], "GT"), "0/1");
    assert_eq!(sample_field(calls[0], "PL"), "57,0,174");
    assert_eq!(sample_field(calls[2], "AD"), "0,1");
    assert_eq!(sample_field(calls[2], "GT"), "1/1");
    assert_eq!(
        positions(&mixed_calls(path, &["--legacy-call"], false)),
        [1001, 2001]
    );
    assert_eq!(
        positions(&mixed_calls(path, &["--call-consensus"], false)),
        positions(&direct)
    );
    let haploid = mixed_calls(path, &["--call-ploidy", "1"], false);
    assert_eq!(positions(&haploid), [1001, 1501]);
    assert_eq!(sample_field(data_lines(&haploid)[1], "GT"), "1");
    assert_eq!(sample_field(data_lines(&haploid)[1], "PL"), "40,0");
    let annotated = mixed_calls(path, &["--mpileup-annotate", "AD,DP,-PL,GQ"], false);
    assert_eq!(positions(&annotated), positions(&direct));
    assert_eq!(sample_field(data_lines(&annotated)[0], "GQ"), "52");
}

#[test]
fn solid_typed_calls_preserve_annotations_and_reference_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let annotations = concat!(
        "INFO/AD,INFO/ADF,INFO/ADR,INFO/DP4,INFO/SCR,FORMAT/DP,FORMAT/AD,FORMAT/ADF,",
        "FORMAT/ADR,FORMAT/DV,FORMAT/DP4,FORMAT/QS,FORMAT/SP,FORMAT/SCR,FORMAT/PL"
    );
    let args = [
        "--mpileup-annotate",
        annotations,
        "--call-annotate",
        "GP,GQ",
    ];
    let called = mixed_calls(path, &args, false);
    let expected = concat!(
        "chrT\t501\t.\tA\tG\t21.7377\t.\tDP=25;MQ=60;AD=21,4;ADF=21,4;",
        "ADR=0,0;DP4=21,0,4,0;SCR=0;AC=1;AN=2\tGT:DP:AD:ADF:ADR:DV:DP4:QS:SP:SCR:PL:GP:GQ\t",
        "0/1:25:21,4:21,4:0,0:4:21,0,4,0:840,160:0:0:57,0,174:5.23754e-06,0.999995,3.79148e-19:52"
    );
    assert_eq!(data_lines(&called)[0], expected);
    let mut args = args.to_vec();
    args.extend(["--gvcf", "2,10"]);
    let blocked = mixed_calls(path, &args, false);
    let rows = data_lines(&blocked);
    assert!(rows.contains(&expected));
    assert!(
        rows.iter()
            .any(|row| row.contains("<NON_REF>") && row.contains("END="))
    );
    assert!(
        rows.iter()
            .any(|row| row.contains("MIN_DP=1") && !row.contains("END="))
    );
    args.extend(["--window-mb", "1"]);
    let windows = mixed_calls(path, &args, false);
    assert_eq!(data_lines(&windows), rows);
}

#[test]
#[ignore = "requires bcftools"]
fn solid_likelihoods_match_bcftools_on_the_same_alignments() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let bcftools = |args: &[&str]| {
        let output = std::process::Command::new(
            std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into()),
        )
        .current_dir(path)
        .args(args)
        .output()
        .unwrap();
        assert!(
            output.status.success(),
            "{args:?} {}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let query = |file: &str| {
        bcftools(&[
            "query",
            "-f",
            "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AC\t%AN[\t%GT\t%DP\t%AD\t%PL]\n",
            file,
        ])
    };
    for prior in ["0", "0.0011"] {
        mixed_calls(path, &["--call-prior", prior], true);
        bcftools(&[
            "mpileup",
            "-B",
            "-Q",
            "13",
            "-a",
            "FORMAT/AD,FORMAT/DP",
            "-Ob",
            "-f",
            "ref.fa",
            "-o",
            "pileup.bcf",
            "aligned.bam",
        ]);
        bcftools(&[
            "call",
            "-mv",
            "-P",
            prior,
            "-Ov",
            "-o",
            "expected.vcf",
            "pileup.bcf",
        ]);
        let expected = query("expected.vcf");
        assert_eq!(expected.lines().count(), 4);
        assert_eq!(query("out.vcf"), expected);
    }
}

#[test]
fn solid_pipeline_reports_input_checksums_and_rejected_bases() {
    use sha2::{Digest, Sha256};
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let input = path.join("r1.fq");
    let reads = std::fs::read_to_string(&input)
        .unwrap()
        .replacen("IIIIIIII", "!!!!!!!!", 1);
    std::fs::write(input, &reads).unwrap();
    let expected = mixed_calls(path, &[], false);
    for (window, name) in [("0", "whole.json"), ("1", "windowed.json")] {
        let actual = mixed_calls(
            path,
            &["--aligner-report", name, "--window-mb", window],
            false,
        );
        assert_eq!(actual, expected);
        let report: serde_json::Value =
            serde_json::from_slice(&std::fs::read(path.join(name)).unwrap()).unwrap();
        let settings = &report["settings"];
        assert_eq!(
            settings["input_sha256"]["r1"],
            Sha256::digest(reads.as_bytes())
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect::<Vec<_>>()
                .join("")
        );
        assert_eq!(settings["pileup"]["min_bq"], 13);
        assert_eq!(settings["caller"]["enabled"], true);
        let counts = &report["observations"];
        let rejected = counts["discarded_low_quality_or_ambiguous"]
            .as_u64()
            .unwrap();
        assert!(rejected >= 8);
        assert_eq!(
            counts["after_read_filters"],
            counts["usable_bases"].as_u64().unwrap() + rejected
        );
    }
}

#[test]
#[ignore = "requires bcftools"]
fn solid_compressed_outputs_and_indexes_support_bcftools_region_queries() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let query = |file: &str| {
        let result = std::process::Command::new(
            std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into()),
        )
        .current_dir(path)
        .args([
            "query",
            "-r",
            "chrT:450-1050",
            "-f",
            "%POS\t%REF\t%ALT\t%END\t%MIN_DP[\t%GT\t%DP]\n",
            file,
        ])
        .output()
        .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        String::from_utf8(result.stdout).unwrap()
    };
    let mut baseline = None;
    for (kind, index, file) in [
        ("-Oz", "tbi", "out.vcf.gz"),
        ("-Ob", "csi", "out.bcf"),
        ("-Oz", "csi", "other.vcf.gz"),
    ] {
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .current_dir(path)
            .args([
                "solid",
                "--aligner-ref",
                "ref.fa",
                "--aligner-r1",
                "r1.fq",
                "--call",
                "-t",
                "2",
                "--call-ploidy",
                "1",
                "-g",
                "1,8",
                "-o",
                file,
                kind,
                "-W",
                index,
            ])
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        assert!(path.join(format!("{file}.{index}")).is_file());
        let records = query(file);
        assert!(
            records.contains("<NON_REF>") && records.contains("\n1001\t"),
            "{records}"
        );
        assert!(!records.contains("0/0"));
        assert_eq!(&records, baseline.get_or_insert_with(|| records.clone()));
    }
}

#[test]
fn solid_rejects_invalid_output_options_before_alignment() {
    for (opts, message) in [
        (&["-W", "csi", "-Oz"][..], "requires an output file"),
        (&["-o", "file.bcf", "-Ob", "-W", "tbi"], "TBI requires"),
        (&["-o", "file.bcf", "-Ou", "-W"], "requires -Oz"),
        (&["-o", "file.vcf", "-W"], "requires -Oz"),
        (&["-g", "3,3"], "strictly increasing"),
    ] {
        let result = std::process::Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .args(["solid", "--aligner-ref", "absent", "--aligner-r1", "absent"])
            .args(opts)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && stderr.contains(message),
            "{stderr}"
        );
    }
}

#[test]
fn solid_legacy_and_consensus_keep_their_distinct_candidate_sets() {
    let dir = tempfile::tempdir().unwrap();
    mixed_depth_fixture(dir.path());
    let consensus = "chrT\t501\t.\tA\tG\t27.0155\t.\tDP=25;MQ=60;AF1=0.499999;AC1=1;FQ=30.0194\tGT:DP:AD:SP:PL:GQ\t0/1:25:21,4:0:57,0,174:60";
    let legacy_consensus = "chrT\t1001\t.\tG\tA\t179.999\t.\tDP=18;MQ=60;AF1=1;AC1=2;FQ=-80.9864\tGT:DP:AD:SP:PL:GQ\t1/1:18:0,18:0:213,54,0:99";
    let legacy = "chrT\t1001\t.\tG\tA\t186.427\t.\tDP=18;MQ=60;AC=2;AN=2\tGT:DP:AD:SP:PL:GP:GQ\t1/1:18:0,18:0:213,54,0:0,0,1:127";
    for (mut args, first, count) in [
        (
            vec!["--call-consensus", "--call-annotate", "GQ"],
            consensus,
            4,
        ),
        (
            vec!["--legacy-call", "--call-consensus", "--call-annotate", "GQ"],
            legacy_consensus,
            2,
        ),
        (vec!["--legacy-call", "--call-annotate", "GP,GQ"], legacy, 2),
    ] {
        let vcf = mixed_calls(dir.path(), &args, false);
        let rows = data_lines(&vcf);
        assert_eq!(rows.len(), count);
        assert_eq!(rows[0], first);
        args.extend(["--window-mb", "1"]);
        assert_eq!(mixed_calls(dir.path(), &args, false), vcf);
    }
}

#[test]
#[ignore = "requires bcftools"]
fn solid_binary_records_match_vcf_for_both_callers_and_reference_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    mixed_depth_fixture(path);
    let tags = "INFO/AD,INFO/ADF,INFO/ADR,INFO/DP4,INFO/SCR,FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DV,FORMAT/DP4,FORMAT/QS,FORMAT/SP,FORMAT/SCR,FORMAT/PL";
    let records = |file: &str| {
        let result = std::process::Command::new(
            std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into()),
        )
        .current_dir(path)
        .args(["view", "-H", file])
        .output()
        .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        assert!(!result.stdout.is_empty());
        String::from_utf8(result.stdout).unwrap()
    };
    for (mode, kind) in [
        (vec![], "-Ou"),
        (
            vec!["--call", "--legacy-call", "--call-annotate", "GQ,GP"],
            "-Ob",
        ),
        (
            vec![
                "--call",
                "--call-consensus",
                "--call-annotate",
                "GQ",
                "--gvcf",
                "2,10",
            ],
            "-Ob",
        ),
        (
            vec![
                "--call",
                "--legacy-call",
                "--call-consensus",
                "--call-annotate",
                "GQ",
            ],
            "-Ou",
        ),
        (
            vec![
                "--call",
                "--legacy-call",
                "--gvcf",
                "2,10",
                "--call-ploidy",
                "1",
            ],
            "-Ob",
        ),
    ] {
        for (file, format, window) in [("expected.vcf", "-Ov", "0"), ("typed.bcf", kind, "1")] {
            let out = std::process::Command::new(env!("CARGO_BIN_EXE_kira-bt"))
                .current_dir(path)
                .args([
                    "solid",
                    "--aligner-ref",
                    "ref.fa",
                    "--aligner-r1",
                    "r1.fq",
                    "--threads",
                    "2",
                    "--mpileup-annotate",
                    tags,
                    "--window-mb",
                    window,
                    format,
                    "-o",
                    file,
                ])
                .args(&mode)
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{mode:?} {}",
                String::from_utf8_lossy(&out.stderr)
            );
        }
        let vcf = records("expected.vcf");
        let bcf = records("typed.bcf");
        assert_eq!(bcf, vcf, "{mode:?}");
        if mode.contains(&"--gvcf") {
            assert!(bcf.contains("<NON_REF>") && bcf.contains("MIN_DP=1"));
        }
    }
}
