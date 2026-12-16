#![cfg(feature = "cli")]

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn solid(dir: &Path, extra: &[&str]) -> Output {
    let mut args = vec![
        "solid",
        "--aligner-ref",
        "ref.fa",
        "--aligner-r1",
        "r1.fq",
        "-t",
        "2",
    ];
    args.extend_from_slice(extra);
    run(dir, &args)
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn invalid_solid_options_fail_before_opening_inputs() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("ploidy.txt"), "chrX 1 10 M 1\n").unwrap();
    std::fs::write(dir.path().join("invalid.txt"), "chrX 10 1 M 1\n").unwrap();
    for (extra, reason) in [
        (&["--call-annotate", "GQ"][..], "--call"),
        (&["--call-prior", "0"], "--call"),
        (&["--call-ploidy", "2"], "--call"),
        (&["--call-consensus"], "--call"),
        (&["--call-ploidy-file", "ploidy.txt"], "--call"),
        (&["--call", "--call-sex", "M"], "--call-ploidy-file"),
        (
            &[
                "--call",
                "--call-sex",
                "unknown",
                "--call-ploidy-file",
                "ploidy.txt",
            ],
            "has no matching rows",
        ),
        (
            &[
                "--call",
                "--call-sex",
                "M",
                "--call-ploidy-file",
                "invalid.txt",
            ],
            "invalid --call-ploidy-file interval",
        ),
        (
            &["--call", "--call-annotate", "GP,GG"],
            "unsupported --call-annotate tag",
        ),
        (
            &["--call", "--call-consensus", "--call-annotate", "GP"],
            "GP is not supported",
        ),
        (&["--call", "--call-prior", "NaN"], "prior must be finite"),
        (&["--call", "--call-ploidy", "3"], "0..=2"),
        (&["--mpileup-min-bq", "256"], "--mpileup-min-bq"),
        (&["--mpileup-annotate", "AD,INFO/Typo"], "unknown tag"),
    ] {
        let mut args = vec!["-o", "out.vcf"];
        args.extend_from_slice(extra);
        let output = solid(dir.path(), &args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(reason),
            "{extra:?}: {stderr}"
        );
        assert!(!dir.path().join("out.vcf").exists(), "{extra:?}");
    }
}

fn fixture(dir: &Path) {
    let mut state = 0x77ef7c_u64;
    let reference: Vec<_> = (0..1600)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 60) as usize & 3]
        })
        .collect();
    std::fs::write(
        dir.join("ref.fa"),
        format!(">chrX\n{}\n", std::str::from_utf8(&reference).unwrap()),
    )
    .unwrap();
    let mut reads = std::fs::File::create(dir.join("r1.fq")).unwrap();
    for pos in [400, 800, 1200] {
        for i in 0..16 {
            let offset = 60 + i;
            let start = pos - offset;
            let mut read = reference[start..start + 150].to_vec();
            read[offset] = if reference[pos] == b'A' { b'C' } else { b'A' };
            writeln!(
                reads,
                "@{pos}_{i}\n{}\n+\n{}",
                std::str::from_utf8(&read).unwrap(),
                "I".repeat(150)
            )
            .unwrap();
        }
    }
    std::fs::write(
        dir.join("ploidy.txt"),
        "* * * * 2\nchrX 401 401 M 1\nchrX 401 450 M 0\nchrX 1201 1201 M 0\nchrX 801 801 F 1\n",
    )
    .unwrap();
}

#[test]
#[ignore = "requires bcftools"]
fn solid_sex_specific_genotypes_match_bcftools() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(path);
    let actual = success(solid(
        path,
        &[
            "--call",
            "--call-ploidy-file",
            "ploidy.txt",
            "--call-sex",
            "M",
            "--call-annotate",
            "GP",
        ],
    ));
    let reference = std::fs::read_to_string(path.join("ref.fa")).unwrap();
    let bases = reference.lines().nth(1).unwrap().as_bytes();
    let mut input = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chrX,length=1600>\n\
##INFO=<ID=QS,Number=R,Type=Float,Description=\"Allele support\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
    );
    use std::fmt::Write as _;
    for pos in [401, 801, 1201] {
        let reference = char::from(bases[pos - 1]);
        let alt = if reference == 'A' { 'C' } else { 'A' };
        writeln!(
            input,
            "chrX\t{pos}\t.\t{reference}\t{alt}\t.\t.\tQS=0,1\tPL\t100,100,0"
        )
        .unwrap();
    }
    std::fs::write(path.join("evidence.vcf"), input).unwrap();
    std::fs::write(path.join("samples.txt"), "sample M\n").unwrap();
    let expected = success(
        Command::new(std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into()))
            .current_dir(path)
            .args([
                "call",
                "-mv",
                "-a",
                "GP",
                "-S",
                "samples.txt",
                "--ploidy-file",
                "ploidy.txt",
                "evidence.vcf",
            ])
            .output()
            .unwrap(),
    );
    let genotype_and_pl = |vcf: &str| {
        genotypes(vcf)
            .into_iter()
            .map(|(pos, gt, _, pl)| (pos.to_owned(), gt.to_owned(), pl))
            .collect::<Vec<_>>()
    };
    assert_eq!(genotype_and_pl(&actual), genotype_and_pl(&expected));
}

fn genotypes(vcf: &str) -> Vec<(&str, &str, usize, usize)> {
    vcf.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            let value = |tag| {
                fields[8]
                    .split(':')
                    .zip(fields[9].split(':'))
                    .find(|(name, _)| *name == tag)
                    .unwrap()
                    .1
            };
            (
                fields[1],
                value("GT"),
                value("GP").split(',').count(),
                value("PL").split(',').count(),
            )
        })
        .collect()
}

#[test]
fn sex_specific_ploidy_applies_in_whole_windowed_and_exported_solid() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fixture(path);
    let settings = [
        "--call",
        "--call-ploidy-file",
        "ploidy.txt",
        "--call-annotate",
        "GP",
    ];
    let default_vcf = success(solid(path, &settings));
    assert_eq!(
        genotypes(&default_vcf),
        [
            ("401", "1/1", 3, 3),
            ("801", "1/1", 3, 3),
            ("1201", "1/1", 3, 3)
        ]
    );
    let mut args = settings.to_vec();
    args.extend(["--call-sex", "M", "--mpileup-max-depth", "100"]);
    let whole = success(solid(path, &args));
    assert_eq!(
        genotypes(&whole),
        [("401", "1", 2, 2), ("801", "1/1", 3, 3)]
    );
    args.extend(["--window-mb", "1"]);
    assert_eq!(success(solid(path, &args)), whole);
    args.extend(["--export-jobs", "jobs"]);
    success(solid(path, &args));
    success(run(
        path,
        &[
            "solid-jobs",
            "run",
            "--jobs",
            "jobs",
            "--reference",
            "ref.fa",
        ],
    ));
    let collected = success(run(
        path,
        &["solid-jobs", "collect", "--jobs", "jobs", "-o", "-"],
    ));
    assert_eq!(collected, whole);
    let mut female = settings.to_vec();
    female.extend(["--call-sex", "F"]);
    let female = success(solid(path, &female));
    assert_eq!(
        genotypes(&female),
        [
            ("401", "1/1", 3, 3),
            ("801", "1", 2, 2),
            ("1201", "1/1", 3, 3)
        ]
    );
}
