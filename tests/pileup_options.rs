#![cfg(feature = "cli")]

use std::process::Command;

const MP_ARGS: &[&str] = &["mpileup", "missing.bam"];
const SOLID_ARGS: &[&str] = &[
    "solid",
    "--aligner-ref",
    "missing.fa",
    "--aligner-r1",
    "missing.fq",
    "-o",
    "-",
];
const PREPARE_ARGS: &[&str] = &[
    "solid-jobs",
    "prepare",
    "--jobs",
    "missing-jobs-dir",
    "--aligner-ref",
    "missing.fa",
    "--aligner-r1",
    "missing-r1.fq",
    "--aligner-r2",
    "missing-r2.fq",
    "-o",
    "-",
];

fn command(dir: &std::path::Path, args: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
    command
        .current_dir(dir)
        .env_remove("KIRA_NM_WEIGHT")
        .env_remove("KIRA_INDEL_REALIGN")
        .args(args);
    command
}

#[test]
fn pileup_entrypoints_reject_invalid_options_before_opening_reads() {
    let work = tempfile::tempdir().unwrap();
    for (args, prefix) in [
        (MP_ARGS, "--"),
        (SOLID_ARGS, "--mpileup-"),
        (PREPARE_ARGS, "--mpileup-"),
    ] {
        for (option, values, diagnostic) in [
            (
                "nm-weight",
                &["typo", "1,bad", "1,0.1,2", "-1,1", "1,-1", "1,Inf", "NaN,1"][..],
                "finite nonnegative numbers",
            ),
            ("indel-realign", &["typo", "1"][..], "possible values"),
        ] {
            let flag = format!("{prefix}{option}");
            for value in values {
                let result = command(work.path(), args)
                    .arg(format!("{flag}={value}"))
                    .output()
                    .unwrap();
                let err = String::from_utf8_lossy(&result.stderr);
                assert!(!result.status.success());
                assert!(err.contains(&flag) && err.contains(diagnostic), "{err}");
            }
        }
    }
}

#[test]
fn pileup_environment_uses_the_same_validator_and_flags_take_precedence() {
    let work = tempfile::tempdir().unwrap();
    let mut state = 123_u32;
    let reference: String = (0..5000)
        .map(|_| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            char::from(b"ACGT"[(state >> 30) as usize])
        })
        .collect();
    std::fs::write(work.path().join("ref.fa"), format!(">chr1\n{reference}\n")).unwrap();
    let reads = format!("@r\n{}\n+\n{}\n", &reference[100..250], "I".repeat(150));
    std::fs::write(work.path().join("reads.fq"), reads).unwrap();

    for (env, flag, diagnostic) in [
        ("KIRA_NM_WEIGHT", "nm-weight", "finite nonnegative numbers"),
        ("KIRA_INDEL_REALIGN", "indel-realign", "possible values"),
    ] {
        let invalid = command(work.path(), MP_ARGS)
            .env(env, "typo")
            .output()
            .unwrap();
        assert!(!invalid.status.success());
        assert!(String::from_utf8_lossy(&invalid.stderr).contains(diagnostic));

        let mut solid = command(
            work.path(),
            &[
                "solid",
                "--aligner-ref",
                "ref.fa",
                "--aligner-r1",
                "reads.fq",
                "--threads",
                "1",
                "--output",
                "out.vcf",
            ],
        );
        let invalid = solid.env(env, "typo").output().unwrap();
        assert!(!invalid.status.success());
        assert!(String::from_utf8_lossy(&invalid.stderr).contains(diagnostic));

        let explicit = solid.arg(format!("--mpileup-{flag}=off")).output().unwrap();
        assert!(
            explicit.status.success(),
            "{}",
            String::from_utf8_lossy(&explicit.stderr)
        );
        assert!(
            std::fs::read_to_string(work.path().join("out.vcf"))
                .unwrap()
                .contains("#CHROM")
        );
    }
}
