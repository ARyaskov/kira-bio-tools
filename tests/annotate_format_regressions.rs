#![cfg(feature = "cli")]

use std::path::Path;
use std::process::Command;

#[test]
fn annotate_format_retains_cardinality_ploidy_and_implicit_contigs() {
    let dir = tempfile::tempdir().unwrap();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/annotate/test18");
    for name in ["in.vcf.gz", "in.vcf.gz.tbi", "db.vcf.gz", "db.vcf.gz.tbi"] {
        std::fs::copy(fixture.join(name), dir.path().join(name)).unwrap();
    }
    let output = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .current_dir(dir.path())
        .args([
            "annotate",
            "-a",
            "db.vcf.gz",
            "-c",
            "FMT",
            "in.vcf.gz",
            "-o",
            "out.vcf",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = std::fs::read_to_string(dir.path().join("out.vcf")).unwrap();
    assert!(text.lines().any(|line| line == "##contig=<ID=X>"));
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 6);
    assert_eq!(rows[2][9], "0/1:4,.,5:4,.,5:4,.,.,5,.,6:4,.,.,5,.,6");
    assert_eq!(rows[4][10], "0:1,3:1,3:1,3:1,3");
    assert_eq!(rows[5][10], "0:1,.,2:1,.,2:1,.,2:1,.,2");
}

#[test]
fn annotate_opens_fresh_ktile_once_and_falls_back_on_invalid_offsets() {
    use kira_bio_tools::annotate::ktile::{KtileHeader, write_ktile_from_vcf};

    let dir = tempfile::tempdir().unwrap();
    let source = dir.path().join("input.vcf");
    let annotations = dir.path().join("db.vcf");
    let tile = dir.path().join("input.vcf.ktile");
    let header = "##fileformat=VCFv4.2\n##contig=<ID=1,length=20>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    std::fs::write(&source, format!("{header}1\t5\t.\tA\tC\t.\tPASS\t.\n")).unwrap();
    std::fs::write(
        &annotations,
        format!("{header}1\t5\trs123\tA\tC\t.\tPASS\t.\n"),
    )
    .unwrap();

    let run = |options: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .current_dir(dir.path())
            .args(["annotate", "--no-version", "-a", "db.vcf", "-c", "ID"])
            .args(options)
            .arg("input.vcf")
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stdout = String::from_utf8(output.stdout).unwrap();
        let row = stdout.lines().find(|line| !line.starts_with('#')).unwrap();
        assert_eq!(row.split('\t').nth(2), Some("rs123"));
        (stdout, String::from_utf8_lossy(&output.stderr).into_owned())
    };

    let baseline = run(&["--no-ktile"]).0;
    write_ktile_from_vcf(&source, &tile).unwrap();
    for options in [
        &["--no-build-ktile"][..],
        &["--no-build-ktile", "--mmap-output"],
    ] {
        let (output, stderr) = run(options);
        assert_eq!(output, baseline);
        assert!(stderr.contains("Using .ktile sidecar (fresh)"));
        assert_eq!(stderr.matches("[ktile] compressed pool:").count(), 1);
    }

    let mut bytes = std::fs::read(&tile).unwrap();
    let header: KtileHeader = bytemuck::pod_read_unaligned(&bytes[..KtileHeader::SIZE]);
    let offsets = header.line_offsets_off as usize;
    bytes[offsets..offsets + 8].copy_from_slice(&1u64.to_le_bytes());
    std::fs::write(&tile, bytes).unwrap();
    let (output, stderr) = run(&["--no-build-ktile"]);
    assert_eq!(output, baseline);
    assert!(stderr.contains(".ktile freshness check failed"));
    assert_eq!(stderr.matches("[ktile] compressed pool:").count(), 0);
}

#[test]
fn annotate_fills_only_missing_integer_slots_in_allele_arrays() {
    for (case, args, files) in [
        (
            "test4",
            &[
                "-a",
                "annots4.tab",
                "-c",
                "CHROM,POS,REF,ALT,+FA,+FR,+IA,+IR,+SA,+SR",
                "annotate4.vcf",
            ],
            &["annots4.tab", "annotate4.vcf"][..],
        ),
        (
            "test5",
            &["-a", "db.vcf.gz", "-c", "+INFO", "in.vcf.gz"],
            &["db.vcf.gz", "db.vcf.gz.tbi", "in.vcf.gz", "in.vcf.gz.tbi"][..],
        ),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/annotate")
            .join(case);
        for name in files {
            std::fs::copy(fixture.join(name), dir.path().join(name)).unwrap();
        }
        let output = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .current_dir(dir.path())
            .arg("annotate")
            .args(args)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let text = String::from_utf8(output.stdout).unwrap();
        let site = text.lines().find(|l| l.starts_with("1\t2\t")).unwrap();
        assert!(site.contains("IA=1,99;IR=1,99,3;"), "{case}: {site}");
    }
}
