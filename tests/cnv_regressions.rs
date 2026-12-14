#![cfg(feature = "cli")]

use std::path::Path;
use std::process::Command;

fn run(input: &Path, output: &Path, extra: &[&str]) {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .args(["cnv", "--", "-s", "Q", "-c", "C", "-o"])
        .arg(output)
        .args(extra)
        .arg(input)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

fn records(directory: &Path, chromosome: Option<&str>) -> Vec<String> {
    let mut result = Vec::new();
    for name in [
        "summary.tab",
        "summary.Q.tab",
        "summary.C.tab",
        "cn.Q.tab",
        "cn.C.tab",
        "dat.Q.tab",
        "dat.C.tab",
    ] {
        result.push(format!("###{name}"));
        let text = std::fs::read_to_string(directory.join(name)).unwrap();
        result.extend(
            text.lines()
                .filter(|line| {
                    !line.starts_with('#')
                        && chromosome.is_none_or(|chr| line.split('\t').next() == Some(chr))
                })
                .map(str::to_string),
        );
    }
    result
}

#[test]
fn short_default_window_matches_the_bounded_bcftools_reference() {
    let work = tempfile::tempdir().unwrap();
    let input = work.path().join("input.vcf");
    std::fs::write(&input, include_str!("cnv/test6/in.vcf")).unwrap();
    let output = work.path().join("out");
    run(&input, &output, &["-t", "2:100-400"]);
    assert_eq!(
        records(&output, None),
        include_str!("fixtures/cnv/short-default.records.tsv")
            .lines()
            .map(str::to_string)
            .collect::<Vec<_>>()
    );
}

#[test]
fn short_chromosomes_are_independent_of_previous_buffers() {
    let work = tempfile::tempdir().unwrap();
    let source = include_str!("cnv/test6/in.vcf");
    let single = work.path().join("single.vcf");
    std::fs::write(
        &single,
        source
            .lines()
            .filter(|line| line.starts_with('#') || line.starts_with("2\t"))
            .collect::<Vec<_>>()
            .join("\n")
            + "\n",
    )
    .unwrap();
    let prefixed = work.path().join("prefixed.vcf");
    let rows: Vec<_> = source
        .lines()
        .map(|line| {
            if !line.starts_with("1\t") {
                return line.to_string();
            }
            let mut fields: Vec<_> = line.split('\t').map(str::to_string).collect();
            fields[9] = "0/1:0.50:1000".to_string();
            fields.join("\t")
        })
        .collect();
    std::fs::write(&prefixed, rows.join("\n") + "\n").unwrap();
    for (index, extra) in [vec![], vec!["-O", "0.8"]].iter().enumerate() {
        let alone = work.path().join(format!("alone-{index}"));
        let after_prefix = work.path().join(format!("prefix-{index}"));
        run(&single, &alone, extra);
        run(&prefixed, &after_prefix, extra);
        assert_eq!(
            records(&alone, Some("2")),
            records(&after_prefix, Some("2"))
        );
    }
}

#[test]
fn a_single_site_accepts_an_oversized_window() {
    let work = tempfile::tempdir().unwrap();
    let source = include_str!("cnv/test6/in.vcf");
    let input = work.path().join("single.vcf");
    std::fs::write(
        &input,
        source
            .lines()
            .filter(|line| line.starts_with('#') || line.starts_with("2\t100\t"))
            .collect::<Vec<_>>()
            .join("\n")
            + "\n",
    )
    .unwrap();
    let output = work.path().join("out");
    run(&input, &output, &["-L", "9223372036854775807"]);
    let data = std::fs::read_to_string(output.join("cn.Q.tab")).unwrap();
    let rows: Vec<_> = data.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0], "2\t100\t2\t0.000000\t0.000048\t0.715451\t0.284501");
}

fn write_paired_observations(input: &Path, query: &[&str]) {
    let mut text = include_str!("cnv/test6/in.vcf")
        .lines()
        .take_while(|line| line.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    for (i, obs) in query.iter().enumerate() {
        text.push_str(&format!(
            "\n1\t{}\t.\tA\tG\t.\tPASS\t.\tGT:BAF:LRR\t0/1:{obs}\t0/1:0.5:0",
            100 + 10 * i
        ));
    }
    std::fs::write(input, text + "\n").unwrap();
}

#[test]
fn single_site_quality_and_posteriors_include_the_observation() {
    let work = tempfile::tempdir().unwrap();
    let input = work.path().join("one.vcf");
    write_paired_observations(&input, &["0.4:-0.1"]);
    let output = work.path().join("out");
    run(&input, &output, &["-L", "3", "-l", "0.8"]);
    assert_eq!(
        records(&output, None),
        [
            "###summary.tab",
            "RG\t1\t100\t100\t2\t2\t9.6\t1\t1\t1\t1",
            "###summary.Q.tab",
            "RG\t1\t100\t100\t2\t9.6\t1\t1",
            "###summary.C.tab",
            "RG\t1\t100\t100\t2\t9.6\t1\t1",
            "###cn.Q.tab",
            "1\t100\t2\t0.000000\t0.000069\t0.890113\t0.109818",
            "###cn.C.tab",
            "1\t100\t2\t0.000000\t0.000019\t0.999949\t0.000033",
            "###dat.Q.tab",
            "1\t100\t0.400\t-0.100",
            "###dat.C.tab",
            "1\t100\t0.500\t0.000"
        ]
    );
}

#[test]
fn posteriors_stay_aligned_across_a_copy_number_change() {
    let work = tempfile::tempdir().unwrap();
    let input = work.path().join("transition.vcf");
    write_paired_observations(&input, &["0.5:0", "0.3:0.4", "0.4:0", "0.33:0.4"]);
    let output = work.path().join("out");
    run(&input, &output, &["-x", "0.05", "-l", "0.8", "-L", "3"]);
    let cn = std::fs::read_to_string(output.join("cn.Q.tab")).unwrap();
    assert_eq!(
        cn.lines()
            .filter(|line| !line.starts_with('#'))
            .collect::<Vec<_>>(),
        [
            "1\t100\t2\t0.000000\t0.000057\t0.998884\t0.001059",
            "1\t110\t3\t0.000000\t0.000022\t0.000272\t0.999707",
            "1\t120\t3\t0.000000\t0.000000\t0.000232\t0.999768",
            "1\t130\t3\t0.000000\t0.000016\t0.000100\t0.999884",
        ]
    );
}
