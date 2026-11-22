#![cfg(feature = "cli")]

use std::io::Write;
use std::process::{Command, Output};

fn fixture() -> String {
    let mut text = String::from("##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n");
    for (id, number, ty) in [
        ("N", "1", "Integer"),
        ("AVG", "1", "Integer"),
        ("F", "1", "Float"),
        ("MIN", "1", "Integer"),
        ("MAX", "1", "Integer"),
        ("FIRST", "1", "String"),
        ("A", ".", "Integer"),
        ("U", ".", "String"),
        ("M", ".", "String"),
    ] {
        text.push_str(&format!(
            "##INFO=<ID={id},Number={number},Type={ty},Description=\"test\">\n"
        ));
    }
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    text.push_str("1\t15\t.\tA\tC\t.\tPASS\t.\n");
    text.push_str("1\t16\t.\tA\tC\t.\tPASS\t.\n");
    text.push_str("1\t30\t.\tA\tC\t.\tPASS\tN=11\n");
    text
}

fn data(output: Output) -> Vec<String> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

#[test]
#[ignore = "requires bcftools"]
fn annotates_overlapping_bed_and_tab_rows_with_bcftools_merge_logic() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.vcf");
    let reference = dir.path().join("input.vcf.gz");
    std::fs::write(&input, fixture()).unwrap();
    let mut gzip = noodles_bgzf::io::Writer::new(std::fs::File::create(&reference).unwrap());
    gzip.write_all(fixture().as_bytes()).unwrap();
    gzip.finish().unwrap();

    let expected_info = "FIRST=red;N=9;AVG=3;F=1.875;MIN=2;MAX=4;A=2,3,4;U=red,blue;M=.,red,blue";
    let positions = [
        format!("1\t15\t.\tA\tC\t.\tPASS\t{expected_info}"),
        format!("1\t16\t.\tA\tC\t.\tPASS\t{expected_info}"),
        "1\t30\t.\tA\tC\t.\tPASS\t.".to_string(),
    ];

    for (suffix, start) in [("bed", 9), ("tab.gz", 10)] {
        let source = dir.path().join(format!("source.{suffix}"));
        let rows = format!(
            "1\t{start}\t20\t2\t2\t1.25\t2\t2\t.\t2\tred\t.\n\
             1\t{start}\t20\t3\t3\t2.5\t3\t3\tred\t3,.\tred\tred\n\
             1\t{start}\t17\t4\t4\t.\t4\t4\tblue\t4\tblue\tblue\n"
        );
        if suffix.ends_with(".gz") {
            let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&source).unwrap());
            writer.write_all(rows.as_bytes()).unwrap();
            writer.finish().unwrap();
        } else {
            std::fs::write(&source, rows).unwrap();
        }
        let annotations = [
            "annotate",
            "-a",
            source.to_str().unwrap(),
            "-c",
            "CHROM,FROM,TO,N,AVG,F,MIN,MAX,FIRST,A,U,M",
            "-l",
            "N:sum,AVG:avg,F:avg,MIN:min,MAX:max",
            "-l",
            "FIRST:first,A:append,U:unique,M:append-missing",
        ];
        let actual = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .args(annotations)
            .arg(&input)
            .output()
            .unwrap();
        let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
        let expected = Command::new(bcftools)
            .args(annotations)
            .arg(&reference)
            .output()
            .unwrap();
        assert_eq!(data(expected), positions, "{suffix}");
        assert_eq!(data(actual), positions, "{suffix}");
    }
}

#[test]
fn rejects_invalid_merge_methods_and_cardinality() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.vcf");
    let source = dir.path().join("source.bed");
    std::fs::write(&input, fixture()).unwrap();
    std::fs::write(&source, "1\t9\t20\t2\n").unwrap();
    for (spec, message) in [
        ("N:bogus", "unknown --merge-logic method"),
        ("N:append", "requires Number=."),
        ("U:first", "is not an annotation column"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .args(["annotate", "-c", "CHROM,FROM,TO,N", "-l", spec, "-a"])
            .arg(&source)
            .arg(&input)
            .output()
            .unwrap();
        assert!(!output.status.success(), "{spec}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(message),
            "{spec}"
        );
    }
}

#[test]
#[ignore = "requires bcftools"]
fn tab_merge_logic_matches_ref_alt_and_places_missing_values_by_target_alt_order() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.vcf");
    let header = fixture();
    let header_end = header.find("\n1\t15").unwrap();
    std::fs::write(
        &input,
        format!(
            "{}\n1\t15\t.\tA\tC,G,*\t.\tPASS\t.\n1\t16\t.\tA\tC\t.\tPASS\tN=19\n",
            &header[..header_end]
        ),
    )
    .unwrap();
    let source = dir.path().join("alleles.tab.gz");
    let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&source).unwrap());
    writer.write_all(b"1\t15\tA\tG\t7\tgray\n1\t15\tA\tT\t90\tblack\n1\t15\tA\tC\t2\tred\n1\t15\tA\tC\t3\tblue\n").unwrap();
    writer.finish().unwrap();
    let index = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .args(["tabix", "-s", "1", "-b", "2", "-e", "2"])
        .arg(&source)
        .output()
        .unwrap();
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );

    for (method, result) in [
        ("append", "N=12;M=gray,red,blue"),
        ("append-missing", "N=9;M=red,gray,."),
    ] {
        let methods = format!("N:sum,M:{method}");
        let args = [
            "annotate",
            "-a",
            source.to_str().unwrap(),
            "-c",
            "CHROM,POS,REF,ALT,N,M",
            "-l",
            &methods,
        ];
        let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
        let expected = Command::new(bcftools)
            .args(args)
            .arg(&input)
            .output()
            .unwrap();
        let actual = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .args(args)
            .arg(&input)
            .output()
            .unwrap();
        let rows = [
            format!("1\t15\t.\tA\tC,G,*\t.\tPASS\t{result}"),
            "1\t16\t.\tA\tC\t.\tPASS\tN=19".to_string(),
        ];
        assert_eq!(data(expected), rows);
        assert_eq!(data(actual), rows);
    }
}

#[test]
#[ignore = "requires bcftools"]
fn columns_file_can_supply_merge_methods_without_a_separate_switch() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("input.vcf");
    let source = dir.path().join("input.bed");
    let columns = dir.path().join("columns.txt");
    std::fs::write(&input, fixture()).unwrap();
    std::fs::write(&source, "1\t9\t20\t2\n1\t10\t20\t3\n").unwrap();
    std::fs::write(&columns, "CHROM\nFROM\nTO\nN sum\n").unwrap();
    let args = [
        "annotate",
        "-a",
        source.to_str().unwrap(),
        "-C",
        columns.to_str().unwrap(),
    ];
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let expected = Command::new(bcftools)
        .args(args)
        .arg(&input)
        .output()
        .unwrap();
    let actual = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .args(args)
        .arg(&input)
        .output()
        .unwrap();
    let rows = [
        "1\t15\t.\tA\tC\t.\tPASS\tN=5",
        "1\t16\t.\tA\tC\t.\tPASS\tN=5",
        "1\t30\t.\tA\tC\t.\tPASS\t.",
    ];
    assert_eq!(data(expected), rows);
    assert_eq!(data(actual), rows);
}
