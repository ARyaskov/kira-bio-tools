#![cfg(feature = "cli")]

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

const HEADER: &str = concat!(
    "##fileformat=VCFv4.3\n",
    "##contig=<ID=chr2,length=60000>\n",
    "##contig=<ID=chr1,length=60000>\n",
    "##contig=<ID=absent,length=10>\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n",
    "##INFO=<ID=V,Number=.,Type=Integer,Description=\"Values\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
);

fn run(command: &mut Command) -> Vec<String> {
    let Output {
        status,
        stdout,
        stderr,
    } = command.output().unwrap();
    assert!(
        status.success(),
        "{command:?}: {}",
        String::from_utf8_lossy(&stderr)
    );
    String::from_utf8(stdout)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

fn annotate(command: &mut Command, annotation: &Path, input: &Path) -> Vec<String> {
    run(command
        .args(["annotate", "-a"])
        .arg(annotation)
        .args(["-c", "CHROM,FROM,TO,V", "-l", "V:append"])
        .arg(input))
}

fn bgzf(path: &Path, text: &str) {
    let mut output = noodles_bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
    output.write_all(text.as_bytes()).unwrap();
    output.finish().unwrap();
}

#[test]
fn preserves_interval_order_after_unsorted_annotation_or_vcf_fallback() {
    let dir = tempfile::tempdir().unwrap();
    let annotations = dir.path().join("data.bed");
    let input = dir.path().join("query.vcf");
    let sorted = "chr2\t0\t50000\t1\nchr2\t10\t20\t2\nchr2\t10\t30\t3\nchr2\t10\t30\t4\nchr2\t40000\t50000\t6\nchr1\t0\t50\t7\n";
    let unsorted = "chr2\t10\t20\t2\nchr2\t10\t30\t3\nchr1\t0\t50\t7\nchr2\t40000\t50000\t6\nchr2\t0\t50000\t1\nchr2\t10\t30\t4\n";
    let records = [
        (
            "chr2\t15\t.\tA\t<DEL>\t.\tPASS\tEND=40001",
            "END=40001;V=1,3,4,2,6",
        ),
        ("absent\t1\t.\tA\tC\t.\tPASS\t.", "."),
        ("chr2\t16\t.\tA\tC\t.\tPASS\t.", "V=1,3,4,2"),
        ("chr2\t20\t.\tA\tC\t.\tPASS\t.", "V=1,3,4,2"),
        ("chr2\t21\t.\tA\tC\t.\tPASS\t.", "V=1,3,4"),
        ("chr2\t40001\t.\tA\tC\t.\tPASS\t.", "V=1,6"),
        ("chr1\t15\t.\tA\tC\t.\tPASS\t.", "V=7"),
        ("chr2\t15\t.\tA\tC\t.\tPASS\t.", "V=1,3,4,2"),
        ("chr2\t12\t.\tA\tC\t.\tPASS\t.", "V=1,3,4,2"),
    ];
    let mut vcf = HEADER.to_owned();
    let expected = records
        .iter()
        .map(|(record, info)| {
            vcf.push_str(record);
            vcf.push('\n');
            format!("{}\t{info}", record.rsplit_once('\t').unwrap().0)
        })
        .collect::<Vec<_>>();
    std::fs::write(&input, vcf).unwrap();
    for source in [sorted, unsorted] {
        std::fs::write(&annotations, source).unwrap();
        assert_eq!(
            annotate(
                &mut Command::new(env!("CARGO_BIN_EXE_kira-bt")),
                &annotations,
                &input
            ),
            expected
        );
    }
}

#[test]
#[ignore = "requires bcftools and tabix"]
fn sorted_sweep_and_regional_tabix_match_bcftools() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("query.vcf");
    std::fs::write(&input, format!(
        "{HEADER}chr2\t15\t.\tA\tC\t.\tPASS\t.\nchr2\t40001\t.\tA\tC\t.\tPASS\t.\nchr1\t15\t.\tA\tC\t.\tPASS\t.\n"
    )).unwrap();
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let tabix = std::env::var_os("TABIX").unwrap_or_else(|| "tabix".into());
    for (extension, first, tied, distant) in [("bed", 0, 10, 40000), ("tab", 1, 11, 40001)] {
        let sorted = format!(
            "chr2\t{first}\t50000\t1\nchr2\t{tied}\t20\t2\nchr2\t{tied}\t30\t3\nchr2\t{tied}\t30\t4\nchr2\t{distant}\t50000\t6\nchr1\t{first}\t50\t7\n"
        );
        let source = dir.path().join(format!("data.{extension}"));
        let indexed = dir.path().join(format!("data.{extension}.gz"));
        std::fs::write(&source, &sorted).unwrap();
        bgzf(&indexed, &sorted);
        let expected = [
            "chr2\t15\t.\tA\tC\t.\tPASS\tV=1,3,4,2",
            "chr2\t40001\t.\tA\tC\t.\tPASS\tV=1,6",
            "chr1\t15\t.\tA\tC\t.\tPASS\tV=7",
        ];
        assert_eq!(
            annotate(&mut Command::new(&bcftools), &source, &input),
            expected
        );
        assert_eq!(
            annotate(
                &mut Command::new(env!("CARGO_BIN_EXE_kira-bt")),
                &source,
                &input
            ),
            expected
        );
        let mut index = Command::new(&tabix);
        if extension == "bed" {
            index.args(["-p", "bed"]);
        } else {
            index.args(["-C", "-s", "1", "-b", "2", "-e", "3"]);
        }
        run(index.arg(&indexed));
        assert_eq!(
            annotate(&mut Command::new(&bcftools), &indexed, &input),
            expected
        );
        assert_eq!(
            annotate(
                &mut Command::new(env!("CARGO_BIN_EXE_kira-bt")),
                &indexed,
                &input
            ),
            expected
        );
    }
}

#[test]
#[ignore = "requires tabix"]
fn indexed_annotations_skip_unqueried_records() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("query.vcf");
    let source = dir.path().join("data.bed.gz");
    std::fs::write(&input, format!("{HEADER}chr2\t15\t.\tA\tC\t.\tPASS\t.\n")).unwrap();
    bgzf(&source, "chr2\t0\t20\t8\nchr1\t0\t5\n");
    let tabix = std::env::var_os("TABIX").unwrap_or_else(|| "tabix".into());
    run(Command::new(tabix).args(["-p", "bed"]).arg(&source));
    assert_eq!(
        annotate(
            &mut Command::new(env!("CARGO_BIN_EXE_kira-bt")),
            &source,
            &input
        ),
        ["chr2\t15\t.\tA\tC\t.\tPASS\tV=8"]
    );
    std::fs::write(&input, format!("{HEADER}chr1\t1\t.\tA\tC\t.\tPASS\t.\n")).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-bt"))
        .args(["annotate", "-a"])
        .arg(&source)
        .args(["-c", "CHROM,FROM,TO,V", "-l", "V:append"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing column 4"));
}
