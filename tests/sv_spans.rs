#![cfg(feature = "cli")]

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

const FIXTURE: &str = "##fileformat=VCFv4.5
##contig=<ID=chr1,length=300000>
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Structural variant length\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Reference block length\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t10000\tdel\tA\t<DEL:ME>\t.\tPASS\tSVLEN=-50000;END=18000\tGT\t0/1\t0/0
chr1\t40000\tsnp\tC\tA\t.\tPASS\tSVLEN=-20000\tGT\t0/1\t0/0
chr1\t70000\tblock\tA\t<*>\t.\tPASS\t.\tGT:LEN\t0/0:12000\t0/0:20000
chr1\t100000\tmixed\tA\t<INS>,G,<DUP>,<DEL>\t.\tPASS\tSVLEN=60000,50000,25000,.\tGT\t1/2\t1/3
chr1\t150000\tref\tAAAA\tA\t.\tPASS\t.\tGT:LEN\t0/1:20000\t0/0:25000
chr1\t170000\tend\tA\t<NON_REF>\t.\tPASS\tEND=195000\tGT\t0/0\t0/0
chr1\t205000\tins\tG\t<INS>\t.\tPASS\tSVLEN=40000\tGT\t0/1\t0/0
chr1\t255000\tbnd\tG\tG]chr1:285000]\t.\tPASS\tSVLEN=30000\tGT\t0/1\t0/0
";

const INTERNAL_REGIONS: &[(&str, Option<&str>)] = &[
    ("chr1:32768", Some("del")),
    ("chr1:59999", Some("del")),
    ("chr1:65536", None),
    ("chr1:81920", Some("block")),
    ("chr1:89999", Some("block")),
    ("chr1:90000", None),
    ("chr1:114688", Some("mixed")),
    ("chr1:124999", Some("mixed")),
    ("chr1:131072", None),
    ("chr1:150003", Some("ref")),
    ("chr1:150004", None),
    ("chr1:180224", Some("end")),
    ("chr1:195000", Some("end")),
    ("chr1:195001", None),
    ("chr1:212992", None),
    ("chr1:262144", None),
];

fn kira() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_kira-bt"))
}

fn tool(name: &str) -> PathBuf {
    std::env::var_os(name.to_ascii_uppercase())
        .map(PathBuf::from)
        .unwrap_or_else(|| name.into())
}

fn run(executable: &Path, args: &[&str]) -> String {
    let output = Command::new(executable).args(args).output().unwrap();
    assert!(
        output.status.success(),
        "{} {args:?}\n{}",
        executable.display(),
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn ids(output: &str) -> Vec<&str> {
    output
        .lines()
        .filter_map(|line| line.split('\t').nth(2))
        .collect()
}

fn write_vcf(directory: &Path) -> (PathBuf, PathBuf) {
    let input = directory.join("source.vcf");
    let compressed = directory.join("input.vcf.gz");
    std::fs::write(&input, FIXTURE).unwrap();
    let mut writer = noodles_bgzf::io::Writer::new(std::fs::File::create(&compressed).unwrap());
    for line in FIXTURE.lines() {
        writeln!(writer, "{line}").unwrap();
        if !line.starts_with('#') {
            writer.flush().unwrap();
        }
    }
    writer.finish().unwrap();
    (input, compressed)
}

#[test]
fn symbolic_spans_are_available_to_streaming_and_indexed_queries() {
    let dir = tempfile::tempdir().unwrap();
    let (plain, compressed) = write_vcf(dir.path());
    let plain = plain.to_str().unwrap();
    let compressed = compressed.to_str().unwrap();
    run(&kira(), &["region-index", plain]);
    let indexed = run(&kira(), &["region-query", plain, "chr1:32768"]);
    assert_eq!(ids(&indexed), ["del"]);

    let region = "chr1:32768,chr1:81920,chr1:114688,chr1:180224";
    let expected = ["del", "block", "mixed", "end"];
    for path in [plain, compressed] {
        let view = run(&kira(), &["view", "-H", "-r", region, path]);
        assert_eq!(ids(&view), expected);
        let query = run(
            &kira(),
            &[
                "query",
                "-f",
                "%ID\\n",
                "-t",
                region,
                "--targets-overlap",
                "1",
                path,
            ],
        );
        assert_eq!(query.lines().collect::<Vec<_>>(), expected);
    }
    run(&kira(), &["index", "-t", compressed]);
    let view = run(&kira(), &["view", "-H", "-r", region, compressed]);
    assert_eq!(ids(&view), expected);

    let pos_overlap = run(
        &kira(),
        &[
            "view",
            "-H",
            "-r",
            region,
            "--regions-overlap",
            "0",
            compressed,
        ],
    );
    assert!(pos_overlap.is_empty());
}

#[test]
#[ignore = "requires tabix from HTSlib 1.24"]
fn sv_spans_match_tabix_with_both_writers_and_both_index_formats() {
    for index_option in [None, Some("-C")] {
        for write_kira in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let (_, compressed) = write_vcf(dir.path());
            let path = compressed.to_str().unwrap();
            let mut options = vec!["-p", "vcf"];
            options.extend(index_option);
            options.push(path);
            let mut local_options = vec!["tabix"];
            local_options.extend_from_slice(&options);
            let external = tool("tabix");
            if write_kira {
                run(&kira(), &local_options);
            } else {
                run(&external, &options);
            }
            let probes = INTERNAL_REGIONS
                .iter()
                .copied()
                .chain([("chr1:60000", None), ("chr1:125000", None)]);
            for (region, expected) in probes {
                let pos = region.split_once(':').unwrap().1;
                let range = format!("{region}-{pos}");
                let htslib = run(&external, &[path, &range]);
                let kira = run(&kira(), &["tabix", path, &range]);
                assert_eq!(
                    ids(&htslib),
                    expected.into_iter().collect::<Vec<_>>(),
                    "{region}"
                );
                assert_eq!(
                    kira, htslib,
                    "{region}, kira index {write_kira}, {index_option:?}"
                );
            }
        }
    }
}

#[test]
#[ignore = "requires bcftools 1.24"]
fn sv_spans_round_trip_through_both_bcf_writers_and_indexes() {
    let dir = tempfile::tempdir().unwrap();
    let (plain, _) = write_vcf(dir.path());
    let oracle = tool("bcftools");
    for (label, writer) in [("kira", kira()), ("oracle", oracle.clone())] {
        let binary = dir.path().join(format!("{label}.bcf"));
        let path = binary.to_str().unwrap();
        run(
            &writer,
            &["view", "-Ob", "-o", path, plain.to_str().unwrap()],
        );
        for indexer in [kira(), oracle.clone()] {
            run(&indexer, &["index", "-f", path]);
            let probes = INTERNAL_REGIONS.iter().copied().chain([
                ("chr1:60000", Some("del")),
                ("chr1:60001", None),
                ("chr1:125000", Some("mixed")),
                ("chr1:125001", None),
            ]);
            for (region, expected) in probes {
                let args = ["view", "-H", "-r", region, path];
                let htslib = run(&oracle, &args);
                let kira = run(&kira(), &args);
                assert_eq!(
                    ids(&htslib),
                    expected.into_iter().collect::<Vec<_>>(),
                    "{region}, {label}"
                );
                assert_eq!(ids(&kira), ids(&htslib), "{region}, {label}, {indexer:?}");
            }
        }
    }
}
