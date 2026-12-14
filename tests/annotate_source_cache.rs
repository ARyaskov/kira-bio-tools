#![cfg(feature = "cli")]

use std::fs::{self, File, FileTimes};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::{Command, Output, Stdio};
use std::time::{Duration, UNIX_EPOCH};

fn vcf(position: usize, info: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         ##INFO=<ID=VALUE,Number=1,Type=Integer,Description=\"Test annotation\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t{position}\t.\tA\tC\t.\tPASS\t{info}\n"
    )
}

fn run(mut command: Command) -> Output {
    let output = command.output().unwrap();
    assert!(
        output.status.success(),
        "{command:?}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn command() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-bt"))
}

fn annotate(directory: &Path, annotations: &Path, input: &Path, cache_plain: bool) -> Output {
    let mut cmd = command();
    cmd.current_dir(directory)
        .args(["annotate", "--no-ktile", "-c", "INFO/VALUE", "-a"])
        .arg(annotations)
        .arg(input);
    if cache_plain {
        cmd.arg("--cache-plain");
    }
    run(cmd)
}

fn rows(output: &[u8]) -> Vec<&str> {
    std::str::from_utf8(output)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect()
}

fn age(path: &Path) {
    File::options()
        .write(true)
        .open(path)
        .unwrap()
        .set_times(FileTimes::new().set_modified(UNIX_EPOCH + Duration::from_secs(1_000_000)))
        .unwrap();
}

fn compressed_vcf(path: &Path, position: usize) {
    let mut writer = noodles_bgzf::io::Writer::new(File::create(path).unwrap());
    writer.write_all(vcf(position, ".").as_bytes()).unwrap();
    writer.finish().unwrap();
}

#[test]
fn automatic_ani_cache_tracks_source_format_and_content() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    let input = dir.join("input.vcf");
    let annotations = dir.join("database.vcf");
    let alternate = dir.join("database-other.vcf");
    let binary = dir.join("database.bcf");
    fs::write(&input, vcf(17, ".")).unwrap();
    fs::write(&annotations, vcf(17, "VALUE=11")).unwrap();
    fs::write(&alternate, vcf(17, "VALUE=22")).unwrap();
    age(&annotations);
    let mut convert = command();
    convert
        .args(["view", "-Ob", "-o"])
        .arg(&binary)
        .arg(&alternate);
    run(convert);
    age(&binary);

    let first = annotate(dir, &annotations, &input, false);
    assert_eq!(
        rows(&first.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=11"]
    );
    let reused = annotate(dir, &annotations, &input, false);
    assert_eq!(rows(&reused.stdout), rows(&first.stdout));
    assert!(String::from_utf8_lossy(&reused.stderr).contains("Using existing ANI index"));
    let second = annotate(dir, &binary, &input, false);
    assert_eq!(
        rows(&second.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=22"]
    );

    let old_record = annotate(dir, &annotations, &input, false);
    assert_eq!(rows(&old_record.stdout), rows(&first.stdout));
    fs::write(&annotations, vcf(17, "VALUE=33")).unwrap();
    age(&annotations);
    let refreshed = annotate(dir, &annotations, &input, false);
    assert_eq!(
        rows(&refreshed.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=33"]
    );
}

#[test]
fn plain_cache_tracks_input_path_and_content() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    let annotations = dir.join("database.vcf");
    fs::write(&annotations, vcf(17, "VALUE=11")).unwrap();
    let left = dir.join("left");
    let right = dir.join("right");
    fs::create_dir(&left).unwrap();
    fs::create_dir(&right).unwrap();
    let a = left.join("input.vcf.gz");
    let b = right.join("input.vcf.gz");
    let legacy = dir.join("input.vcf");
    fs::write(&legacy, vcf(10, ".")).unwrap();
    compressed_vcf(&a, 17);
    compressed_vcf(&b, 18);
    age(&a);
    age(&b);

    let first = annotate(dir, &annotations, &a, true);
    let second = annotate(dir, &annotations, &b, true);
    assert_eq!(
        rows(&first.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=11"]
    );
    assert_eq!(rows(&second.stdout), ["chr1\t18\t.\tA\tC\t.\tPASS\t."]);
    assert_eq!(fs::read_to_string(&legacy).unwrap(), vcf(10, "."));

    compressed_vcf(&a, 19);
    age(&a);
    let refreshed = annotate(dir, &annotations, &a, true);
    assert_eq!(rows(&refreshed.stdout), ["chr1\t19\t.\tA\tC\t.\tPASS\t."]);
}

#[test]
fn plain_cache_refill_invalidates_derived_tile() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    let annotations = dir.join("database.vcf");
    let compressed = dir.join("input.vcf.gz");
    fs::write(&annotations, vcf(17, "VALUE=11")).unwrap();
    compressed_vcf(&compressed, 17);

    let mut build_tile = command();
    build_tile
        .current_dir(dir)
        .args([
            "annotate",
            "--cache-plain",
            "--force-build-ktile",
            "-c",
            "INFO/VALUE",
            "-a",
        ])
        .arg(&annotations)
        .arg(&compressed);
    let original = run(build_tile);
    assert_eq!(
        rows(&original.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=11"]
    );
    let tile = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .find(|path| path.extension().is_some_and(|ext| ext == "ktile"))
        .expect("a tile for the original plain cache");

    compressed_vcf(&compressed, 18);
    let mut reuse_only = command();
    reuse_only
        .current_dir(dir)
        .args([
            "annotate",
            "--cache-plain",
            "--no-build-ktile",
            "-c",
            "INFO/VALUE",
            "-a",
        ])
        .arg(&annotations)
        .arg(&compressed);
    let refreshed = run(reuse_only);
    assert_eq!(rows(&refreshed.stdout), ["chr1\t18\t.\tA\tC\t.\tPASS\t."]);
    assert!(!tile.exists());
}

#[test]
fn running_annotation_server_keeps_its_index_during_cache_rebuild() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    let input = dir.join("input.vcf");
    let annotations = dir.join("database.vcf");
    let alternate = dir.join("database.bcf");
    let replacement = dir.join("replacement.vcf");
    fs::write(&input, vcf(17, ".")).unwrap();
    fs::write(&annotations, vcf(17, "VALUE=11")).unwrap();
    fs::write(&replacement, vcf(17, "VALUE=22")).unwrap();
    let mut convert = command();
    convert
        .args(["view", "-Ob", "-o"])
        .arg(&alternate)
        .arg(replacement);
    run(convert);
    age(&alternate);

    let mut server = command()
        .current_dir(dir)
        .args(["annotate-serve", "-c", "INFO/VALUE", "-a"])
        .arg(&annotations)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = server.stdin.take().unwrap();
    let mut stdout = BufReader::new(server.stdout.take().unwrap());
    let mut request = |name: &str| {
        let output = dir.join(name);
        writeln!(stdin, "{}\t{}", input.display(), output.display()).unwrap();
        stdin.flush().unwrap();
        let mut response = String::new();
        stdout.read_line(&mut response).unwrap();
        assert!(response.starts_with("OK\t"), "{response}");
        fs::read(output).unwrap()
    };

    let before = request("first.vcf");
    assert_eq!(rows(&before), ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=11"]);
    let updated = annotate(dir, &alternate, &input, false);
    assert_eq!(
        rows(&updated.stdout),
        ["chr1\t17\t.\tA\tC\t.\tPASS\tVALUE=22"]
    );
    let after = request("second.vcf");
    assert_eq!(rows(&after), rows(&before));
    drop(stdin);
    assert!(server.wait().unwrap().success());
}

#[test]
#[ignore = "requires bcftools"]
fn cache_refill_matches_bcftools_annotation() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    let plain = dir.join("input.vcf");
    let input = dir.join("input.vcf.gz");
    let original = dir.join("annotations.vcf");
    let binary = dir.join("annotations.bcf");
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    fs::write(&plain, vcf(17, ".")).unwrap();
    let mut compress = Command::new(&bcftools);
    compress.args(["view", "-Oz", "-o"]).arg(&input).arg(&plain);
    run(compress);
    let mut index_input = Command::new(&bcftools);
    index_input.arg("index").arg(&input);
    run(index_input);
    for value in [11, 22] {
        fs::write(&original, vcf(17, &format!("VALUE={value}"))).unwrap();
        let mut convert = Command::new(&bcftools);
        convert
            .args(["view", "-Ob", "-o"])
            .arg(&binary)
            .arg(&original);
        run(convert);
        let mut index = Command::new(&bcftools);
        index.args(["index", "--force"]).arg(&binary);
        run(index);
        age(&binary);
        let mut reference = Command::new(&bcftools);
        reference
            .args(["annotate", "-c", "INFO/VALUE", "-a"])
            .arg(&binary)
            .arg(&input);
        let expected = run(reference);
        let _ = annotate(dir, &original, &input, true);
        let actual = annotate(dir, &binary, &input, true);
        assert_eq!(
            rows(&expected.stdout),
            [format!("chr1\t17\t.\tA\tC\t.\tPASS\tVALUE={value}")]
        );
        assert_eq!(rows(&actual.stdout), rows(&expected.stdout));
    }
}

#[test]
fn short_vcf_records_survive_index_build_and_refresh() {
    let dir = tempfile::tempdir().unwrap();
    let header = "##fileformat=VCFv4.2\n##contig=<ID=1,length=20>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    fs::write(
        dir.path().join("in.vcf"),
        format!("{header}1\t5\t.\tA\tC\t.\t.\t.\n"),
    )
    .unwrap();
    let database = dir.path().join("db.vcf");
    for id in ["a", "b"] {
        fs::write(&database, format!("{header}1\t5\t{id}\tA\tC\t.\t.\t.\n")).unwrap();
        age(&database);
        let mut cmd = command();
        cmd.current_dir(dir.path()).args([
            "annotate",
            "--no-ktile",
            "-a",
            "db.vcf",
            "-c",
            "ID",
            "in.vcf",
        ]);
        assert_eq!(
            rows(&run(cmd).stdout),
            [format!("1\t5\t{id}\tA\tC\t.\t.\t.")]
        );
    }
}
