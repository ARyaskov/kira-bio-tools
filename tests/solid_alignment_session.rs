#![cfg(feature = "cli")]

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::{Command, Output, Stdio};

use anyhow::Result;
use kira_ls_aligner::index::{Index, IndexConfig};
use kira_ls_aligner::io::read_reference;
use kira_ls_aligner::pipeline::insert_estimate::MIN_SAMPLES;
use kira_ls_aligner::seq::reverse_complement;
use serde_json::Value;

const PAIRS_PER_JOB: usize = MIN_SAMPLES / 2;

fn command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
    command
        .env("KIRA_BT_NO_PROGRESS", "1")
        .env_remove("KIRA_SOLID_ALIGN_THREADS");
    command
}

fn expect_success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn prepare_alignment(dir: &Path) -> Result<()> {
    let jobs = dir.join("jobs");
    let reference = dir.join("ref.fa");
    let index = dir.join("ref.kiraidx");
    let reads = [dir.join("R1.fq"), dir.join("R2.fq")];
    let mut random = 1224_u64;
    let sequence: Vec<_> = (0..4000)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(random >> 62) as usize]
        })
        .collect();
    fs::write(
        &reference,
        [b">chr1\n", sequence.as_slice(), b"\n"].concat(),
    )?;
    Index::build(read_reference(&reference)?, IndexConfig::default()).save(&index)?;

    const LEN: usize = 80;
    let quality = "I".repeat(LEN);
    let [mut r1, mut r2] = reads
        .each_ref()
        .map(|path| BufWriter::new(File::create(path).unwrap()));
    for pair in 0..MIN_SAMPLES + 2 * PAIRS_PER_JOB {
        let start = 100 + pair % 80;
        let end = start + 380;
        let first = std::str::from_utf8(&sequence[start..start + LEN])?;
        let second = reverse_complement(&sequence[end - LEN..end]);
        let second = std::str::from_utf8(&second)?;
        writeln!(r1, "@pair{pair}/1\n{first}\n+\n{quality}")?;
        writeln!(r2, "@pair{pair}/2\n{second}\n+\n{quality}")?;
    }
    r1.flush()?;
    r2.flush()?;

    expect_success(
        command()
            .args(["solid-jobs", "prepare", "--jobs"])
            .arg(&jobs)
            .arg("--aligner-ref")
            .arg(&reference)
            .arg("--aligner-index")
            .arg(&index)
            .arg("--aligner-r1")
            .arg(&reads[0])
            .arg("--aligner-r2")
            .arg(&reads[1])
            .arg("--aligner-batch")
            .arg((2 * LEN * PAIRS_PER_JOB).to_string())
            .args([
                "--threads",
                "1",
                "--batches-per-job",
                "1",
                "--window-mb",
                "1",
                "--mpileup-max-depth",
                "12",
                "--bam-markdup",
            ])
            .output()?,
    );
    Ok(())
}

fn align(dir: &Path, subcommand: &str) -> Command {
    let mut command = command();
    command
        .args(["solid-jobs", subcommand, "--jobs"])
        .arg(dir.join("jobs"))
        .arg("--reference")
        .arg(dir.join("ref.fa"))
        .arg("--index")
        .arg(dir.join("ref.kiraidx"))
        .args(["--threads", "1"]);
    command
}

#[test]
fn alignment_jobs_require_the_linked_aligner_version() -> Result<()> {
    let dir = tempfile::tempdir()?;
    prepare_alignment(dir.path())?;
    let jobs = dir.path().join("jobs");
    let manifest_path = jobs.join("alignment.json");
    let manifest: Value = serde_json::from_slice(&fs::read(&manifest_path)?)?;
    assert_eq!(
        manifest["algorithm"],
        format!(
            "kira-bt/{}/kira-ls-aligner/{}/3",
            env!("CARGO_PKG_VERSION"),
            kira_ls_aligner::VERSION
        )
    );
    expect_success(align(dir.path(), "check-alignment").output()?);
    let mut previous = manifest;
    let spec = previous.as_object_mut().unwrap();
    spec.remove("kira_bt_version");
    spec.remove("parameters_sha256");
    for version in [kira_ls_aligner::VERSION, "0.9.0"] {
        previous["algorithm"] = format!(
            "kira-bt/{}/kira-ls-aligner/{version}/2",
            env!("CARGO_PKG_VERSION")
        )
        .into();
        fs::write(&manifest_path, serde_json::to_vec(&previous)?)?;
        let rejected = align(dir.path(), "align").args(["--job", "0"]).output()?;
        assert!(!rejected.status.success());
        let stderr = String::from_utf8_lossy(&rejected.stderr);
        assert!(
            stderr.contains("incompatible distributed alignment version"),
            "{stderr}"
        );
        assert!(!jobs.join("aligned/00000000.bam").exists());
    }

    Ok(())
}

#[test]
fn alignment_session_reuses_index_and_accepts_only_appended_jobs() -> Result<()> {
    let dir = tempfile::tempdir()?;
    prepare_alignment(dir.path())?;
    let jobs = dir.path().join("jobs");
    let reference = dir.path().join("ref.fa");
    let manifest_path = jobs.join("alignment.json");
    let manifest: Value = serde_json::from_slice(&fs::read(&manifest_path)?)?;
    assert_eq!(manifest["calibrated_pairs"], MIN_SAMPLES);
    assert_eq!(manifest["jobs"].as_array().unwrap().len(), 2);

    let archive = |id| jobs.join(format!("aligned/{id:08}.bam"));
    let mut expected = Vec::new();
    for id in [0, 1] {
        expect_success(
            align(dir.path(), "align")
                .arg("--job")
                .arg(id.to_string())
                .output()?,
        );
        expected.push(fs::read(archive(id))?);
        fs::remove_file(archive(id))?;
    }

    let publish = |manifest: &Value| -> Result<()> {
        let tmp = tempfile::NamedTempFile::new_in(&jobs)?;
        serde_json::to_writer(tmp.as_file(), manifest)?;
        tmp.persist(&manifest_path)?;
        Ok(())
    };
    let mut initial = manifest.clone();
    initial["sealed"] = false.into();
    initial["jobs"].as_array_mut().unwrap().truncate(1);
    publish(&initial)?;

    let log = dir.path().join("session.log");
    let mut session = align(dir.path(), "align-session")
        .env("KIRA_SOLID_PROGRESS", "1")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(File::create(&log)?)
        .spawn()?;
    let mut input = session.stdin.take().unwrap();
    let mut output = BufReader::new(session.stdout.take().unwrap()).lines();
    assert_eq!(output.next().transpose()?.as_deref(), Some("ready"));
    let original_reference = fs::read(&reference)?;
    fs::remove_file(&reference)?;
    let mut submit = |id: usize, response: &str| -> Result<()> {
        writeln!(input, "{id}")?;
        input.flush()?;
        assert_eq!(output.next().transpose()?.as_deref(), Some(response));
        Ok(())
    };
    submit(0, "error 0")?;
    assert!(!archive(0).exists());
    fs::write(&reference, b">wrong\nAAAA\n")?;
    submit(0, "error 0")?;
    assert!(!archive(0).exists());
    fs::write(&reference, original_reference)?;
    submit(0, "done 0")?;
    assert_eq!(fs::read(archive(0))?, expected[0]);

    let mut different = manifest.clone();
    different["settings"]["window_mb"] = 2.into();
    publish(&different)?;
    submit(1, "error 1")?;
    assert!(!archive(1).exists());

    publish(&manifest)?;
    let shard = jobs.join("reads/00000001.R1.fq.gz");
    let intact = fs::read(&shard)?;
    fs::write(&shard, b"wrong FASTQ")?;
    submit(1, "error 1")?;
    assert!(!archive(1).exists());
    fs::write(&shard, intact)?;
    submit(1, "done 1")?;
    assert_eq!(fs::read(archive(1))?, expected[1]);
    drop(input);
    assert!(session.wait()?.success());
    assert!(output.next().is_none());
    let log = fs::read_to_string(log)?;
    assert_eq!(log.matches("[KIRA_SOLID] loading index").count(), 1);
    assert!(log.contains("SOLID job parameters SHA-256 mismatch"));
    assert!(log.contains("FASTQ shard SHA-256 mismatch"));
    for id in [0, 1] {
        assert!(log.contains(&format!(
            "[KIRA_SOLID_ALIGNMENT_PROGRESS] {id} {PAIRS_PER_JOB} {PAIRS_PER_JOB}"
        )));
    }
    Ok(())
}
