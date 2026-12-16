#![cfg(feature = "cli")]

use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BOUNDARY: usize = 1_000_000;
const CONTIGS: [&str; 2] = ["chrZ", "chrA"];

struct Fixture {
    directory: tempfile::TempDir,
    reference: PathBuf,
    reads: PathBuf,
}

impl Fixture {
    fn new() -> Self {
        let directory = tempfile::tempdir().unwrap();
        let reference = directory.path().join("ref.fa");
        let reads = directory.path().join("reads.fq");
        let mut fasta = BufWriter::new(File::create(&reference).unwrap());
        let mut fastq = BufWriter::new(File::create(&reads).unwrap());
        let quality = "I".repeat(150);
        let mut seed = 0x2a3344_u64;
        for contig in CONTIGS {
            let mut sequence = vec![b'N'; BOUNDARY - 400];
            sequence.extend((0..800).map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 62) as usize]
            }));
            writeln!(fasta, ">{contig}").unwrap();
            for line in sequence.chunks(80) {
                fasta.write_all(line).unwrap();
                fasta.write_all(b"\n").unwrap();
            }

            let mut donor = sequence.clone();
            for position in [BOUNDARY - 10, BOUNDARY + 10] {
                donor[position] = if sequence[position] == b'A' {
                    b'C'
                } else {
                    b'A'
                };
            }
            for (name, start, count, alternate) in [
                ("early", BOUNDARY - 175, 12, false),
                ("bridge", BOUNDARY - 100, 16, true),
                ("late", BOUNDARY - 30, 1, true),
                ("next", BOUNDARY + 80, 1, false),
            ] {
                for i in 0..count {
                    let bases = if alternate && i == 0 {
                        &donor
                    } else {
                        &sequence
                    };
                    let read = std::str::from_utf8(&bases[start..start + 150]).unwrap();
                    writeln!(fastq, "@{contig}-{name}{i}\n{read}\n+\n{quality}").unwrap();
                }
            }
        }
        fasta.flush().unwrap();
        fastq.flush().unwrap();
        Self {
            directory,
            reference,
            reads,
        }
    }

    fn solid_command(&self, max_depth: &str) -> Command {
        let mut command = command();
        command
            .args(["solid", "--aligner-ref"])
            .arg(&self.reference)
            .arg("--aligner-r1")
            .arg(&self.reads)
            .args(["--threads", "1", "--call", "--mpileup-max-depth", max_depth])
            .args(["--mpileup-annotate", "AD,DP", "--mpileup-nm-weight", "off"])
            .args(["--mpileup-indel-realign", "off"]);
        command
    }
}

fn command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
    command
        .env("KIRA_BT_NO_PROGRESS", "1")
        .env_remove("KIRA_SOLID_PROGRESS")
        .env_remove("KIRA_SOLID_DUMP_BAM");
    command
}

fn jobs(action: &str, jobs: &Path, args: &[&OsStr]) -> Output {
    command()
        .args(["solid-jobs", action, "--jobs"])
        .arg(jobs)
        .args(args)
        .output()
        .unwrap()
}

fn worker(jobs_dir: &Path, reference: &Path, index: &str) -> Output {
    command()
        .env("KIRA_SOLID_PROGRESS", "1")
        .args(["solid-jobs", "run", "--jobs"])
        .arg(jobs_dir)
        .arg("--reference")
        .arg(reference)
        .args(["--worker-index", index, "--workers", "2"])
        .output()
        .unwrap()
}

fn collect(jobs_dir: &Path, output: &Path) -> Output {
    jobs(
        "collect",
        jobs_dir,
        &[OsStr::new("--output"), output.as_os_str()],
    )
}

fn require_success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn two_workers_reproduce_the_whole_capped_solid_vcf() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let whole = dir.join("whole.vcf");
    let uncapped = dir.join("uncapped.vcf");
    let jobs_dir = dir.join("jobs");
    let merged = dir.join("merged.vcf");
    for (output, cap) in [(&whole, "12"), (&uncapped, "0")] {
        require_success(
            fixture
                .solid_command(cap)
                .arg("-o")
                .arg(output)
                .output()
                .unwrap(),
        );
    }
    let baseline = fs::read_to_string(&whole).unwrap();
    assert_ne!(baseline, fs::read_to_string(&uncapped).unwrap());
    for contig in CONTIGS {
        for position in [BOUNDARY - 9, BOUNDARY + 11] {
            assert!(
                baseline.lines().any(|line| {
                    let mut fields = line.split('\t');
                    fields.next() == Some(contig)
                        && fields.next().and_then(|p| p.parse::<usize>().ok()) == Some(position)
                }),
                "{contig}:{position} missing from whole VCF"
            );
        }
    }

    require_success(
        fixture
            .solid_command("12")
            .args(["--window-mb", "1", "--export-jobs"])
            .arg(&jobs_dir)
            .output()
            .unwrap(),
    );
    let wrong_reference = dir.join("wrong.fa");
    let mut wrong_bases = fs::read(&fixture.reference).unwrap();
    let base_offset = wrong_bases.iter().position(|&byte| byte == b'\n').unwrap() + 1;
    wrong_bases[base_offset] = b'T';
    fs::write(&wrong_reference, wrong_bases).unwrap();
    assert!(!worker(&jobs_dir, &wrong_reference, "0").status.success());

    let result = worker(&jobs_dir, &fixture.reference, "0");
    let stderr = String::from_utf8_lossy(&result.stderr);
    let mut manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(jobs_dir.join("manifest.json")).unwrap()).unwrap();
    let tasks = manifest["jobs"].as_array().unwrap();
    assert_eq!(tasks.len(), 4);
    let expected_progress: Vec<_> = tasks
        .iter()
        .step_by(2)
        .flat_map(|task| {
            let count = task["windows"].as_array().unwrap().len();
            (0..=count).map(move |done| format!("{done} {count}"))
        })
        .collect();
    assert_eq!(
        stderr
            .lines()
            .filter_map(|line| line.strip_prefix("[KIRA_SOLID_PROGRESS] "))
            .collect::<Vec<_>>(),
        expected_progress,
        "{stderr}"
    );
    require_success(result);
    let worker_zero = fs::read_to_string(jobs_dir.join("results/00000000.vcf")).unwrap();
    assert!(worker_zero.lines().any(|line| line.starts_with("chrZ\t")));
    assert!(!jobs_dir.join("results/00000001.vcf").exists());
    assert!(!collect(&jobs_dir, &merged).status.success());
    assert!(!merged.exists());

    let other_reference = dir.join("worker-1-ref.fa");
    fs::copy(&fixture.reference, &other_reference).unwrap();
    require_success(worker(&jobs_dir, &other_reference, "1"));
    let worker_one = fs::read_to_string(jobs_dir.join("results/00000001.vcf")).unwrap();
    assert!(worker_one.lines().any(|line| line.starts_with("chrZ\t")));
    fs::write(dir.join("worker-1-ref.fa.fai"), b"").unwrap();
    let wrong_index = worker(&jobs_dir, &other_reference, "1");
    assert!(!wrong_index.status.success());
    assert!(String::from_utf8_lossy(&wrong_index.stderr).contains("reference .fai does not match"));
    let first_path = jobs_dir.join("results/00000000.vcf");
    let receipt = first_path.with_extension("sha256");
    let original_receipt = fs::read(&receipt).unwrap();
    fs::copy(jobs_dir.join("results/00000001.sha256"), &receipt).unwrap();
    assert!(!collect(&jobs_dir, &merged).status.success());
    fs::write(&receipt, original_receipt).unwrap();
    let mut changed = String::new();
    let mut changed_qual = false;
    for line in worker_zero.lines() {
        if !changed_qual && !line.starts_with('#') {
            let mut columns: Vec<_> = line.split('\t').collect();
            columns[5] = if columns[5] == "99" { "98" } else { "99" };
            changed.push_str(&columns.join("\t"));
            changed_qual = true;
        } else {
            changed.push_str(line);
        }
        changed.push('\n');
    }
    assert!(changed_qual);
    fs::write(&first_path, changed).unwrap();
    let failed = collect(&jobs_dir, &merged);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("missing or changed result"));
    let first_window = tasks[0]["windows"][0]["index"].as_u64().unwrap();
    let window = jobs_dir.join(format!("w_0_{first_window}.bam"));
    let original = fs::read(&window).unwrap();
    let mut changed = original.clone();
    changed.push(0);
    fs::write(&window, changed).unwrap();
    let failed = worker(&jobs_dir, &fixture.reference, "0");
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("BAM window SHA-256 mismatch"));
    fs::write(&window, original).unwrap();
    require_success(jobs(
        "run",
        &jobs_dir,
        &[
            OsStr::new("--reference"),
            fixture.reference.as_os_str(),
            OsStr::new("--job"),
            OsStr::new("0"),
        ],
    ));
    assert_eq!(fs::read_to_string(first_path).unwrap(), worker_zero);
    require_success(collect(&jobs_dir, &merged));
    assert_eq!(fs::read(merged).unwrap(), baseline.as_bytes());

    fs::rename(
        jobs_dir.join("results"),
        jobs_dir.join("two-worker-results"),
    )
    .unwrap();
    fs::create_dir(jobs_dir.join("results")).unwrap();
    require_success(jobs(
        "run",
        &jobs_dir,
        &[
            OsStr::new("--reference"),
            fixture.reference.as_os_str(),
            OsStr::new("--workers"),
            OsStr::new("1"),
        ],
    ));
    let single_worker = dir.join("single-worker.vcf");
    require_success(collect(&jobs_dir, &single_worker));
    assert_eq!(fs::read(single_worker).unwrap(), baseline.as_bytes());

    let legacy = dir.join("legacy");
    fs::create_dir_all(legacy.join("results")).unwrap();
    fs::copy(jobs_dir.join("header.sam"), legacy.join("header.sam")).unwrap();
    let mut contigs = Vec::new();
    let (pairs, _) = tasks.as_chunks::<2>();
    for (ref_id, pair) in pairs.iter().enumerate() {
        let mut windows = std::collections::BTreeMap::new();
        for job in pair {
            for window in job["windows"].as_array().unwrap() {
                let index = window["index"].as_u64().unwrap();
                windows.insert(index, window.clone());
            }
        }
        for index in windows.keys() {
            let bam = format!("w_{ref_id}_{index}.bam");
            fs::copy(jobs_dir.join(&bam), legacy.join(&bam)).unwrap();
        }
        contigs.push(serde_json::json!({"ref_id": ref_id, "windows": windows.into_values().collect::<Vec<_>>()}));
    }
    manifest["version"] = 1.into();
    manifest["jobs"] = contigs.into();
    manifest.as_object_mut().unwrap().remove("ploidy");
    manifest.as_object_mut().unwrap().remove("kira_bt_version");
    manifest
        .as_object_mut()
        .unwrap()
        .remove("parameters_sha256");
    for (field, value, diagnostic) in [
        ("mpileup_nm_weight", "3,NaN", "finite nonnegative numbers"),
        ("mpileup_indel_realign", "typo", "unknown variant"),
    ] {
        let mut malformed = manifest.clone();
        malformed["settings"][field] = value.into();
        fs::write(
            legacy.join("manifest.json"),
            serde_json::to_vec(&malformed).unwrap(),
        )
        .unwrap();
        let result = worker(&legacy, &fixture.reference, "0");
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success());
        assert!(stderr.contains(diagnostic), "{stderr}");
    }
    assert_eq!(fs::read_dir(legacy.join("results")).unwrap().count(), 0);
    manifest["settings"]["mpileup_nm_weight"] = "0".into();
    fs::write(
        legacy.join("manifest.json"),
        serde_json::to_vec(&manifest).unwrap(),
    )
    .unwrap();
    require_success(worker(&legacy, &fixture.reference, "0"));
    require_success(worker(&legacy, &fixture.reference, "1"));
    let legacy_vcf = dir.join("legacy.vcf");
    require_success(collect(&legacy, &legacy_vcf));
    assert_eq!(fs::read(legacy_vcf).unwrap(), baseline.as_bytes());
}

#[test]
fn collecting_again_repairs_a_missing_or_stale_index() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let jobs_dir = dir.join("jobs");
    let merged = dir.join("merged.vcf.gz");
    let index = dir.join("merged.vcf.gz.csi");
    require_success(
        fixture
            .solid_command("12")
            .args([
                "--window-mb",
                "1",
                "-Oz",
                "--write-index=csi",
                "--export-jobs",
            ])
            .arg(&jobs_dir)
            .output()
            .unwrap(),
    );
    require_success(worker(&jobs_dir, &fixture.reference, "0"));
    require_success(worker(&jobs_dir, &fixture.reference, "1"));
    require_success(collect(&jobs_dir, &merged));
    let expected_vcf = fs::read(&merged).unwrap();
    let expected_index = fs::read(&index).unwrap();
    fs::remove_file(&index).unwrap();
    require_success(collect(&jobs_dir, &merged));
    assert_eq!(fs::read(&index).unwrap(), expected_index);
    fs::write(&index, b"stale").unwrap();
    require_success(collect(&jobs_dir, &merged));
    assert_eq!(fs::read(&index).unwrap(), expected_index);
    assert_eq!(fs::read(&merged).unwrap(), expected_vcf);
}

#[test]
fn paired_jobs_reject_missing_changed_and_unexpected_ploidy_files() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let custom = dir.join("custom");
    let default = dir.join("default");
    let ploidy = dir.join("source-ploidy.txt");
    let r2 = dir.join("r2.fq");
    fs::copy(&fixture.reads, &r2).unwrap();
    let specified = b"*\t*\t*\tF\t1\n";
    let altered = b"*\t*\t*\tF\t2\n";
    fs::write(&ploidy, specified).unwrap();

    for path in [&custom, &default] {
        let mut prepare = command();
        prepare
            .args(["solid-jobs", "prepare", "--jobs"])
            .arg(path)
            .arg("--aligner-ref")
            .arg(&fixture.reference)
            .arg("--aligner-r1")
            .arg(&fixture.reads)
            .arg("--aligner-r2")
            .arg(&r2)
            .args([
                "--window-mb",
                "1",
                "--mpileup-max-depth",
                "12",
                "--threads",
                "1",
                "--call",
            ]);
        if path == &custom {
            prepare.arg("--call-ploidy-file").arg(&ploidy);
        }
        require_success(prepare.output().unwrap());
    }
    let expect_failure = |output: Output, message: &str| {
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(message),
            "{stderr}"
        );
        assert!(stderr.contains("ploidy.txt"), "{stderr}");
    };
    let input = custom.join("ploidy.txt");
    let pileup = custom.join("pileup");
    fs::remove_file(&input).unwrap();
    expect_failure(jobs("windows", &custom, &[]), "open SOLID ploidy file");
    fs::write(&input, altered).unwrap();
    expect_failure(jobs("windows", &custom, &[]), "SHA-256 mismatch");
    assert!(!pileup.exists());
    fs::write(&input, specified).unwrap();
    require_success(jobs("windows", &custom, &[]));

    let exported = pileup.join("ploidy.txt");
    fs::remove_file(&exported).unwrap();
    expect_failure(
        worker(&pileup, &fixture.reference, "0"),
        "open SOLID ploidy file",
    );
    fs::write(&exported, altered).unwrap();
    expect_failure(worker(&pileup, &fixture.reference, "0"), "SHA-256 mismatch");
    assert_eq!(fs::read_dir(pileup.join("results")).unwrap().count(), 0);
    fs::write(&exported, specified).unwrap();
    require_success(worker(&pileup, &fixture.reference, "0"));

    fs::write(default.join("ploidy.txt"), specified).unwrap();
    expect_failure(
        jobs("windows", &default, &[]),
        "unexpected SOLID ploidy file",
    );
    assert!(!default.join("pileup").exists());
    fs::remove_file(default.join("ploidy.txt")).unwrap();
    require_success(jobs("windows", &default, &[]));
    let pileup = default.join("pileup");
    fs::write(pileup.join("ploidy.txt"), specified).unwrap();
    expect_failure(
        worker(&pileup, &fixture.reference, "0"),
        "unexpected SOLID ploidy file",
    );
    assert_eq!(fs::read_dir(pileup.join("results")).unwrap().count(), 0);
}

#[test]
fn solid_gvcf_keeps_reference_blocks_across_window_and_job_boundaries() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let jobs = dir.join("gvcf-jobs");
    let run = || {
        let mut command = fixture.solid_command("12");
        command.args(["-g", "1,10", "-Ov"]);
        command
    };
    let whole = run().output().unwrap();
    assert!(
        whole.status.success(),
        "{}",
        String::from_utf8_lossy(&whole.stderr)
    );
    let vcf = String::from_utf8(whole.stdout).unwrap();
    let mut across = 0;
    let mut last_end = 0;
    let mut last_chrom = "";
    let mut variants = 0;
    for line in vcf.lines().filter(|line| !line.starts_with('#')) {
        let cols: Vec<_> = line.split('\t').collect();
        let pos = cols[1].parse::<usize>().unwrap();
        assert!(cols[0] != last_chrom || pos > last_end, "{line}");
        last_chrom = cols[0];
        last_end = pos;
        if cols[4] == "<NON_REF>" {
            let info = |key: &str| {
                cols[7]
                    .split(';')
                    .find_map(|field| field.strip_prefix(key))
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            };
            last_end = info("END=");
            assert!(last_end >= pos);
            assert_eq!(cols[9], format!("0/0:{}", info("MIN_DP=")));
            if pos <= BOUNDARY && last_end > BOUNDARY {
                across += 1;
            }
        } else {
            variants += 1;
        }
    }
    assert_eq!(across, 2, "{vcf}");
    assert_eq!(variants, 4, "{vcf}");
    let windowed = run()
        .args(["--window-mb", "1", "-o", "-"])
        .output()
        .unwrap();
    assert_eq!(windowed.stdout, vcf.as_bytes());
    require_success(
        run()
            .args(["--window-mb", "1", "--export-jobs"])
            .arg(&jobs)
            .output()
            .unwrap(),
    );
    for index in ["0", "1"] {
        require_success(worker(&jobs, &fixture.reference, index));
    }
    let collected = dir.join("joined.g.vcf");
    require_success(collect(&jobs, &collected));
    assert_eq!(fs::read_to_string(collected).unwrap(), vcf);
}

#[test]
fn pileup_session_rechecks_reference_and_index_only_on_change() {
    use std::io::{BufRead, BufReader};
    use std::process::Stdio;
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let root = dir.join("jobs");
    require_success(
        fixture
            .solid_command("12")
            .args(["--window-mb", "1", "--export-jobs"])
            .arg(&root)
            .output()
            .unwrap(),
    );
    let mut child = command()
        .args(["solid-jobs", "run-session", "--jobs"])
        .arg(&root)
        .arg("--reference")
        .arg(&fixture.reference)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    let mut lines = BufReader::new(child.stdout.take().unwrap()).lines();
    assert_eq!(lines.next().unwrap().unwrap(), "ready");
    let mut job = |task, expected: &str| {
        writeln!(input, "{task}").unwrap();
        assert_eq!(lines.next().unwrap().unwrap(), expected);
    };
    job(0, "done 0");
    job(1, "done 1");
    let original = fs::read(&fixture.reference).unwrap();
    let mut changed = original.clone();
    changed[12] = b'A';
    let replacement = dir.join("replacement");
    fs::write(&replacement, &changed).unwrap();
    fs::rename(replacement, &fixture.reference).unwrap();
    job(0, "error 0");
    fs::write(&fixture.reference, &original).unwrap();
    job(0, "done 0");
    fs::write(dir.join("ref.fa.fai"), b"changed").unwrap();
    job(1, "error 1");
    drop(input);
    let result = child.wait_with_output().unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stderr}");
    assert_eq!(
        stderr.matches("verifying reference SHA-256").count(),
        4,
        "{stderr}"
    );
}

fn read_report(path: &Path) -> serde_json::Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

#[test]
fn distributed_report_matches_local_observations_and_published_files() {
    use sha2::{Digest, Sha256};
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let root = dir.join("jobs");
    let local_vcf = dir.join("local.vcf.gz");
    let merged = dir.join("merged.vcf.gz");
    let local_json = dir.join("local.json");
    let report = dir.join("distributed.json");
    for (path, mode, destination) in [
        (&local_json, "-o", &local_vcf),
        (&report, "--export-jobs", &root),
    ] {
        require_success(
            fixture
                .solid_command("12")
                .args([
                    "--window-mb",
                    "1",
                    "--call-annotate",
                    "GQ",
                    "-Oz",
                    "--write-index=csi",
                    "--aligner-report",
                ])
                .arg(path)
                .arg(mode)
                .arg(destination)
                .output()
                .unwrap(),
        );
    }
    assert!(!report.exists());
    assert!(
        !fs::read_to_string(root.join("manifest.json"))
            .unwrap()
            .contains("distributed.json")
    );
    for id in ["1", "0"] {
        require_success(worker(&root, &fixture.reference, id));
    }
    require_success(collect(&root, &merged));
    require_success(collect(&root, &merged));
    assert_eq!(fs::read(&merged).unwrap(), fs::read(&local_vcf).unwrap());
    let expected = read_report(&local_json);
    let actual = read_report(&report);
    for section in [
        "alignment",
        "observations",
        "coverage",
        "calling",
        "genotyping",
        "filtering",
        "integrity",
        "provenance",
    ] {
        assert_eq!(actual[section], expected[section], "{section}");
    }
    assert_eq!(actual["alignment"]["records"], 60);
    assert_eq!(actual["calling"]["variants"], 4);
    assert_eq!(actual["genotyping"]["ploidy"]["2"], 4);
    assert_eq!(
        actual["execution"]["job_time_ms"]["local_compute"]["count"],
        actual["execution"]["jobs"]
    );
    assert!(actual["execution"]["jobs"].as_u64().unwrap() >= 2);
    for (key, path) in [
        ("output_sha256", merged),
        ("index_sha256", dir.join("merged.vcf.gz.csi")),
    ] {
        assert_eq!(
            actual["integrity"][key],
            Sha256::digest(fs::read(path).unwrap())
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect::<String>()
        );
    }
}

#[test]
fn paired_preparation_defers_report_until_pileup_collection() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let root = dir.join("alignment");
    let r2 = dir.join("r2.fq");
    fs::copy(&fixture.reads, &r2).unwrap();
    let report = dir.join("paired.json");
    require_success(
        command()
            .args(["solid-jobs", "prepare", "--jobs"])
            .arg(&root)
            .arg("--aligner-ref")
            .arg(&fixture.reference)
            .arg("--aligner-r1")
            .arg(&fixture.reads)
            .arg("--aligner-r2")
            .arg(&r2)
            .args([
                "--mpileup-max-depth",
                "12",
                "--window-mb",
                "1",
                "--threads",
                "1",
                "--call",
                "--aligner-report",
            ])
            .arg(&report)
            .output()
            .unwrap(),
    );
    require_success(jobs("windows", &root, &[]));
    assert!(!report.exists());
    let pileup = root.join("pileup");
    for id in ["0", "1"] {
        require_success(worker(&pileup, &fixture.reference, id));
    }
    require_success(collect(&pileup, &dir.join("paired.vcf")));
    let actual = read_report(&report);
    assert_eq!(actual["alignment"]["primary_reads"], 120);
    assert!(actual["execution"]["stage_ms"]["calibration"].is_number());
    assert!(actual["execution"]["stage_ms"]["merge_windows"].is_number());
    assert!(actual["provenance"]["input_sha256"]["r2"].is_string());
}

#[test]
fn binary_jobs_preserve_calls_and_merge_reference_blocks_at_collection() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    for (label, mode) in [
        ("legacy", "--legacy-call"),
        ("consensus", "--call-consensus"),
    ] {
        let root = dir.join(label);
        let local = dir.join(format!("{label}.local.bcf"));
        let output = dir.join(format!("{label}.collected.bcf"));
        let report = dir.join(format!("{label}.json"));
        for (flag, target) in [("-o", &local), ("--export-jobs", &root)] {
            let mut cmd = fixture.solid_command("12");
            cmd.args([
                "--window-mb",
                "1",
                mode,
                "--call-annotate",
                "GQ",
                "--gvcf",
                "2,10",
                "-Ob",
                "--write-index=csi",
            ]);
            if flag == "--export-jobs" {
                cmd.arg("--aligner-report").arg(&report);
            }
            require_success(cmd.arg(flag).arg(target).output().unwrap());
        }
        for worker_id in ["0", "1"] {
            require_success(worker(&root, &fixture.reference, worker_id));
        }
        let shard = root.join("results/00000000.bcf");
        assert!(fs::read(&shard).unwrap().starts_with(b"BCF\x02\x02"));
        assert!(!shard.with_extension("vcf").exists());
        require_success(collect(&root, &output));
        assert_eq!(fs::read(&local).unwrap(), fs::read(&output).unwrap());
        let stats = read_report(&report);
        assert!(stats["calling"]["records"].as_u64().unwrap() > 4);
        assert!(stats["integrity"]["index_sha256"].is_string());
    }
}
