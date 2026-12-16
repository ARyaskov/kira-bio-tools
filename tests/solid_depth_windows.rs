#![cfg(feature = "cli")]

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BOUNDARY: usize = 1_000_000;
const SNVS: [usize; 2] = [BOUNDARY - 10, BOUNDARY + 10];

struct Fixture {
    directory: tempfile::TempDir,
    reference: PathBuf,
    reads: PathBuf,
}

impl Fixture {
    fn new() -> Self {
        Self::with_reads(|fastq, sequence| {
            let mut donor = sequence.to_vec();
            for pos in SNVS {
                donor[pos] = if sequence[pos] == b'A' { b'C' } else { b'A' };
            }
            for (name, start, count, has_alternate) in [
                ("early", BOUNDARY - 175, 2, false),
                ("bridge", BOUNDARY - 100, 6, true),
                ("late", BOUNDARY - 30, 1, true),
                ("next-window", BOUNDARY + 80, 1, false),
            ] {
                for i in 0..count {
                    let bases = if has_alternate && i == 0 {
                        &donor
                    } else {
                        sequence
                    };
                    write_read(fastq, &format!("{name}{i}"), &bases[start..start + 150]);
                }
            }
        })
    }

    fn with_reads(write_reads: impl FnOnce(&mut BufWriter<File>, &[u8])) -> Self {
        let directory = tempfile::tempdir().unwrap();
        let reference = directory.path().join("ref.fa");
        let reads = directory.path().join("reads.fq");
        let mut sequence = vec![b'N'; BOUNDARY - 400];
        let mut state = 0x2a3344_u64;
        sequence.extend((0..800).map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 62) as usize]
        }));
        let mut fasta = BufWriter::new(File::create(&reference).unwrap());
        writeln!(fasta, ">chrT").unwrap();
        for line in sequence.chunks(80) {
            fasta.write_all(line).unwrap();
            fasta.write_all(b"\n").unwrap();
        }
        fasta.flush().unwrap();

        let mut fastq = BufWriter::new(File::create(&reads).unwrap());
        write_reads(&mut fastq, &sequence);
        fastq.flush().unwrap();
        Self {
            directory,
            reference,
            reads,
        }
    }

    fn with_boundary_deletion() -> Self {
        Self::with_reads(|fastq, sequence| {
            let mut donor = sequence.to_vec();
            for pos in [BOUNDARY - 35, BOUNDARY + 38] {
                donor[pos] = if sequence[pos] == b'A' { b'C' } else { b'A' };
            }
            donor.drain(BOUNDARY..BOUNDARY + 3);
            for (name, start, count, mixed) in [
                ("early", BOUNDARY - 170, 8, false),
                ("alts", BOUNDARY - 100, 23, true),
                ("late", BOUNDARY - 56, 8, true),
                ("right", BOUNDARY + 8, 10, false),
            ] {
                for i in 0..count {
                    let bases = if mixed && i % 4 != 3 {
                        &donor
                    } else {
                        sequence
                    };
                    write_read(fastq, &format!("{name}{i}"), &bases[start..start + 150]);
                }
            }
        })
    }

    fn with_clipped_duplicate() -> Self {
        Self::with_reads(|fastq, sequence| {
            let mut donor = sequence.to_vec();
            let snv = SNVS[0];
            donor[snv] = if sequence[snv] == b'A' { b'C' } else { b'A' };
            let anchor = BOUNDARY - 25;
            let clipped_start = BOUNDARY + 5;
            let mut clipped = sequence[anchor..anchor + 150].to_vec();
            for base in &mut clipped[..clipped_start - anchor] {
                let index = b"ACGT"
                    .iter()
                    .position(|&expected| expected == *base)
                    .unwrap();
                *base = b"CGTA"[index];
            }
            write_read_with_quality(fastq, "unclipped", &donor[anchor..anchor + 150], ':');
            write_read(fastq, "clipped", &clipped);
            for (name, start) in [
                ("independent-a", BOUNDARY - 130),
                ("independent-b", BOUNDARY - 110),
            ] {
                write_read(fastq, name, &donor[start..start + 150]);
            }
        })
    }

    fn command(&self, windows: &str, cap: &str) -> Command {
        self.command_threads(windows, cap, "1")
    }

    fn command_threads(&self, windows: &str, cap: &str, threads: &str) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
        command
            .args(["solid", "--aligner-ref"])
            .arg(&self.reference)
            .arg("--aligner-r1")
            .arg(&self.reads)
            .args([
                "--threads",
                threads,
                "--window-mb",
                windows,
                "--mpileup-max-depth",
                cap,
                "--mpileup-annotate",
                "AD,DP",
                "--mpileup-nm-weight",
                "off",
                "--mpileup-indel-realign",
                "off",
            ])
            .env("KIRA_BT_NO_PROGRESS", "1")
            .env_remove("KIRA_SOLID_DUMP_BAM");
        command
    }

    fn solid(
        &self,
        name: &str,
        windows: &str,
        cap: &str,
        bam: Option<&Path>,
        markdup: bool,
    ) -> (Vec<u8>, String) {
        let vcf = self.directory.path().join(name);
        let mut command = self.command(windows, cap);
        command.arg("-o").arg(&vcf);
        if markdup {
            command.arg("--bam-markdup");
        }
        if let Some(bam) = bam {
            command.env("KIRA_SOLID_DUMP_BAM", bam);
        }
        let result = require_success(command.output().unwrap());
        (
            fs::read(vcf).unwrap(),
            String::from_utf8(result.stderr).unwrap(),
        )
    }
}

fn write_read(fastq: &mut BufWriter<File>, name: &str, bases: &[u8]) {
    write_read_with_quality(fastq, name, bases, 'I');
}

fn write_read_with_quality(fastq: &mut BufWriter<File>, name: &str, bases: &[u8], quality: char) {
    let sequence = std::str::from_utf8(bases).unwrap();
    let quality = quality.to_string().repeat(bases.len());
    writeln!(fastq, "@{name}\n{sequence}\n+\n{quality}").unwrap();
}

fn require_success(output: Output) -> Output {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn depth_and_ad(vcf: &[u8]) -> Vec<(usize, u32, Vec<u32>)> {
    let mut values = Vec::new();
    for line in std::str::from_utf8(vcf).unwrap().lines() {
        if line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        let position: usize = fields[1].parse().unwrap();
        if !SNVS.contains(&(position - 1)) {
            continue;
        }
        let format: Vec<_> = fields[8].split(':').zip(fields[9].split(':')).collect();
        let value = |tag| format.iter().find(|(key, _)| *key == tag).unwrap().1;
        let depth = value("DP").parse().unwrap();
        let mut ad: Vec<_> = value("AD").split(',').map(|n| n.parse().unwrap()).collect();
        if fields[4].ends_with(",<*>") {
            assert_eq!(ad.pop(), Some(0));
        }
        values.push((position, depth, ad));
    }
    values
}

#[test]
fn depth_admission_is_preserved_across_solid_windows() {
    let fixture = Fixture::new();
    let (whole, _) = fixture.solid("whole.vcf", "0", "2", None, false);
    let (windowed, log) = fixture.solid("windowed.vcf", "1", "2", None, false);
    assert!(log.contains("into 2 window(s)"), "{log}");
    assert_eq!(windowed, whole);
    assert_eq!(
        depth_and_ad(&windowed),
        SNVS.map(|pos| (pos + 1, 2, vec![0, 2]))
    );

    let (uncapped, _) = fixture.solid("uncapped.vcf", "0", "0", None, false);
    assert_eq!(
        depth_and_ad(&uncapped),
        SNVS.map(|pos| (pos + 1, 7, vec![5, 2]))
    );
}

#[test]
fn capped_windows_preserve_duplicate_marking_and_tie_order() {
    let fixture = Fixture::new();
    let (whole, _) = fixture.solid("whole-deduplicated.vcf", "0", "2", None, true);
    let (windowed, log) = fixture.solid("windowed-deduplicated.vcf", "1", "2", None, true);
    assert!(log.contains("into 2 window(s)"), "{log}");
    assert_eq!(
        depth_and_ad(&whole),
        SNVS.map(|pos| (pos + 1, 2, vec![0, 2]))
    );
    assert_eq!(windowed, whole);
}

#[test]
fn uncapped_windows_mark_clipped_duplicates_before_splitting_coverage() {
    let fixture = Fixture::with_clipped_duplicate();
    let bam = fixture.directory.path().join("marked.bam");
    let (unmarked, _) = fixture.solid("unmarked.vcf", "0", "0", None, false);
    let (whole, _) = fixture.solid("whole-marked.vcf", "0", "0", Some(&bam), true);
    let (windowed, log) = fixture.solid("windowed-marked.vcf", "1", "0", None, true);
    assert!(log.contains("into 2 window(s)"), "{log}");

    use noodles_sam::alignment::record::cigar::op::Kind;
    let mut reader = noodles_bam::io::Reader::new(File::open(bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut duplicates = Vec::new();
    for record in reader.record_bufs(&header) {
        let record = record.unwrap();
        let name: &[u8] = record.name().unwrap().as_ref();
        if name != b"unclipped" && name != b"clipped" {
            continue;
        }
        let start = usize::from(record.alignment_start().unwrap());
        let first_op = record.cigar().as_ref()[0];
        let clip = if first_op.kind() == Kind::SoftClip {
            first_op.len()
        } else {
            0
        };
        assert_eq!(start - clip, BOUNDARY - 24);
        duplicates.push((start, clip, record.flags().is_duplicate()));
    }
    assert_eq!(
        duplicates,
        [(BOUNDARY - 24, 0, true), (BOUNDARY + 6, 30, false)]
    );
    assert_eq!(depth_and_ad(&unmarked), [(SNVS[0] + 1, 3, vec![0, 3])]);
    assert_eq!(depth_and_ad(&whole), [(SNVS[0] + 1, 2, vec![0, 2])]);
    assert_eq!(windowed, whole);
}

#[test]
#[ignore = "requires bcftools"]
fn uncapped_window_duplicate_depth_matches_bcftools() {
    let fixture = Fixture::with_clipped_duplicate();
    let bam = fixture.directory.path().join("marked.bam");
    fixture.solid("whole-marked.vcf", "0", "0", Some(&bam), true);
    let (windowed, _) = fixture.solid("windowed-marked.vcf", "1", "0", None, true);
    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let oracle = require_success(
        Command::new(bcftools)
            .args([
                "mpileup",
                "-B",
                "-Q",
                "13",
                "-d",
                "0",
                "-a",
                "FORMAT/DP,FORMAT/AD",
                "-Ov",
                "-f",
            ])
            .arg(&fixture.reference)
            .arg(&bam)
            .output()
            .unwrap(),
    );
    let expected = depth_and_ad(&oracle.stdout);
    assert!(expected.contains(&(SNVS[0] + 1, 2, vec![0, 2])));
    let actual = depth_and_ad(&windowed);
    assert_eq!(actual, [(SNVS[0] + 1, 2, vec![0, 2])]);
    assert!(actual.iter().all(|site| expected.contains(site)));
}

#[test]
fn capped_windows_preserve_deletion_anchored_at_last_base_and_flanking_snvs() {
    let fixture = Fixture::with_boundary_deletion();
    let (whole, _) = fixture.solid("whole.vcf", "0", "12", None, false);
    let (windowed, log) = fixture.solid("windowed.vcf", "1", "12", None, false);
    assert!(log.contains("into 2 window(s)"), "{log}");
    let variants: Vec<_> = std::str::from_utf8(&whole)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            let sample: Vec<_> = fields[8].split(':').zip(fields[9].split(':')).collect();
            let value = |tag| sample.iter().find(|(name, _)| *name == tag).unwrap().1;
            (fields[1], fields[3], fields[4], value("DP"), value("AD"))
        })
        .collect();
    assert_eq!(
        variants,
        [
            ("999966", "A", "C", "13", "9,4"),
            ("1000000", "TGCC", "T", "5", "1,4"),
            ("1000039", "G", "A", "12", "8,4"),
        ]
    );
    assert_eq!(windowed, whole);
}

#[test]
fn independent_ranges_emit_the_boundary_deletion_once_in_coordinate_order() {
    let fixture = Fixture::with_boundary_deletion();
    let (whole, _) = fixture.solid("whole.vcf", "0", "12", None, false);
    let dir = fixture.directory.path();
    let jobs = dir.join("jobs");
    require_success(
        fixture
            .command("1", "12")
            .arg("--export-jobs")
            .arg(&jobs)
            .output()
            .unwrap(),
    );
    for (job, expected_positions) in [(1, vec![BOUNDARY + 39]), (0, vec![BOUNDARY - 34, BOUNDARY])]
    {
        require_success(
            Command::new(env!("CARGO_BIN_EXE_kira-bt"))
                .args(["solid-jobs", "run", "--jobs"])
                .arg(&jobs)
                .arg("--reference")
                .arg(&fixture.reference)
                .arg("--job")
                .arg(job.to_string())
                .output()
                .unwrap(),
        );
        let part = fs::read_to_string(jobs.join(format!("results/{job:08}.vcf"))).unwrap();
        let positions: Vec<usize> = part
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(positions, expected_positions);
    }
    let merged = dir.join("merged.vcf");
    require_success(
        Command::new(env!("CARGO_BIN_EXE_kira-bt"))
            .args(["solid-jobs", "collect", "--jobs"])
            .arg(&jobs)
            .arg("--output")
            .arg(&merged)
            .output()
            .unwrap(),
    );
    assert_eq!(fs::read(merged).unwrap(), whole);
}

#[test]
#[ignore = "requires bcftools"]
fn cross_window_depth_and_allele_depth_match_bcftools() {
    let fixture = Fixture::new();
    let bam = fixture.directory.path().join("aligned.bam");
    fixture.solid("whole.vcf", "0", "2", Some(&bam), false);
    let (windowed, log) = fixture.solid("windowed.vcf", "1", "2", None, false);
    assert!(log.contains("into 2 window(s)"), "{log}");

    let bcftools = std::env::var_os("BCFTOOLS").unwrap_or_else(|| "bcftools".into());
    let oracle = require_success(
        Command::new(bcftools)
            .args([
                "mpileup",
                "-B",
                "-Q",
                "13",
                "-d",
                "2",
                "-a",
                "FORMAT/DP,FORMAT/AD",
                "-Ov",
                "-f",
            ])
            .arg(&fixture.reference)
            .arg(&bam)
            .output()
            .unwrap(),
    );
    let expected = depth_and_ad(&oracle.stdout);
    assert_eq!(expected.len(), SNVS.len());
    assert_eq!(depth_and_ad(&windowed), expected);
}

#[test]
fn called_vcf_is_invariant_to_windows_batch_size_and_threads() {
    let fixture = Fixture::with_boundary_deletion();
    for markdup in [false, true] {
        for cap in ["0", "12"] {
            let mut baseline = None;
            for (window, batch, threads) in
                [("0", "1000000", "1"), ("1", "300", "2"), ("2", "1500", "1")]
            {
                let path = fixture
                    .directory
                    .path()
                    .join(format!("calls-{markdup}-{cap}-{window}.vcf"));
                let mut adjusted = fixture.command_threads(window, cap, threads);
                adjusted
                    .args(["--call", "--aligner-batch", batch, "-o"])
                    .arg(&path);
                if markdup {
                    adjusted.arg("--bam-markdup");
                }
                require_success(adjusted.output().unwrap());
                let vcf = fs::read_to_string(path).unwrap();
                assert!(
                    vcf.lines()
                        .any(|line| !line.starts_with('#') && line.contains("GT")),
                    "{vcf}"
                );
                if let Some(expected) = &baseline {
                    assert_eq!(
                        expected, &vcf,
                        "window={window} markdup={markdup} cap={cap}"
                    );
                } else {
                    baseline = Some(vcf);
                }
            }
        }
    }
}

#[test]
#[ignore = "requires samtools"]
fn exported_bam_survives_independent_md_and_cram_checks() {
    let fixture = Fixture::with_boundary_deletion();
    let bam = fixture.directory.path().join("dump.bam");
    let cram = fixture.directory.path().join("roundtrip.cram");
    let vcf = fixture.directory.path().join("dump.vcf");
    let samtools = std::env::var_os("SAMTOOLS").unwrap_or_else(|| "samtools".into());
    require_success(
        fixture
            .command("0", "0")
            .arg("-o")
            .arg(vcf)
            .args(["--aligner-rg", "@RG\\tID:lane1\\tSM:sample"])
            .env("KIRA_SOLID_DUMP_BAM", &bam)
            .output()
            .unwrap(),
    );
    require_success(
        Command::new(&samtools)
            .arg("quickcheck")
            .arg(&bam)
            .output()
            .unwrap(),
    );
    let original = require_success(
        Command::new(&samtools)
            .args(["view", "-h"])
            .arg(&bam)
            .output()
            .unwrap(),
    );
    let text = String::from_utf8(original.stdout).unwrap();
    assert!(text.contains("SO:coordinate"));
    for (program, version) in [
        ("kira-ls-aligner", kira_ls_aligner::VERSION),
        ("kira-bt", env!("CARGO_PKG_VERSION")),
    ] {
        let id = format!("ID:{program}");
        let pg = text
            .lines()
            .find(|line| line.starts_with("@PG\t") && line.split('\t').any(|field| field == id))
            .unwrap();
        let vn = format!("VN:{version}");
        assert!(pg.split('\t').any(|field| field == vn), "{pg}");
        if program == "kira-bt" {
            assert!(pg.split('\t').any(|field| field == "PP:kira-ls-aligner"));
        }
    }
    let rows = |s: &str| {
        s.lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| {
                let mut fields = line.split('\t').take(11).collect::<Vec<_>>();
                for name in ["RG:Z:lane1", "NM:i:", "MD:Z:"] {
                    fields.push(
                        line.split('\t')
                            .skip(11)
                            .find(|x| x.starts_with(name))
                            .expect("missing tag"),
                    );
                }
                fields.join("\t")
            })
            .collect::<Vec<_>>()
    };
    let expected = rows(&text);
    assert!(!expected.is_empty());
    let recalculated = require_success(
        Command::new(&samtools)
            .arg("calmd")
            .arg(&bam)
            .arg(&fixture.reference)
            .output()
            .unwrap(),
    );
    assert_eq!(
        rows(std::str::from_utf8(&recalculated.stdout).unwrap()),
        expected
    );
    require_success(
        Command::new(&samtools)
            .args(["view", "-C", "-T"])
            .arg(&fixture.reference)
            .arg("-o")
            .arg(&cram)
            .arg(&bam)
            .output()
            .unwrap(),
    );
    let decoded = require_success(
        Command::new(&samtools)
            .args(["view", "-T"])
            .arg(&fixture.reference)
            .arg(cram)
            .output()
            .unwrap(),
    );
    assert_eq!(
        rows(std::str::from_utf8(&decoded.stdout).unwrap()),
        expected
    );
}

#[test]
fn report_identifies_reference_and_captured_settings() {
    let f = Fixture::new();
    let report = f.directory.path().join("settings.json");
    let output = f.directory.path().join("out.vcf");
    let mut cmd = f.command("1", "0");
    cmd.args(["-g", "1"])
        .arg("--aligner-report")
        .arg(&report)
        .arg("-o")
        .arg(output)
        .env("KIRA_K_HITS", "7");
    require_success(cmd.output().unwrap());
    let data: serde_json::Value = serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
    assert_eq!(data["settings"]["algorithm"], kira_ls_aligner::VERSION);
    assert_eq!(data["settings"]["kira_bt"], env!("CARGO_PKG_VERSION"));
    assert_eq!(data["settings"]["knobs"]["KIRA_K_HITS"], "7");
    assert_eq!(data["settings"]["pileup"]["variants_only"], true);
    assert_eq!(data["settings"]["pileup"]["emit_reference"], true);
    assert_eq!(data["settings"]["pileup"]["min_alt_reads"], 2);
    assert_eq!(data["settings"]["long"], serde_json::Value::Null);
    assert_eq!(
        data["settings"]["contigs"][0]["sha256"]
            .as_str()
            .unwrap()
            .len(),
        64
    );
    assert!(
        data["settings"]["pipeline"]
            .as_str()
            .unwrap()
            .contains("seed_occ_cap=7 ")
    );
    assert!(!cmd.output().unwrap().status.success());
}

#[test]
fn solid_gvcf_excludes_the_entire_deletion_and_preserves_shallow_sites() {
    let fixture = Fixture::with_boundary_deletion();
    let run = |window| {
        require_success(
            fixture
                .command(window, "12")
                .args(["-g", "10"])
                .output()
                .unwrap(),
        )
        .stdout
    };
    let bytes = run("0");
    assert_eq!(bytes, run("1"));
    let vcf = std::str::from_utf8(&bytes).unwrap();
    let mut deletion = false;
    let mut shallow = false;
    let mut blocks = 0;
    for line in vcf.lines().filter(|s| !s.starts_with('#')) {
        let cols: Vec<_> = line.split('\t').collect();
        let pos: usize = cols[1].parse().unwrap();
        if cols[4] == "T" && cols[3] == "TGCC" && pos == BOUNDARY {
            deletion = true;
            continue;
        }
        let end = cols[7]
            .split(';')
            .find_map(|v| v.strip_prefix("END="))
            .map(|v| v.parse().unwrap())
            .unwrap_or(pos);
        assert!(end < BOUNDARY || pos > BOUNDARY + 3, "{line}");
        if cols[4] == "<NON_REF>" {
            blocks += 1;
        } else if cols[4] == "." {
            shallow |= cols[7].contains("MIN_DP=") && cols[8].contains("AD");
        }
    }
    assert!(deletion && shallow && blocks > 0, "{vcf}");
}

#[test]
fn solid_gvcf_preserves_variant_filters_and_sample_fields() {
    let fixture = Fixture::with_reads(|fastq, sequence| {
        for (start, n, alt) in [
            (BOUNDARY - 365, 1, 1),
            (BOUNDARY - 185, 20, 3),
            (BOUNDARY + 40, 12, 10),
        ] {
            for i in 0..n {
                let mut read = sequence[start + i..start + i + 150].to_vec();
                if i < alt {
                    let base = &mut read[80 - i];
                    *base = if *base == b'A' { b'C' } else { b'A' };
                }
                write_read(fastq, &format!("r{start}_{i}"), &read);
            }
        }
    });
    for mode in [&[][..], &["--call"], &["--call", "--legacy-call"]] {
        let run = |extra: &[&str]| {
            let output = require_success(
                fixture
                    .command("0", "0")
                    .args(mode)
                    .args(extra)
                    .output()
                    .unwrap(),
            );
            let text = String::from_utf8(output.stdout).unwrap();
            if !extra.is_empty() {
                assert!(text.contains("\t<NON_REF>\t"), "{text}");
            }
            text.lines()
                .filter(|line| {
                    !line.starts_with('#')
                        && !matches!(line.split('\t').nth(4), Some("." | "<NON_REF>" | "<*>"))
                })
                .map(str::to_owned)
                .collect::<Vec<_>>()
        };
        let plain = run(&[]);
        assert!(
            plain.iter().any(|line| line.contains("\t1000121\t")),
            "{plain:?}"
        );
        if mode != ["--call"] {
            assert_eq!(plain.len(), 1, "{mode:?}: {plain:?}");
        }
        assert_eq!(plain, run(&["-g", "1"]), "{mode:?}");
    }
}

#[test]
fn solid_preserves_inputs_and_stages_output_before_replacing_indexes() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let original = fs::read(&fixture.reads).unwrap();
    let alias = dir.join("alias");
    fs::hard_link(&fixture.reads, &alias).unwrap();
    for path in [&fixture.reads, &alias, &fixture.reference] {
        let run = fixture
            .command("0", "0")
            .arg("-o")
            .arg(path)
            .output()
            .unwrap();
        assert!(!run.status.success());
        assert_eq!(fs::read(&fixture.reads).unwrap(), original);
    }
    #[cfg(unix)]
    {
        let link = dir.join("sym");
        std::os::unix::fs::symlink(&fixture.reference, &link).unwrap();
        assert!(
            !fixture
                .command("0", "0")
                .arg("-o")
                .arg(&link)
                .output()
                .unwrap()
                .status
                .success()
        );
    }
    let output = dir.join("calls.vcf.gz");
    let csi = dir.join("calls.vcf.gz.csi");
    let tbi = dir.join("calls.vcf.gz.tbi");
    let run = |extra: &[&str]| {
        fixture
            .command("0", "0")
            .arg("-o")
            .arg(&output)
            .args(extra)
            .output()
            .unwrap()
    };
    require_success(run(&["-Oz", "-Wcsi"]));
    let previous = fs::read(&output).unwrap();
    let index = fs::read(&csi).unwrap();
    assert!(!index.is_empty());
    fs::create_dir(&tbi).unwrap();
    assert!(!run(&["-Oz", "-Wtbi"]).status.success());
    assert_eq!(fs::read(&output).unwrap(), previous);
    assert_eq!(fs::read(&csi).unwrap(), index);
    fs::remove_dir(&tbi).unwrap();
    require_success(run(&["-Oz", "-Wtbi"]));
    assert!(!csi.exists() && tbi.is_file());
    require_success(run(&["-Ov"]));
    assert!(!csi.exists() && !tbi.exists());
    assert!(
        fs::read_to_string(&output)
            .unwrap()
            .starts_with("##fileformat")
    );
}

#[test]
fn solid_keeps_calibration_input_separate_and_embeds_profile_in_jobs() {
    let fixture = Fixture::new();
    let dir = fixture.directory.path();
    let calibration = dir.join("identity.tsv");
    let mut profile = String::from("# kira-mapq-calibration v1\n");
    for q in 0..255 {
        profile.push_str(&format!("{q}\t{q}\n"));
    }
    fs::write(&calibration, &profile).unwrap();
    let mut cmd = fixture.command("0", "0");
    let output = cmd
        .arg("--aligner-mapq-calibration")
        .arg(&calibration)
        .arg("-o")
        .arg(&calibration)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("must be separate"));
    assert_eq!(fs::read_to_string(&calibration).unwrap(), profile);
    let jobs = dir.join("jobs");
    require_success(
        fixture
            .command("1", "12")
            .arg("--aligner-mapq-calibration")
            .arg(&calibration)
            .arg("--export-jobs")
            .arg(&jobs)
            .output()
            .unwrap(),
    );
    let manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(jobs.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["settings"]["aligner_mapq_calibration"], profile);
    assert!(manifest["settings"].get("aligner_mapq_file").is_none());
}
