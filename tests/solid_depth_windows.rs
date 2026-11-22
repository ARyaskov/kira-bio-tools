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

        let mut donor = sequence.clone();
        for pos in SNVS {
            donor[pos] = if sequence[pos] == b'A' { b'C' } else { b'A' };
        }

        let mut fastq = BufWriter::new(File::create(&reads).unwrap());
        for (name, start, count, has_alternate) in [
            ("early", BOUNDARY - 175, 2, false),
            ("bridge", BOUNDARY - 100, 6, true),
            ("late", BOUNDARY - 30, 1, true),
            ("next-window", BOUNDARY + 80, 1, false),
        ] {
            let quality = "I".repeat(150);
            for i in 0..count {
                let bases = if has_alternate && i == 0 {
                    &donor
                } else {
                    &sequence
                };
                let read = std::str::from_utf8(&bases[start..start + 150]).unwrap();
                writeln!(fastq, "@{name}{i}\n{read}\n+\n{quality}").unwrap();
            }
        }
        fastq.flush().unwrap();
        Self {
            directory,
            reference,
            reads,
        }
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
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
        command
            .args(["solid", "--aligner-ref"])
            .arg(&self.reference)
            .arg("--aligner-r1")
            .arg(&self.reads)
            .args([
                "--threads",
                "1",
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
                "-o",
            ])
            .arg(&vcf)
            .env("KIRA_BT_NO_PROGRESS", "1")
            .env_remove("KIRA_SOLID_DUMP_BAM");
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
