use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::net::SocketAddr;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Subcommand};
use noodles_sam as sam;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use tempfile::NamedTempFile;

use super::mpileup::TextOutput;
use super::solid_report::{OutputStats, Report};
use crate::cli::args::{SiteCounts, SolidArgs};
use crate::threads;

use super::solid::{PileupRange, build_call_config, run_exported_contig, write_exported_pileup};
use super::solid_output::SolidOutput;
use super::solid_windows::SpilledWindow;

#[path = "solid_job_bcf.rs"]
mod binary;

#[path = "solid_alignment_jobs.rs"]
mod alignment;

#[path = "solid_jobs_server.rs"]
mod server;

#[path = "solid_job_timing.rs"]
mod timing;

const MANIFEST_NAME: &str = "manifest.json";
const HEADER_NAME: &str = "header.sam";
const PLOIDY_NAME: &str = "ploidy.txt";
const RESULTS_NAME: &str = "results";
const FORMAT_VERSION: u32 = 2;
const BROWSER_MAX_PILEUP_BYTES: usize = 1 << 20;
const BROWSER_MAX_CONTEXT_RECORDS: u64 = 100_000;

#[derive(Debug, Args)]
pub struct SolidJobsArgs {
    #[command(subcommand)]
    command: SolidJobsCommand,
}

#[derive(Debug, Subcommand)]
enum SolidJobsCommand {
    #[command(
        about = "Calibrate paired alignment and prepare FASTQ shards for workers",
        long_about = "Calibrate paired-end alignment and publish FASTQ shards as they become ready. Start solid-jobs serve when alignment.json appears.",
        mut_arg("output", |arg| arg.required_unless_present(clap::builder::Resettable::Reset).default_value("calls.vcf").hide(true))
    )]
    Prepare {
        #[arg(long)]
        jobs: PathBuf,
        #[arg(long, default_value = "1024")]
        batches_per_job: std::num::NonZeroUsize,
        #[command(flatten)]
        settings: Box<SolidArgs>,
    },
    #[command(about = "Align one paired FASTQ shard with the calibrated insert model")]
    Align {
        #[arg(long)]
        job: usize,
        #[command(flatten)]
        worker: AlignmentWorkerArgs,
    },
    #[command(hide = true)]
    CheckAlignment(AlignmentWorkerArgs),
    #[command(
        about = "Align multiple shards with one loaded reference index",
        long_about = "Read one alignment job ID per line on stdin until EOF. On stdout, write ready when the index has loaded and done ID or error ID for each job. Diagnostics are written to stderr."
    )]
    AlignSession(AlignmentWorkerArgs),
    #[command(about = "Merge completed alignment shards into distributed pileup jobs")]
    Windows {
        #[arg(long)]
        jobs: PathBuf,
    },
    #[command(about = "Run one worker's assigned coordinate jobs")]
    Run {
        #[arg(long)]
        jobs: PathBuf,
        #[arg(long)]
        reference: PathBuf,
        #[arg(long, default_value_t = 0)]
        worker_index: usize,
        #[arg(long, default_value_t = 1)]
        workers: usize,
        #[arg(long, conflicts_with_all = ["worker_index", "workers"])]
        job: Option<usize>,
    },
    #[command(about = "Run coordinate job IDs from stdin with one verified reference")]
    RunSession {
        #[arg(long)]
        jobs: PathBuf,
        #[arg(long)]
        reference: PathBuf,
    },
    #[command(about = "Collect all completed coordinate jobs into one VCF")]
    Collect {
        #[arg(long)]
        jobs: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
    },
    #[command(about = "Serve exported SOLID jobs and assemble uploaded VCF results")]
    Serve {
        #[arg(long)]
        jobs: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        #[arg(long, default_value = "127.0.0.1:8080")]
        listen: SocketAddr,
        #[arg(long, default_value_t = 2)]
        workers: usize,
        #[arg(long, env = "KIRA_SOLID_SERVER_TOKEN", hide_env_values = true)]
        token: String,
        #[arg(
            long,
            help = "Use fixed worker slots for alignment shards and pileup ranges"
        )]
        static_alignment: bool,
        #[arg(
            long,
            default_value_t = 60,
            value_parser = clap::value_parser!(u64).range(3..=86400),
            help = "Reassign an alignment shard or pileup range after this many seconds without renewal"
        )]
        alignment_lease_seconds: u64,
        #[arg(
            long,
            value_parser = clap::value_parser!(u8).range(0..=100),
            help = "Percentage of pileup ranges independently checked by at least two of three workers (new batches default to 0; restarts inherit the saved setting)"
        )]
        verify_percent: Option<u8>,
        #[arg(
            long,
            help = "Advertise this public HTTPS origin to clients on the local IPv4 network"
        )]
        advertise_lan: Option<String>,
        #[arg(long, help = "Serve the browser worker assets from this directory")]
        web_root: Option<PathBuf>,
        #[arg(
            long,
            requires = "web_root",
            help = "Explicitly public file for browser checksum tasks"
        )]
        web_input: Option<PathBuf>,
        #[arg(
            long,
            requires_all = ["web_root", "web_reference"],
            conflicts_with_all = ["web_input", "static_alignment"],
            help = "Reserve this explicitly public exported SOLID window (zero-based) for the browser"
        )]
        web_window: Option<usize>,
        #[arg(
            long,
            requires = "web_window",
            help = "Reference FASTA used for the explicitly public browser SOLID window"
        )]
        web_reference: Option<PathBuf>,
    },
}

#[derive(Debug, Args)]
struct AlignmentWorkerArgs {
    #[arg(long)]
    jobs: PathBuf,
    #[arg(long)]
    reference: PathBuf,
    #[arg(long)]
    index: Option<PathBuf>,
    #[arg(long, env = "KIRA_SOLID_ALIGN_THREADS")]
    threads: Option<std::num::NonZeroUsize>,
}

#[derive(Debug, Serialize, Deserialize)]
struct Manifest {
    version: u32,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    binary_results: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    kira_bt_version: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    parameters_sha256: Option<String>,
    reference_sha256: String,
    reference_fai_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    header_sha256: Option<String>,
    settings: SolidArgs,
    sample: String,
    mean_read_len: Option<usize>,
    has_ploidy_file: bool,
    #[serde(default, skip_serializing_if = "PloidyInput::is_legacy")]
    ploidy: PloidyInput,
    #[serde(skip_serializing_if = "Option::is_none")]
    alignment_manifest_sha256: Option<String>,
    jobs: Vec<ContigJob>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
struct Preflight {
    kira_bt_version: String,
    reference_sha256: String,
    reference_fai_sha256: Option<String>,
    index_sha256: Option<String>,
    ploidy_sha256: Option<String>,
    parameters_sha256: String,
}

fn parameters_digest(manifest: &serde_json::Value, alignment: bool) -> Result<String> {
    let fields: BTreeMap<_, _> = manifest
        .as_object()
        .context("invalid SOLID manifest")?
        .iter()
        .filter(|(key, _)| {
            key.as_str() != "parameters_sha256"
                && !(alignment && matches!(key.as_str(), "sealed" | "jobs"))
        })
        .collect();
    hex_digest(&Sha256::digest(serde_json::to_vec(&fields)?))
}

fn stamp_parameters(manifest: &impl Serialize, alignment: bool) -> Result<String> {
    let mut manifest: serde_json::Value = serde_json::from_slice(&serde_json::to_vec(manifest)?)?;
    manifest.sort_all_objects();
    parameters_digest(&manifest, alignment)
}

fn read_attested_manifest<T: serde::de::DeserializeOwned>(
    reader: impl Read,
    alignment: bool,
) -> Result<(T, Option<Preflight>)> {
    let mut manifest: serde_json::Value = serde_json::from_reader(reader)?;
    manifest.sort_all_objects();
    let preflight = match (
        manifest.get("kira_bt_version"),
        manifest.get("parameters_sha256"),
    ) {
        (None, None) => None,
        (Some(version), Some(parameters)) => {
            let required = |value: &serde_json::Value| -> Result<String> {
                Ok(value
                    .as_str()
                    .context("invalid SOLID preflight metadata")?
                    .to_owned())
            };
            let optional = |value: &serde_json::Value| {
                if value.is_null() {
                    Ok(None)
                } else {
                    required(value).map(Some)
                }
            };
            let preflight = Preflight {
                kira_bt_version: required(version)?,
                reference_sha256: required(&manifest["reference_sha256"])?,
                reference_fai_sha256: optional(&manifest["reference_fai_sha256"])?,
                index_sha256: optional(&manifest["index_sha256"])?,
                ploidy_sha256: if alignment {
                    None
                } else {
                    optional(&manifest["ploidy"]["sha256"])?
                },
                parameters_sha256: required(parameters)?,
            };
            let digests = [
                Some(preflight.reference_sha256.as_str()),
                preflight.reference_fai_sha256.as_deref(),
                preflight.index_sha256.as_deref(),
                preflight.ploidy_sha256.as_deref(),
                Some(preflight.parameters_sha256.as_str()),
            ];
            ensure!(
                digests.into_iter().flatten().all(|digest| {
                    digest.len() == 64
                        && digest
                            .bytes()
                            .all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f'))
                }) && !preflight.kira_bt_version.is_empty()
                    && preflight
                        .kira_bt_version
                        .bytes()
                        .all(|byte| byte.is_ascii_graphic()),
                "invalid SOLID preflight metadata"
            );
            ensure!(
                parameters_digest(&manifest, alignment)? == preflight.parameters_sha256,
                "SOLID job parameters SHA-256 mismatch"
            );
            Some(preflight)
        }
        _ => bail!("incomplete SOLID preflight metadata"),
    };
    Ok((serde_json::from_value(manifest)?, preflight))
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum PloidyInput {
    #[default]
    #[serde(skip)]
    Legacy,
    Absent,
    Sha256(String),
}

impl PloidyInput {
    fn validate_alignment_id(&self, id: Option<&str>) -> Result<()> {
        let valid = match id {
            None => self.is_legacy(),
            Some(id) => {
                !self.is_legacy() && id.len() == 32 && id.bytes().all(|b| b.is_ascii_hexdigit())
            }
        };
        ensure!(
            valid,
            "incomplete or invalid SOLID alignment source metadata"
        );
        Ok(())
    }

    fn is_legacy(&self) -> bool {
        matches!(self, Self::Legacy)
    }

    fn copy(source: Option<&Path>, root: &Path) -> Result<Self> {
        let input = if let Some(source) = source {
            let path = root.join(PLOIDY_NAME);
            fs::copy(source, &path).context("copy SOLID ploidy file")?;
            Self::Sha256(fingerprint_file(File::open(&path)?)?)
        } else {
            Self::Absent
        };
        Ok(input)
    }

    fn validate(&self, root: &Path) -> Result<()> {
        let path = root.join(PLOIDY_NAME);
        match self {
            Self::Legacy => {}
            Self::Absent => match fs::symlink_metadata(&path) {
                Ok(_) => bail!("unexpected SOLID ploidy file {}", path.display()),
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => {
                    return Err(error)
                        .with_context(|| format!("check SOLID ploidy file {}", path.display()));
                }
            },
            Self::Sha256(expected) => {
                let file = File::open(&path)
                    .with_context(|| format!("open SOLID ploidy file {}", path.display()))?;
                ensure!(
                    fingerprint_file(file)? == *expected,
                    "SOLID ploidy file SHA-256 mismatch: {}",
                    path.display()
                );
            }
        }
        Ok(())
    }
}

#[derive(Debug, Serialize, Deserialize)]
struct ContigJob {
    ref_id: Option<usize>,
    #[serde(default)]
    range: Option<(u64, u64)>,
    #[serde(default)]
    read_starts: Option<(u64, u64)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    estimated_read_records: Option<u64>,
    windows: Vec<WindowFile>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
struct WindowFile {
    index: u32,
    records: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    sha256: Option<String>,
}

pub fn cmd_solid_jobs(args: SolidJobsArgs) -> Result<()> {
    match args.command {
        SolidJobsCommand::Prepare {
            jobs,
            batches_per_job,
            settings,
        } => alignment::prepare(&jobs, batches_per_job, *settings),
        SolidJobsCommand::Align { job, worker } => alignment::align(
            &worker.jobs,
            job,
            &worker.reference,
            worker.index.as_deref(),
            worker.threads,
        ),
        SolidJobsCommand::CheckAlignment(worker) => {
            alignment::check_inputs(&worker.jobs, &worker.reference, worker.index.as_deref())
        }
        SolidJobsCommand::AlignSession(worker) => alignment::align_session(
            &worker.jobs,
            &worker.reference,
            worker.index.as_deref(),
            worker.threads,
        ),
        SolidJobsCommand::Windows { jobs } => {
            alignment::collect_windows(&jobs, &jobs.join("pileup"))
        }
        SolidJobsCommand::Run {
            jobs,
            reference,
            worker_index,
            workers,
            job,
        } => run_worker(&jobs, &reference, worker_index, workers, job),
        SolidJobsCommand::RunSession { jobs, reference } => {
            let mut worker = PileupWorker::open(&jobs, &reference)?;
            session("pileup", |task| worker.run(0, task))
        }
        SolidJobsCommand::Collect { jobs, output } => collect(&jobs, &output),
        SolidJobsCommand::Serve {
            jobs,
            output,
            listen,
            workers,
            token,
            static_alignment,
            alignment_lease_seconds,
            verify_percent,
            advertise_lan,
            web_root,
            web_input,
            web_window,
            web_reference,
        } => server::serve(
            jobs,
            output,
            listen,
            workers,
            token,
            static_alignment,
            alignment_lease_seconds,
            verify_percent,
            advertise_lan.as_deref(),
            match (web_root, web_input, web_window.zip(web_reference)) {
                (Some(site), Some(input), None) => {
                    Some(server::BrowserOptions::Checksums { site, input })
                }
                (Some(site), None, Some((task, reference))) => {
                    Some(server::BrowserOptions::Window {
                        site,
                        task,
                        reference,
                    })
                }
                (None, None, None) => None,
                _ => bail!(
                    "--web-root requires either --web-input or --web-window with --web-reference"
                ),
            },
        ),
    }
}

fn window_path(root: &Path, marked: bool, ref_id: usize, index: u32) -> PathBuf {
    let directory = if marked {
        root.join("coordinate")
    } else {
        root.to_path_buf()
    };
    directory.join(format!("w_{ref_id}_{index}.bam"))
}

fn result_path(root: &Path, task: usize) -> PathBuf {
    let bcf = root.join(RESULTS_NAME).join(format!("{task:08}.bcf"));
    if bcf.is_file() {
        bcf
    } else {
        bcf.with_extension("vcf")
    }
}

pub(super) fn export_jobs(
    root: &Path,
    args: &SolidArgs,
    sam_header_bytes: &[u8],
    sample: &str,
    windows: &[SpilledWindow],
    mean_read_len: Option<usize>,
    alignment_manifest_sha256: Option<String>,
) -> Result<()> {
    let reference_sha256 = fingerprint(&args.aligner_ref)?;
    let reference_fai_sha256 = fingerprint_fai(&args.aligner_ref)?;
    let mut settings = args.clone();
    settings.collect_metrics |= args.aligner_report.is_some();
    settings.aligner_r1.clear();
    settings.aligner_r2 = None;
    settings.aligner_index = None;
    settings.aligner_ref.clear();
    settings.output.clear();
    settings.window_tmpdir = None;
    settings.export_jobs = None;
    let ploidy_file = settings.call_ploidy_file.take().filter(|_| settings.call);
    let ploidy = PloidyInput::copy(ploidy_file.as_deref(), root)?;

    let header = super::solid::parse_header(sam_header_bytes)?;
    let mut jobs = Vec::new();
    for group in windows.chunk_by(|a, b| a.id.0 == b.id.0) {
        let ref_id = group[0].id.0;
        let mut files = Vec::with_capacity(group.len());
        for window in group {
            let expected = window_path(root, settings.bam_markdup, ref_id, window.id.1);
            ensure!(
                window.path == expected,
                "unexpected spill path {}",
                window.path.display()
            );
            files.push(WindowFile {
                index: window.id.1,
                records: window.records,
                sha256: Some(fingerprint_file(File::open(&expected)?)?),
            });
        }
        let length = usize::from(
            header
                .reference_sequences()
                .get_index(ref_id)
                .context("unknown reference in exported windows")?
                .1
                .length(),
        ) as u64;
        jobs.extend(coordinate_jobs(group, &files, length)?);
    }
    if jobs.is_empty() {
        jobs.push(ContigJob {
            ref_id: None,
            range: None,
            read_starts: None,
            estimated_read_records: None,
            windows: Vec::new(),
        });
    }
    let mut manifest = Manifest {
        binary_results: matches!(settings.output_type.as_deref(), Some("b" | "u")),
        version: FORMAT_VERSION,
        kira_bt_version: Some(env!("CARGO_PKG_VERSION").to_owned()),
        parameters_sha256: None,
        reference_sha256,
        reference_fai_sha256,
        header_sha256: Some(hex_digest(&Sha256::digest(sam_header_bytes))?),
        settings,
        sample: sample.to_owned(),
        mean_read_len,
        has_ploidy_file: ploidy_file.is_some(),
        ploidy,
        alignment_manifest_sha256,
        jobs,
    };
    manifest.parameters_sha256 = Some(stamp_parameters(&manifest, false)?);
    fs::write(root.join(HEADER_NAME), sam_header_bytes).context("write exported SAM header")?;
    fs::create_dir(root.join(RESULTS_NAME)).context("create solid job results directory")?;
    let file = File::create(root.join(MANIFEST_NAME)).context("create solid job manifest")?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut writer, &manifest).context("write solid job manifest")?;
    writer.flush().context("flush solid job manifest")
}

#[path = "../../solid_schedule.rs"]
mod scheduling;

fn worker_assignments(jobs: &[ContigJob], workers: usize) -> Vec<usize> {
    let work = jobs
        .iter()
        .map(|job| job.estimated_read_records.unwrap_or(0))
        .collect::<Vec<_>>();
    scheduling::assign_workers(&work, workers)
}

fn worker_tasks(jobs: &[ContigJob], worker_index: usize, workers: usize) -> Vec<usize> {
    worker_assignments(jobs, workers)
        .into_iter()
        .enumerate()
        .filter_map(|(task, worker)| (worker == worker_index).then_some(task))
        .collect()
}

fn coordinate_jobs(
    group: &[SpilledWindow],
    files: &[WindowFile],
    length: u64,
) -> Result<Vec<ContigJob>> {
    let ref_id = Some(group[0].id.0);
    let width = group[0].window_len() as u64;
    const MAX_JOB_WINDOWS: usize = 8;
    const TARGET_JOB_RECORDS: u64 = 250_000;
    let mut ranges: Vec<PileupRange> = Vec::with_capacity(group.len());
    let mut job_windows = 0;
    let mut job_records = 0u64;
    let mut restart = 1;
    let mut furthest_end = 0u64;
    for (index, window) in group.iter().enumerate() {
        let lo = if index == 0 {
            1
        } else {
            u64::from(window.id.1) * width + 1
        };
        let hi = group
            .get(index + 1)
            .map_or(length, |next| u64::from(next.id.1) * width);
        if lo > furthest_end + 1 {
            restart = lo;
        }
        let left = restart;
        if index + 1 < group.len() {
            for (start, end) in window.sorted_spans()? {
                if u64::from(start) > furthest_end + 1 {
                    restart = u64::from(start);
                }
                furthest_end = furthest_end.max(u64::from(end));
            }
        }
        let right = hi.max(furthest_end).min(length);
        if let Some(previous) = ranges.last_mut()
            && job_windows < MAX_JOB_WINDOWS
            && job_records.saturating_add(window.records) <= TARGET_JOB_RECORDS
            && (left.saturating_add(width) < lo || previous.starts.1 > hi)
        {
            previous.emit.1 = hi;
            previous.starts.1 = right;
            job_windows += 1;
            job_records += window.records;
        } else {
            job_windows = 1;
            job_records = window.records;
            ranges.push(PileupRange {
                emit: (lo, hi),
                starts: (left, right),
            });
        }
    }
    let mut jobs = Vec::with_capacity(ranges.len());
    let (mut first, mut last) = (0, 0);
    for range in ranges {
        while first < files.len() && (u64::from(files[first].index) + 1) * width < range.starts.0 {
            first += 1;
        }
        while last < files.len() && u64::from(files[last].index) * width < range.starts.1 {
            last += 1;
        }
        jobs.push(ContigJob {
            ref_id,
            range: Some(range.emit),
            read_starts: Some(range.starts),
            estimated_read_records: Some(window_records(&files[first..last])),
            windows: files[first..last].to_vec(),
        });
    }
    Ok(jobs)
}

fn window_records(windows: &[WindowFile]) -> u64 {
    windows
        .iter()
        .fold(0u64, |total, window| total.saturating_add(window.records))
}

fn fingerprint(path: &Path) -> Result<String> {
    let file = File::open(path).with_context(|| format!("open reference {}", path.display()))?;
    fingerprint_file(file).with_context(|| format!("read reference {}", path.display()))
}

fn new_batch_id() -> Result<String> {
    let mut bytes = [0_u8; 16];
    getrandom::fill(&mut bytes)
        .map_err(|error| anyhow::anyhow!("generate SOLID batch ID: {error}"))?;
    Ok(format!("{:032x}", u128::from_be_bytes(bytes)))
}

pub(super) fn fingerprint_fai(reference: &Path) -> Result<Option<String>> {
    let mut path = reference.as_os_str().to_os_string();
    path.push(".fai");
    match File::open(&path) {
        Ok(file) => fingerprint_file(file).map(Some),
        Err(err) if err.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(err) => Err(err.into()),
    }
    .with_context(|| format!("fingerprint reference index {}", Path::new(&path).display()))
}

pub(super) fn fingerprint_file(mut file: File) -> Result<String> {
    let mut hasher = Sha256::new();
    let mut buffer = vec![0; 1 << 20];
    loop {
        let len = file.read(&mut buffer)?;
        if len == 0 {
            return hex_digest(&hasher.finalize());
        }
        hasher.update(&buffer[..len]);
    }
}

pub(super) fn hex_digest(bytes: &[u8]) -> Result<String> {
    let mut digest = String::with_capacity(64);
    for byte in bytes {
        write!(digest, "{byte:02x}")?;
    }
    Ok(digest)
}

fn load_jobs(root: &Path) -> Result<(Manifest, sam::Header, Option<Preflight>)> {
    let manifest_file = File::open(root.join(MANIFEST_NAME)).context("open solid job manifest")?;
    let (manifest, preflight): (Manifest, _) =
        read_attested_manifest(BufReader::new(manifest_file), false)
            .context("read solid job manifest")?;
    ensure!(
        matches!(manifest.version, 1 | FORMAT_VERSION),
        "unsupported solid job format version {}",
        manifest.version
    );
    ensure!(
        manifest.ploidy.is_legacy()
            || manifest.has_ploidy_file == matches!(manifest.ploidy, PloidyInput::Sha256(_)),
        "inconsistent SOLID ploidy file metadata"
    );
    manifest.ploidy.validate(root)?;
    ensure!(
        !manifest.jobs.is_empty(),
        "solid job manifest contains no jobs"
    );
    ensure!(
        manifest.settings.window_mb > 0 && manifest.settings.mpileup_max_depth > 0,
        "solid job manifest must use windowed capped pileup"
    );
    let header_bytes = fs::read(root.join(HEADER_NAME)).context("read exported SAM header")?;
    if let Some(expected) = &manifest.header_sha256 {
        ensure!(
            hex_digest(&Sha256::digest(&header_bytes))? == *expected,
            "SOLID SAM header SHA-256 mismatch"
        );
    }
    let header = sam::io::Reader::new(header_bytes.as_slice())
        .read_header()
        .context("parse exported SAM header")?;
    let width = u64::from(manifest.settings.window_mb.saturating_mul(1_000_000));
    let mut previous = None;
    for job in &manifest.jobs {
        if let Some(ref_id) = job.ref_id {
            let (_, reference) = header
                .reference_sequences()
                .get_index(ref_id)
                .with_context(|| format!("unknown contig ID {ref_id}"))?;
            let length = usize::from(reference.length()) as u64;
            let (lo, hi) = match (manifest.version, job.range, job.read_starts) {
                (1, None, None) => (1, length),
                (FORMAT_VERSION, Some((lo, hi)), Some((left, right))) => {
                    ensure!(
                        0 < left && left <= lo && lo <= hi && hi <= right && right <= length,
                        "invalid solid job coordinate range"
                    );
                    ensure!(
                        (lo - 1).is_multiple_of(width)
                            && (hi == length || hi.is_multiple_of(width)),
                        "solid job range splits an input window"
                    );
                    (lo, hi)
                }
                _ => bail!(
                    "invalid coordinate bounds for solid job format {}",
                    manifest.version
                ),
            };
            let expected_lo = match previous {
                Some((id, end, _)) if id == ref_id => end + 1,
                Some((id, end, len)) => {
                    ensure!(
                        id < ref_id && end == len,
                        "solid jobs must cover contigs in reference order"
                    );
                    1
                }
                None => 1,
            };
            ensure!(lo == expected_lo, "non-contiguous solid job ranges");
            ensure!(!job.windows.is_empty(), "solid contig job has no windows");
            ensure!(
                job.windows
                    .windows(2)
                    .all(|pair| pair[0].index < pair[1].index),
                "solid job windows must follow coordinate order"
            );
            ensure!(
                job.windows
                    .iter()
                    .all(|window| window.records > 0 && u64::from(window.index) * width < length),
                "invalid BAM window for solid contig ID {ref_id}"
            );
            previous = Some((ref_id, hi, length));
        } else {
            ensure!(
                manifest.jobs.len() == 1
                    && job.windows.is_empty()
                    && job.range.is_none()
                    && job.read_starts.is_none(),
                "invalid empty solid job"
            );
        }
    }
    ensure!(
        previous.is_none_or(|(_, end, len)| end == len),
        "incomplete solid job ranges"
    );
    if manifest.version == FORMAT_VERSION {
        for contig in manifest.jobs.chunk_by(|a, b| a.ref_id == b.ref_id) {
            if contig[0].ref_id.is_some() {
                validate_context_windows(contig, width)?;
            }
        }
    }
    Ok((manifest, header, preflight))
}

fn validate_context_windows(jobs: &[ContigJob], width: u64) -> Result<()> {
    let mut owners = Vec::with_capacity(jobs.len());
    for job in jobs {
        let (lo, hi) = job.range.context("missing solid job range")?;
        let before = owners.len();
        owners.extend(
            job.windows
                .iter()
                .filter(|w| (lo..=hi).contains(&(u64::from(w.index) * width + 1))),
        );
        ensure!(owners.len() > before, "missing owned solid BAM window");
    }
    for job in jobs {
        ensure!(
            job.estimated_read_records
                .is_none_or(|records| records == window_records(&job.windows)),
            "invalid solid job work estimate"
        );
        let (left, right) = job.read_starts.context("missing solid job read context")?;
        let first = owners.partition_point(|w| (u64::from(w.index) + 1) * width < left);
        let expected = owners[first..]
            .iter()
            .copied()
            .take_while(|w| u64::from(w.index) * width < right);
        ensure!(
            expected.eq(&job.windows),
            "solid job input windows differ from the declared read context"
        );
    }
    Ok(())
}

fn run_worker(
    root: &Path,
    reference: &Path,
    worker_index: usize,
    workers: usize,
    job: Option<usize>,
) -> Result<()> {
    ensure!(
        worker_index < workers,
        "worker index {worker_index} must be less than worker count {workers}"
    );
    let mut worker = PileupWorker::open(root, reference)?;
    let tasks = match job {
        Some(id) => vec![id],
        None => worker_tasks(&worker.manifest.jobs, worker_index, workers),
    };
    for task in tasks {
        worker.run(worker_index, task)?;
    }
    Ok(())
}

fn session(stage: &str, mut run: impl FnMut(usize) -> Result<()>) -> Result<()> {
    let mut input = io::stdin().lock();
    let mut output = io::stdout().lock();
    writeln!(output, "ready")?;
    output.flush()?;
    let mut line = String::new();
    loop {
        line.clear();
        if input
            .by_ref()
            .take(u64::from(usize::MAX.ilog10()) + 3)
            .read_line(&mut line)?
            == 0
        {
            return Ok(());
        }
        let id = line
            .strip_suffix('\n')
            .map(|id| id.strip_suffix('\r').unwrap_or(id))
            .filter(|id| id.bytes().all(|byte| byte.is_ascii_digit()))
            .and_then(|id| id.parse::<usize>().ok())
            .context("expected a job ID followed by a newline")?;
        match run(id) {
            Ok(()) => writeln!(output, "done {id}")?,
            Err(error) => {
                eprintln!("[KIRA_SOLID] {stage} job {id}: {error:#}");
                writeln!(output, "error {id}")?;
            }
        }
        output.flush()?;
    }
}

#[derive(PartialEq)]
struct FileIdentity {
    len: u64,
    modified: std::time::SystemTime,
    #[cfg(unix)]
    unix: (u64, u64, i64, i64),
    #[cfg(windows)]
    created: std::time::SystemTime,
}

fn identity(path: &Path) -> io::Result<FileIdentity> {
    let meta = path.metadata()?;
    Ok(FileIdentity {
        len: meta.len(),
        modified: meta.modified()?,
        #[cfg(unix)]
        unix: {
            use std::os::unix::fs::MetadataExt;
            (meta.dev(), meta.ino(), meta.ctime(), meta.ctime_nsec())
        },
        #[cfg(windows)]
        created: meta.created()?,
    })
}

#[derive(PartialEq)]
struct ReferenceGuard<'a> {
    path: &'a Path,
    fasta: FileIdentity,
    fai: Option<FileIdentity>,
}

impl<'a> ReferenceGuard<'a> {
    fn new(path: &'a Path) -> Result<Self> {
        let mut index = path.as_os_str().to_owned();
        index.push(".fai");
        let fai = match identity(Path::new(&index)) {
            Ok(meta) => Some(meta),
            Err(e) if e.kind() == io::ErrorKind::NotFound => None,
            Err(e) => return Err(e.into()),
        };
        Ok(Self {
            path,
            fasta: identity(path)?,
            fai,
        })
    }

    fn check(&mut self, verify: impl FnOnce() -> Result<()>) -> Result<()> {
        let next = Self::new(self.path)?;
        if next != *self {
            verify()?;
            ensure!(
                next == Self::new(self.path)?,
                "reference changed during verification"
            );
            *self = next;
        }
        Ok(())
    }
}

struct PileupWorker<'a> {
    root: &'a Path,
    manifest: Manifest,
    header: sam::Header,
    batch: ResultBatch,
    reference: ReferenceGuard<'a>,
}

impl<'a> PileupWorker<'a> {
    fn open(root: &'a Path, reference: &'a Path) -> Result<Self> {
        let (mut manifest, header, _) = load_jobs(root)?;
        let guard = ReferenceGuard::new(reference)?;
        validate_worker_reference(&manifest, reference)?;
        ensure!(
            guard == ReferenceGuard::new(reference)?,
            "reference changed during verification"
        );
        let batch = ResultBatch::load(root)?;
        let args = &mut manifest.settings;
        args.aligner_ref = reference.to_path_buf();
        args.call_ploidy_file = manifest.has_ploidy_file.then(|| root.join(PLOIDY_NAME));
        threads::set_budget(args.threads);
        threads::init_rayon();
        Ok(Self {
            root,
            manifest,
            header,
            batch,
            reference: guard,
        })
    }

    fn check_inputs(&mut self) -> Result<()> {
        let manifest = &self.manifest;
        self.reference
            .check(|| validate_worker_reference(manifest, &manifest.settings.aligner_ref))?;
        manifest.ploidy.validate(self.root)?;
        ensure!(
            self.batch.0 == ResultBatch::load(self.root)?.0,
            "solid job manifest changed during the session"
        );
        Ok(())
    }

    fn run(&mut self, worker_index: usize, task: usize) -> Result<()> {
        self.check_inputs()?;
        let root = self.root;
        let manifest = &self.manifest;
        let mut args = manifest.settings.clone();
        let job = manifest
            .jobs
            .get(task)
            .with_context(|| format!("unknown solid job {task}"))?;
        let path = result_path(root, task);
        if self.batch.valid(task, &path)? {
            eprintln!("[KIRA_SOLID] job {task} already complete");
            return Ok(());
        }
        let started = std::time::Instant::now();
        let windows = exported_windows(root, &args, job)?;
        eprintln!("[KIRA_SOLID] worker {worker_index} running job {task}");
        args.output.clone_from(&path);
        let mut temp = NamedTempFile::new_in(root.join(RESULTS_NAME))
            .context("create temporary solid job result")?;
        let range = job
            .range
            .zip(job.read_starts)
            .map(|(emit, starts)| PileupRange { emit, starts });
        let counts = if manifest.binary_results {
            let mut writer = crate::vcf::sink::StreamingVcfSink::new(
                Some(temp.path()),
                crate::vcf::sink::OutputKind::Bcf(0),
            );
            let counts = run_exported_contig(
                &args,
                &self.header,
                &manifest.sample,
                &windows,
                manifest.mean_read_len,
                range,
                &mut writer,
            )
            .with_context(|| format!("run binary solid job {task}"))?;
            writer.finish()?;
            counts
        } else {
            let mut writer = BufWriter::with_capacity(1 << 20, temp.as_file_mut());
            let counts = run_exported_contig(
                &args,
                &self.header,
                &manifest.sample,
                &windows,
                manifest.mean_read_len,
                range,
                &mut TextOutput(&mut writer),
            )
            .with_context(|| format!("run solid job {task}"))?;
            writer.flush().context("flush solid job VCF")?;
            counts
        };
        if let Some(counts) = counts {
            let mut source = BufReader::new(temp.reopen()?);
            let mut annotated = NamedTempFile::new_in(root.join(RESULTS_NAME))?;
            {
                let mut writer = BufWriter::new(&mut annotated);
                let mut metadata = COUNTS_HEADER.to_vec();
                serde_json::to_writer(&mut metadata, &counts)?;
                metadata.push(b'\n');
                if manifest.binary_results {
                    binary::extend_header(&mut source, &mut writer, metadata.len())?;
                }
                let mut first = Vec::new();
                source.read_until(b'\n', &mut first)?;
                writer.write_all(&first)?;
                writer.write_all(&metadata)?;
                io::copy(&mut source, &mut writer)?;
                writer.flush()?;
            }
            temp = annotated;
        }
        self.check_inputs()?;
        self.batch
            .publish(task, temp, &path)
            .with_context(|| format!("publish solid job {task}"))?;
        timing::record_local(root, task, worker_index, started.elapsed());
        eprintln!("[KIRA_SOLID] completed job {task}");
        Ok(())
    }
}

fn validate_worker_reference(manifest: &Manifest, reference: &Path) -> Result<()> {
    eprintln!("[KIRA_SOLID] verifying reference SHA-256");
    ensure!(
        fingerprint(reference)? == manifest.reference_sha256,
        "reference SHA-256 does not match the reference used for alignment"
    );
    ensure!(
        fingerprint_fai(reference)? == manifest.reference_fai_sha256,
        "reference .fai does not match the .fai used for exported solid jobs"
    );
    Ok(())
}

fn validate_window(path: &Path, window: &WindowFile) -> Result<()> {
    if let Some(expected) = &window.sha256 {
        ensure!(
            fingerprint_file(
                File::open(path).with_context(|| format!("open {}", path.display()))?
            )? == *expected,
            "SOLID BAM window SHA-256 mismatch: {}",
            path.display()
        );
    }
    Ok(())
}

fn exported_windows(root: &Path, args: &SolidArgs, job: &ContigJob) -> Result<Vec<SpilledWindow>> {
    let window_len = args.window_mb.saturating_mul(1_000_000);
    let Some(ref_id) = job.ref_id else {
        return Ok(Vec::new());
    };
    job.windows
        .iter()
        .map(|window| {
            let path = window_path(root, args.bam_markdup, ref_id, window.index);
            validate_window(&path, window)?;
            Ok(SpilledWindow::from_export(
                (ref_id, window.index),
                path,
                window.records,
                window_len,
            ))
        })
        .collect()
}

#[derive(Serialize)]
struct BrowserCallOptions {
    consensus: bool,
    variants_only: bool,
    emit_gq: bool,
    emit_gp: bool,
    hide_pl: bool,
    theta: f64,
    ploidy: u8,
}

struct BrowserPileup(Vec<u8>);

impl Write for BrowserPileup {
    fn write(&mut self, chunk: &[u8]) -> io::Result<usize> {
        let remaining = BROWSER_MAX_PILEUP_BYTES - self.0.len();
        if chunk.len() > remaining {
            return Err(io::Error::other("browser window pileup exceeds 1 MiB"));
        }
        self.0.extend_from_slice(chunk);
        Ok(chunk.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(super) fn prepare_browser_window(
    root: &Path,
    reference: &Path,
    task: usize,
) -> Result<(Vec<u8>, serde_json::Value)> {
    use crate::call::stream::CallMode;

    let (manifest, header, _) = load_jobs(root)?;
    ensure!(
        manifest.settings.call && manifest.settings.mpileup_max_depth > 0,
        "browser windows require --call and positive --mpileup-max-depth"
    );
    let job = manifest
        .jobs
        .get(task)
        .with_context(|| format!("unknown solid job {task}"))?;
    let (emit, starts) = job
        .range
        .zip(job.read_starts)
        .context("browser windows require an exported coordinate range")?;
    ensure!(
        emit.1 - emit.0 < 1_000_000,
        "browser window must span at most 1 Mb"
    );
    let records = job
        .windows
        .iter()
        .try_fold(0u64, |total, window| total.checked_add(window.records))
        .context("browser window context record count overflow")?;
    ensure!(
        records <= BROWSER_MAX_CONTEXT_RECORDS,
        "browser window context exceeds {BROWSER_MAX_CONTEXT_RECORDS} alignment records"
    );
    validate_worker_reference(&manifest, reference)?;
    let mut args = manifest.settings;
    args.aligner_ref = reference.to_path_buf();
    args.output = result_path(root, task);
    args.call_ploidy_file = manifest.has_ploidy_file.then(|| root.join(PLOIDY_NAME));
    let cfg = build_call_config(&args)?.context("browser windows require --call")?;
    let options = serde_json::to_value(BrowserCallOptions {
        consensus: cfg.mode == CallMode::Consensus,
        variants_only: cfg.variants_only,
        emit_gq: cfg.emit_gq,
        emit_gp: cfg.emit_gp,
        hide_pl: cfg.hide_pl,
        theta: cfg.theta,
        ploidy: cfg.ploidy,
    })?;
    let mut pileup = BrowserPileup(Vec::new());
    if !cfg.ploidy_regions.is_empty() {
        let id = job.ref_id.context("missing browser window contig")?;
        let (contig, _) = header
            .reference_sequences()
            .get_index(id)
            .context("unknown browser window contig")?;
        for region in &cfg.ploidy_regions {
            if region.chrom != "*" && region.chrom.as_bytes() != contig.as_slice() {
                continue;
            }
            let beg = emit.0.max(u64::from(region.beg));
            let end = emit.1.min(u64::from(region.end));
            if beg <= end {
                writeln!(pileup, "KIRA_PLOIDY\t{beg}\t{end}\t{}", region.ploidy)?;
            }
        }
    }
    let counts = write_exported_pileup(
        (&args, &cfg),
        &header,
        &manifest.sample,
        &exported_windows(root, &args, job)?,
        manifest.mean_read_len,
        PileupRange { emit, starts },
        &mut pileup,
    )
    .with_context(|| format!("prepare browser window {task}"))?;
    if let Some(counts) = counts {
        let mut temp = NamedTempFile::new_in(root.join(RESULTS_NAME))?;
        serde_json::to_writer(&mut temp, &counts)?;
        temp.persist(browser_counts(root, task))?;
    }
    Ok((pileup.0, options))
}

#[derive(Clone)]
struct ResultBatch(String);

impl ResultBatch {
    fn load(root: &Path) -> Result<Self> {
        let mut identities = vec![
            env!("CARGO_PKG_VERSION").to_owned(),
            fingerprint_file(File::open(root.join(MANIFEST_NAME))?)?,
            fingerprint_file(File::open(root.join(HEADER_NAME))?)?,
        ];
        match File::open(root.join(PLOIDY_NAME)) {
            Ok(file) => identities.push(fingerprint_file(file)?),
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error.into()),
        }
        Ok(Self(hex_digest(&Sha256::digest(identities.join("\n")))?))
    }

    fn valid(&self, task: usize, path: &Path) -> Result<bool> {
        let receipt = path.with_extension("sha256");
        let receipt = match File::open(receipt) {
            Ok(file) => file,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(false),
            Err(error) => return Err(error.into()),
        };
        let mut stamp = String::new();
        if receipt.take(256).read_to_string(&mut stamp).is_err() {
            return Ok(false);
        }
        let prefix = format!("{} {task} ", self.0);
        let Some(expected) = stamp
            .strip_prefix(&prefix)
            .and_then(|s| s.strip_suffix('\n'))
        else {
            return Ok(false);
        };
        match fs::symlink_metadata(path) {
            Ok(meta) if meta.is_file() && meta.len() > 0 => {
                Ok(fingerprint_file(File::open(path)?)? == expected)
            }
            Ok(_) => Ok(false),
            Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(false),
            Err(error) => Err(error.into()),
        }
    }

    fn publish(&self, task: usize, result: NamedTempFile, path: &Path) -> Result<()> {
        let mut receipt = NamedTempFile::new_in(path.parent().unwrap())?;
        let sha256 = fingerprint_file(result.reopen()?)?;
        writeln!(receipt, "{} {task} {sha256}", self.0)?;
        receipt.as_file().sync_all()?;
        result.as_file().sync_all()?;
        let mut magic = [0; 5];
        let mut source = result.reopen()?;
        source.read_exact(&mut magic)?;
        let binary = magic == crate::bcf::BCF_MAGIC;
        let target = path.with_extension(if binary { "bcf" } else { "vcf" });
        if target != path && path.try_exists()? {
            bail!("conflicting SOLID job result formats");
        }
        result.persist(target)?;
        receipt.persist(path.with_extension("sha256"))?;
        Ok(())
    }

    fn vote_stamp(&self, task: usize, content: File) -> Result<String> {
        let sha256 = fingerprint_file(content)?;
        hex_digest(&Sha256::digest(format!("{} {task} {sha256}", self.0)))
    }
}

fn browser_counts(root: &Path, task: usize) -> PathBuf {
    root.join(RESULTS_NAME)
        .join(format!("{task:08}.observations.json"))
}

struct Collection {
    args: SolidArgs,
    report: Option<Report>,
    sites: SiteCounts,
    stats: Option<OutputStats>,
}

impl Collection {
    fn finish(self, output: &Path) -> Result<()> {
        if let Some(report) = self.report {
            report.finish(
                &self.args,
                output,
                self.sites,
                self.stats.context("missing output statistics")?,
            )?;
        }
        Ok(())
    }
}

fn collect(root: &Path, output: &Path) -> Result<()> {
    let directory = output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if output == Path::new("-") {
        return write_collected(root, output, output)?.finish(output);
    }
    let temp = NamedTempFile::new_in(directory).context("create temporary collected VCF")?;
    let collection = write_collected(root, temp.path(), output)?;
    if output.try_exists()? {
        let _lock = SolidOutput::publication_lock(output)?;
        ensure!(
            output.is_file(),
            "collected VCF {} is not a file",
            output.display()
        );
        ensure!(
            server::same_bytes(temp.as_file(), &File::open(output)?)?,
            "existing VCF {} does not match the batch",
            output.display()
        );
        SolidOutput::index(&collection.args, output)?
    } else {
        SolidOutput::publish(&collection.args, temp, output, false)
            .with_context(|| format!("publish collected VCF {}", output.display()))?
    }
    collection.finish(output)
}

fn write_collected(root: &Path, output: &Path, destination: &Path) -> Result<Collection> {
    let started = std::time::Instant::now();
    let (manifest, sam_header, _) = load_jobs(root)?;
    let batch = ResultBatch::load(root)?;
    let mut report = manifest
        .settings
        .collect_metrics
        .then(|| Report::load(root))
        .transpose()?;
    if let Some(r) = &report {
        r.check_destination(destination, &manifest.settings)?;
    }
    let mut sites = SiteCounts::default();
    let mut jobs = Vec::new();
    let mut durations = BTreeMap::<_, Vec<u64>>::new();
    let mut writer = SolidOutput::new(&manifest.settings, output)?;
    for task in 0..manifest.jobs.len() {
        ensure!(
            batch.valid(task, &result_path(root, task))?,
            "missing or changed result for solid job {task}; finish all workers before collecting"
        );
    }
    let mut combined_header = Vec::new();
    for (task, job) in manifest.jobs.iter().enumerate() {
        let path = result_path(root, task);
        let name: Option<&[u8]> = job.ref_id.map(|ref_id| {
            sam_header
                .reference_sequences()
                .get_index(ref_id)
                .unwrap()
                .0
                .as_ref()
        });
        let mut reader = BufReader::with_capacity(1 << 20, File::open(&path)?);
        let (header, counts, dict) = binary::job_header::<false>(&mut reader)
            .with_context(|| format!("read header of {}", path.display()))?;
        if report.is_some() {
            sites.merge(match counts {
                Some(c) => c,
                None => serde_json::from_reader(
                    File::open(browser_counts(root, task))
                        .with_context(|| format!("missing counts for job {task}"))?,
                )?,
            })?;
            let measurement = timing::read(root, task)?;
            if let Some(m) = &measurement {
                durations
                    .entry(m.source.as_str())
                    .or_default()
                    .push(m.elapsed_ms);
            }
            jobs.push(serde_json::json!({"job":task,"input_windows":job.windows.len(),"input_records":window_records(&job.windows),"timing":measurement}));
        }
        if task == 0 {
            writer.write_all(&header)?;
            combined_header = header;
        } else {
            ensure!(
                header == combined_header,
                "header of solid job {task} differs from job 0"
            );
        }
        if let Some(dict) = dict {
            binary::records(&mut reader, &dict, name, job.range, |chrom, site| {
                writer.write_site(chrom, site)
            })
        } else {
            copy_vcf_records::<false>(&mut reader, &mut writer, name, job.range)
        }
        .with_context(|| format!("collect solid job {task}"))?;
    }
    let stats = writer.finish()?;
    if let Some(r) = &mut report {
        let execution = &mut r.data["execution"];
        execution["jobs"] = jobs.len().into();
        execution["job_details"] = jobs.into();
        for (source, ms) in durations {
            execution["job_time_ms"][source] = serde_json::json!({"count":ms.len(),"min":ms.iter().min(),"max":ms.iter().max(),"mean":ms.iter().map(|&n| n as f64).sum::<f64>()/ms.len() as f64});
        }
        r.stage("collection", started);
    }
    Ok(Collection {
        args: manifest.settings,
        report,
        sites,
        stats,
    })
}

const MAX_VCF_HEADER_BYTES: usize = 16 << 20;
const MAX_VCF_LINE_BYTES: usize = 1 << 20;

const COUNTS_HEADER: &[u8] = b"##kiraSolidCounts=";

fn vcf_header<const BOUNDED: bool>(
    reader: &mut impl BufRead,
) -> Result<(Vec<u8>, Option<SiteCounts>)> {
    let mut counts = None;
    let mut header = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        if read_vcf_line::<BOUNDED>(reader, &mut line)? == 0 || !line.ends_with(b"\n") {
            bail!("VCF lacks a complete #CHROM header");
        }
        ensure!(
            !BOUNDED || header.len() + line.len() <= MAX_VCF_HEADER_BYTES,
            "solid VCF header exceeds the size limit"
        );
        if let Some(json) = line.strip_prefix(COUNTS_HEADER) {
            ensure!(
                counts.is_none() && !header.is_empty(),
                "invalid solid counts header"
            );
            let observed: SiteCounts = serde_json::from_slice(json)?;
            observed.validate()?;
            counts = Some(observed);
            continue;
        }
        header.extend_from_slice(&line);
        if line.starts_with(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t") {
            return Ok((header, counts));
        }
        ensure!(line.starts_with(b"##"), "invalid solid VCF column header");
    }
}

fn copy_vcf_records<const BOUNDED: bool>(
    reader: &mut impl BufRead,
    writer: &mut impl Write,
    name: Option<&[u8]>,
    range: Option<(u64, u64)>,
) -> Result<()> {
    let mut line = Vec::new();
    let mut previous_pos = 0;
    while read_vcf_line::<BOUNDED>(reader, &mut line)? > 0 {
        ensure!(line.ends_with(b"\n"), "truncated VCF record");
        let mut columns = line.splitn(3, |&byte| byte == b'\t');
        ensure!(
            columns.next() == name,
            "VCF record lies outside its assigned contig"
        );
        let pos: u64 = std::str::from_utf8(columns.next().context("missing VCF POS")?)?
            .parse()
            .context("invalid VCF POS")?;
        let rest = columns.next().context("missing VCF columns")?;
        ensure!(
            range.is_none_or(|(lo, hi)| (lo..=hi).contains(&pos)),
            "VCF record lies outside its assigned range"
        );
        ensure!(
            memchr::memchr_iter(b'\t', rest).count() == 7 && pos > 0 && pos >= previous_pos,
            "invalid or unsorted VCF record"
        );
        writer.write_all(&line)?;
        previous_pos = pos;
        line.clear();
    }
    Ok(())
}

fn read_vcf_line<const BOUNDED: bool>(
    reader: &mut impl BufRead,
    line: &mut Vec<u8>,
) -> Result<usize> {
    if !BOUNDED {
        return Ok(reader.read_until(b'\n', line)?);
    }
    let bytes = reader
        .take((MAX_VCF_LINE_BYTES + 1) as u64)
        .read_until(b'\n', line)?;
    ensure!(
        bytes <= MAX_VCF_LINE_BYTES,
        "solid VCF line exceeds the size limit"
    );
    Ok(bytes)
}

#[cfg(test)]
mod range_tests {
    use super::*;

    fn job(lo: u64, hi: u64, windows: &[u32]) -> ContigJob {
        ContigJob {
            ref_id: Some(0),
            range: Some((lo, hi)),
            read_starts: Some((1, 200)),
            estimated_read_records: None,
            windows: windows
                .iter()
                .map(|&index| WindowFile {
                    index,
                    records: 5,
                    sha256: None,
                })
                .collect(),
        }
    }

    #[test]
    fn continuous_depth_is_partitioned_and_replays_exact_context() -> Result<()> {
        use super::super::solid_windows::WindowSpiller;
        use sam::alignment::{
            RecordBuf,
            record::{
                Flags,
                cigar::{Op, op::Kind},
            },
        };
        let dir = tempfile::tempdir()?;
        let header = super::super::solid::parse_header(b"@SQ\tSN:chr1\tLN:12800\n")?;
        let mut spill = WindowSpiller::with_start_positions(dir.path().to_owned(), 100);
        let mut state = 42u64;
        let reference: String = (0..12800)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                char::from(b"ACGT"[(state >> 62) as usize])
            })
            .collect();
        for i in 0..128 {
            let mut seq = reference.as_bytes()[100 * i..100 * i + 100].to_vec();
            seq[50] = if seq[50] == b'C' { b'G' } else { b'C' };
            let record = RecordBuf::builder()
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_mapping_quality(sam::alignment::record::MappingQuality::new(60).unwrap())
                .set_alignment_start(noodles_core::Position::new(100 * i + 1).unwrap())
                .set_cigar(vec![Op::new(Kind::Match, 100)].into())
                .set_sequence(seq.into())
                .set_quality_scores(vec![30; 100].into())
                .build();
            for _ in 0..4 {
                spill.push(&header, &record)?;
            }
        }
        let windows = spill.finish_covered()?;
        let files = windows
            .iter()
            .map(|w| WindowFile {
                index: w.id.1,
                records: w.records,
                sha256: None,
            })
            .collect::<Vec<_>>();
        let jobs = coordinate_jobs(&windows, &files, 12800)?;
        validate_context_windows(&jobs, 100)?;
        assert_eq!(jobs.len(), 17);
        assert_eq!(jobs[0].range, Some((1, 100)));
        assert_eq!(jobs[1].range, Some((101, 900)));
        let last = jobs.last().unwrap();
        assert_eq!(last.range, Some((12101, 12800)));
        assert_eq!(last.read_starts, Some((1, 12800)));
        assert!(jobs.iter().all(|job| {
            let (lo, hi) = job.range.unwrap();
            hi - lo < 800
        }));
        use clap::Parser;
        let fasta = dir.path().join("ref.fa");
        fs::write(&fasta, format!(">chr1\n{reference}\n"))?;
        let args = SolidArgs::try_parse_from([
            "solid",
            "--aligner-ref",
            fasta.to_str().unwrap(),
            "--aligner-r1",
            "r1.fq",
            "--mpileup-max-depth",
            "3",
            "--window-mb",
            "1",
            "--threads",
            "1",
            "--call",
            "--output",
            "out.vcf",
        ])?;
        let run = |subset: &[SpilledWindow], range| -> Result<Vec<String>> {
            let mut out = Vec::new();
            run_exported_contig(
                &args,
                &header,
                "sample",
                subset,
                None,
                range,
                &mut TextOutput(&mut out),
            )?;
            Ok(String::from_utf8(out)?
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(str::to_owned)
                .collect())
        };
        let windows = windows
            .into_iter()
            .map(|w| SpilledWindow::from_export(w.id, w.path, w.records, 100))
            .collect::<Vec<_>>();
        let expected = run(&windows, None)?;
        assert_eq!(expected.len(), 128);
        for workers in [1, 3] {
            let mut calls = BTreeMap::new();
            for worker in 0..workers {
                for task in worker_tasks(&jobs, worker, workers) {
                    let job = &jobs[task];
                    let inputs = job
                        .windows
                        .iter()
                        .map(|file| {
                            let w = &windows[file.index as usize];
                            SpilledWindow::from_export(w.id, w.path.clone(), w.records, 100)
                        })
                        .collect::<Vec<_>>();
                    let output = run(
                        &inputs,
                        Some(PileupRange {
                            emit: job.range.unwrap(),
                            starts: job.read_starts.unwrap(),
                        }),
                    )?;
                    assert!(calls.insert(task, output).is_none());
                }
            }
            assert_eq!(calls.len(), jobs.len());
            assert_eq!(calls.into_values().flatten().collect::<Vec<_>>(), expected);
        }
        Ok(())
    }

    #[test]
    fn context_must_contain_every_required_window_with_its_original_count() {
        let mut jobs = [job(1, 100, &[0, 1]), job(101, 200, &[0, 1])];
        validate_context_windows(&jobs, 100).unwrap();
        jobs[1].windows[0].records = 4;
        assert!(validate_context_windows(&jobs, 100).is_err());
        jobs[1].windows.remove(0);
        assert!(validate_context_windows(&jobs, 100).is_err());
        jobs[1] = job(101, 200, &[0]);
        assert!(validate_context_windows(&jobs, 100).is_err());
    }

    #[test]
    fn browser_pileup_writer_enforces_total_byte_limit() {
        let mut out = BrowserPileup(Vec::new());
        out.write_all(&vec![b'A'; BROWSER_MAX_PILEUP_BYTES - 1])
            .unwrap();
        assert!(out.write_all(b"BC").is_err());
        out.write_all(b"D").unwrap();
        assert!(out.write_all(b"E").is_err());
        assert_eq!(out.0.len(), BROWSER_MAX_PILEUP_BYTES);
        assert_eq!(out.0.last(), Some(&b'D'));
    }
}
