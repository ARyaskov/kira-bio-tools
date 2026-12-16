use std::cell::Cell;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
#[cfg(test)]
use std::process::Command;
use std::process::{ExitStatus, Stdio};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
    mpsc::{self, Sender, SyncSender},
};
use std::thread::{self, JoinHandle};
use std::time::Duration;

use serde::Deserialize;

#[path = "../../src/solid_schedule.rs"]
mod scheduling;

mod remote;
mod resources;
mod session;
pub use remote::Remote;
use resources::{Limits, ManagedChild};

pub struct Config {
    pub executable: PathBuf,
    pub jobs: PathBuf,
    pub reference: PathBuf,
    pub index: Option<PathBuf>,
    pub worker_index: usize,
    pub workers: usize,
    pub cpu_percent: u8,
    pub ram_percent: u8,
    pub remote: Option<Remote>,
}

#[derive(Debug)]
pub enum Event {
    Presence {
        status: String,
    },
    BatchStarted,
    BatchCompleted,
    Started {
        genome: String,
        sample: String,
        total: usize,
        unit: &'static str,
    },
    Progress {
        phase: String,
        completed: usize,
        total: usize,
        fraction: f32,
        unit: &'static str,
    },
    Phase(String),
    Log {
        message: String,
        detailed: bool,
    },
    Finished {
        status: Outcome,
    },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    Completed,
    Stopped,
    Failed(String),
}

#[derive(Deserialize)]
struct Manifest {
    version: u32,
    sample: String,
    jobs: Vec<PileupJob>,
}

#[derive(Deserialize)]
struct PileupJob {
    #[serde(default)]
    estimated_read_records: Option<u64>,
    range: Option<(u64, u64)>,
    ref_id: Option<usize>,
    windows: Vec<serde::de::IgnoredAny>,
}

struct Job {
    id: usize,
    label: String,
    windows: usize,
    complete: bool,
}

struct Progress {
    jobs: Vec<Job>,
    active: Option<usize>,
    completed: usize,
    completed_windows: usize,
    total_windows: usize,
    active_windows: usize,
}

impl Progress {
    fn new(jobs: Vec<Job>) -> Self {
        Self {
            total_windows: jobs.iter().map(|job| job.windows).sum(),
            jobs,
            active: None,
            completed: 0,
            completed_windows: 0,
            active_windows: 0,
        }
    }

    fn event(&self, phase: String) -> Event {
        let fraction = if self.total_windows == 0 {
            1.0
        } else {
            (self.completed_windows + self.active_windows) as f32 / self.total_windows as f32
        };
        Event::Progress {
            phase,
            completed: self.completed,
            total: self.jobs.len(),
            fraction,
            unit: "pileup jobs",
        }
    }

    fn accept(&mut self, marker: Marker, root: &Path) -> Option<Event> {
        match marker {
            Marker::Start(id) => {
                let index = self.jobs.binary_search_by_key(&id, |job| job.id).ok()?;
                if self.active.is_some() || self.jobs[index].complete {
                    return None;
                }
                self.active = Some(index);
                Some(self.event(format!("Processing {}", self.jobs[index].label)))
            }
            Marker::Windows(done, total) => {
                let job = &self.jobs[self.active?];
                if total != job.windows || done > total || done <= self.active_windows {
                    return None;
                }
                self.active_windows = done;
                Some(self.event(format!(
                    "{} · {done} of {total} windows processed",
                    job.label
                )))
            }
            Marker::Complete(id) | Marker::Resume(id) => {
                let index = self.jobs.binary_search_by_key(&id, |job| job.id).ok()?;
                let active_matches = self.active == Some(index);
                if self.jobs[index].complete
                    || (self.active.is_some() && !active_matches)
                    || (matches!(marker, Marker::Complete(_)) && !active_matches)
                    || published_result(root, id).is_err()
                {
                    return None;
                }
                let job = &mut self.jobs[index];
                job.complete = true;
                self.completed += 1;
                self.completed_windows += job.windows;
                self.active = None;
                self.active_windows = 0;
                let phase = format!("Completed {}", job.label);
                Some(self.event(phase))
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Marker {
    Start(usize),
    Windows(usize, usize),
    Complete(usize),
    Resume(usize),
}

fn parse_marker(line: &str, worker_index: usize) -> Option<Marker> {
    let mut words = line.split(' ');
    match words.next()? {
        "[KIRA_SOLID_PROGRESS]" => {
            let done = number(words.next()?)?;
            let total = number(words.next()?)?;
            words
                .next()
                .is_none()
                .then_some(Marker::Windows(done, total))
        }
        "[KIRA_SOLID]" => {
            let marker = match words.next()? {
                "worker" => {
                    let worker = number(words.next()?)?;
                    if worker != worker_index
                        || words.next()? != "running"
                        || words.next()? != "job"
                    {
                        return None;
                    }
                    Marker::Start(number(words.next()?)?)
                }
                "completed" if words.next()? == "job" => Marker::Complete(number(words.next()?)?),
                "job" => {
                    let id = number(words.next()?)?;
                    if words.next()? != "already" || words.next()? != "complete" {
                        return None;
                    }
                    Marker::Resume(id)
                }
                _ => return None,
            };
            words.next().is_none().then_some(marker)
        }
        _ => None,
    }
}

fn number(text: &str) -> Option<usize> {
    if text.bytes().all(|byte| byte.is_ascii_digit()) {
        text.parse().ok()
    } else {
        None
    }
}

fn result_file(root: &Path, id: usize) -> PathBuf {
    root.join("results").join(format!("{id:08}.vcf"))
}

fn published_result(root: &Path, id: usize) -> Result<PathBuf, String> {
    let vcf = result_file(root, id);
    for path in [vcf.with_extension("bcf"), vcf] {
        match fs::symlink_metadata(&path) {
            Ok(metadata) if metadata.is_file() && metadata.len() > 0 => return Ok(path),
            Ok(_) => return Err(format!("Invalid result file {}", path.display())),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
            Err(error) => return Err(format!("Could not inspect {}: {error}", path.display())),
        }
    }
    Err(format!("kira-bt finished without publishing job {id}"))
}

fn assigned_jobs(config: &Config) -> Result<(String, Vec<Job>), String> {
    jobs_for(config, None)
}

fn jobs_for(config: &Config, task: Option<usize>) -> Result<(String, Vec<Job>), String> {
    if config.workers == 0 || config.worker_index >= config.workers {
        return Err("Worker index must be zero-based and less than the worker count".into());
    }
    let path = config.jobs.join("manifest.json");
    let file =
        File::open(&path).map_err(|error| format!("Could not open {}: {error}", path.display()))?;
    let manifest: Manifest = serde_json::from_reader(BufReader::new(file))
        .map_err(|error| format!("Could not read {}: {error}", path.display()))?;
    if !matches!(manifest.version, 1 | 2) {
        return Err(format!("Unsupported SOLID job format {}", manifest.version));
    }
    if manifest.jobs.is_empty() {
        return Err("The job manifest has no pileup jobs".into());
    }
    if task.is_some_and(|task| task >= manifest.jobs.len()) {
        return Err("The server assigned an unknown pileup job".into());
    }
    let contigs = File::open(config.jobs.join("header.sam"))
        .map(BufReader::new)
        .map(contig_names)
        .unwrap_or_default();
    let work = manifest
        .jobs
        .iter()
        .map(|job| job.estimated_read_records.unwrap_or(0))
        .collect::<Vec<_>>();
    let assignments = scheduling::assign_workers(&work, config.workers);
    let jobs = manifest
        .jobs
        .into_iter()
        .enumerate()
        .filter(|(id, _)| task.map_or(assignments[*id] == config.worker_index, |task| *id == task))
        .map(|(id, job)| {
            let mut label = match job.ref_id {
                Some(reference) => contigs
                    .get(reference)
                    .cloned()
                    .unwrap_or_else(|| format!("contig {reference}")),
                None => "header-only job".into(),
            };
            if let Some((start, end)) = job.range {
                label = format!("{label}:{start}-{end}");
            }
            Job {
                id,
                label,
                windows: job.windows.len().max(1),
                complete: false,
            }
        })
        .collect();
    Ok((manifest.sample, jobs))
}

fn contig_names(reader: impl BufRead) -> Vec<String> {
    reader
        .lines()
        .map_while(Result::ok)
        .filter_map(|line| {
            line.strip_prefix("@SQ\t")?
                .split('\t')
                .find_map(|field| field.strip_prefix("SN:"))
                .map(str::to_owned)
        })
        .collect()
}

struct Line {
    text: String,
    stderr: bool,
}

fn read_line(reader: &mut impl BufRead, buffer: &mut Vec<u8>) -> std::io::Result<Option<bool>> {
    buffer.clear();
    let mut truncated = false;
    loop {
        let available = reader.fill_buf()?;
        if available.is_empty() {
            return Ok((truncated || !buffer.is_empty()).then_some(truncated));
        }
        let newline = available.iter().position(|&byte| byte == b'\n');
        let consumed = newline.map_or(available.len(), |position| position + 1);
        let kept = consumed.min(8192 - buffer.len());
        buffer.extend_from_slice(&available[..kept]);
        truncated |= kept != consumed;
        reader.consume(consumed);
        if newline.is_some() {
            return Ok(Some(truncated));
        }
    }
}

fn capture(
    reader: impl Read + Send + 'static,
    stderr: bool,
    lines: SyncSender<Line>,
) -> JoinHandle<()> {
    thread::spawn(move || {
        let mut reader = BufReader::new(reader);
        let mut buffer = Vec::new();
        loop {
            let (text, truncated) = match read_line(&mut reader, &mut buffer) {
                Ok(None) => break,
                Ok(Some(truncated)) => (
                    String::from_utf8_lossy(&buffer)
                        .trim_end_matches(['\r', '\n'])
                        .to_owned(),
                    truncated,
                ),
                Err(error) => {
                    let _ = lines.send(Line {
                        text: format!("Could not read worker output: {error}"),
                        stderr: false,
                    });
                    break;
                }
            };
            if lines
                .send(Line {
                    text,
                    stderr: stderr && !truncated,
                })
                .is_err()
            {
                break;
            }
        }
    })
}

#[derive(Clone, Copy)]
enum Cli {
    Run,
    RunJob(usize),
    RunSession,
    Align(usize),
    AlignSession,
}

fn spawn_cli(config: &Config, mode: Cli, events: &Sender<Event>) -> Result<ManagedChild, String> {
    let limits = Limits::new(config.cpu_percent, config.ram_percent)
        .map_err(|error| format!("Could not determine computation limits: {error}"))?;
    let mut command = limits.command(&config.executable);
    command
        .args([
            "solid-jobs",
            match mode {
                Cli::Run | Cli::RunJob(_) => "run",
                Cli::Align(_) => "align",
                Cli::AlignSession => "align-session",
                Cli::RunSession => "run-session",
            },
        ])
        .arg("--jobs")
        .arg(&config.jobs)
        .arg("--reference")
        .arg(&config.reference);
    match mode {
        Cli::Run => {
            command
                .arg("--worker-index")
                .arg(config.worker_index.to_string())
                .arg("--workers")
                .arg(config.workers.to_string());
        }
        Cli::RunSession => {}
        Cli::RunJob(job) => {
            command.arg("--job").arg(job.to_string());
        }
        Cli::Align(_) | Cli::AlignSession => {
            let threads = std::env::var("KIRA_SOLID_ALIGN_THREADS")
                .ok()
                .and_then(|value| value.parse::<usize>().ok())
                .filter(|threads| *threads > 0)
                .map_or(limits.threads(), |threads| threads.min(limits.threads()));
            command.env("KIRA_SOLID_ALIGN_THREADS", threads.to_string());
            if let Cli::Align(job) = mode {
                command.arg("--job").arg(job.to_string());
            }
            if let Some(index) = &config.index {
                command.arg("--index").arg(index);
            }
        }
    }
    command
        .env("KIRA_SOLID_PROGRESS", "1")
        .env("KIRA_BT_NO_PROGRESS", "1")
        .env("KIRA_BT_TIMING", "1")
        .env_remove("KIRA_SOLID_SERVER_TOKEN")
        .stdin(if matches!(mode, Cli::AlignSession | Cli::RunSession) {
            Stdio::piped()
        } else {
            Stdio::null()
        })
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let _ = events.send(Event::Log {
        message: limits.description(),
        detailed: false,
    });
    limits.spawn(command).map_err(|error| {
        format!(
            "Could not start {} with resource limits: {error}",
            config.executable.display()
        )
    })
}

fn run(config: &Config, events: &Sender<Event>, stop: &AtomicBool) -> Result<Outcome, String> {
    run_selected(config, events, stop, None)
}

fn run_selected(
    config: &Config,
    events: &Sender<Event>,
    stop: &AtomicBool,
    task: Option<usize>,
) -> Result<Outcome, String> {
    if stop.load(Ordering::Relaxed) {
        return Ok(Outcome::Stopped);
    }
    let (sample, jobs) = jobs_for(config, task)?;
    let genome = config
        .reference
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| "Reference genome".into());
    let progress = Progress::new(jobs);
    if events
        .send(Event::Started {
            genome,
            sample,
            total: progress.jobs.len(),
            unit: "pileup jobs",
        })
        .is_err()
        || stop.load(Ordering::Relaxed)
    {
        return Ok(Outcome::Stopped);
    }
    let _ = events.send(progress.event("Validating reference".into()));
    let mut child = spawn_cli(config, task.map_or(Cli::Run, Cli::RunJob), events)?;
    let reporting_worker = if task.is_some() {
        0
    } else {
        config.worker_index
    };
    run_child_for(&mut child, config, events, stop, progress, reporting_worker)
}

#[cfg(test)]
fn run_child(
    child: &mut ManagedChild,
    config: &Config,
    events: &Sender<Event>,
    stop: &AtomicBool,
    progress: Progress,
) -> Result<Outcome, String> {
    run_child_for(child, config, events, stop, progress, config.worker_index)
}

fn run_child_for(
    child: &mut ManagedChild,
    config: &Config,
    events: &Sender<Event>,
    stop: &AtomicBool,
    mut progress: Progress,
    reporting_worker: usize,
) -> Result<Outcome, String> {
    let outcome = supervise(child, reporting_worker, events, stop, |marker| {
        progress.accept(marker, &config.jobs)
    })?;
    if outcome == Outcome::Stopped {
        return Ok(outcome);
    }
    for job in &progress.jobs {
        published_result(&config.jobs, job.id)?;
    }
    progress.completed = progress.jobs.len();
    progress.completed_windows = progress.total_windows;
    progress.active_windows = 0;
    let _ = events.send(progress.event("Complete".into()));
    Ok(Outcome::Completed)
}

fn supervise(
    child: &mut ManagedChild,
    worker_index: usize,
    events: &Sender<Event>,
    stop: &AtomicBool,
    mut on_marker: impl FnMut(Marker) -> Option<Event>,
) -> Result<Outcome, String> {
    let (sender, lines) = mpsc::sync_channel(128);
    let stdout = capture(child.stdout.take().unwrap(), false, sender.clone());
    let stderr = capture(child.stderr.take().unwrap(), true, sender);
    let mut last_error = None;
    let disconnected = Cell::new(false);
    let mut relay = |line: Line| {
        let marker = if line.stderr {
            parse_marker(&line.text, worker_index)
        } else {
            None
        };
        if let Some(marker) = marker
            && let Some(event) = on_marker(marker)
            && events.send(event).is_err()
        {
            disconnected.set(true);
        }
        let detailed = matches!(marker, Some(Marker::Windows(..)))
            || line.text.starts_with("[KIRA_BT] ")
            || line.text.starts_with("Total time: ");
        if line.stderr && marker.is_none() && !detailed && !line.text.is_empty() {
            last_error = Some(line.text.clone());
        }
        if events
            .send(Event::Log {
                message: line.text,
                detailed,
            })
            .is_err()
        {
            disconnected.set(true);
        }
    };
    let (status, stopped): (std::io::Result<ExitStatus>, bool) = loop {
        match child.try_wait() {
            Ok(Some(status)) => break (Ok(status), false),
            Err(error) => {
                let _ = child.kill();
                let _ = child.wait();
                break (Err(error), false);
            }
            Ok(None) => {}
        }
        if stop.load(Ordering::Relaxed) || disconnected.get() {
            let stopped = child.kill().is_ok();
            break (child.wait(), stopped);
        }
        let interval = Duration::from_millis(50);
        match lines.recv_timeout(interval) {
            Ok(line) => relay(line),
            Err(mpsc::RecvTimeoutError::Disconnected) => thread::sleep(interval),
            Err(mpsc::RecvTimeoutError::Timeout) => {}
        }
    };
    for line in lines {
        relay(line);
    }
    let _ = stdout.join();
    let _ = stderr.join();
    let status = status.map_err(|error| format!("Could not wait for kira-bt: {error}"))?;
    if stopped || disconnected.get() {
        return Ok(Outcome::Stopped);
    }
    if !status.success() {
        return Err(last_error.map_or_else(
            || format!("kira-bt exited with {status}"),
            |error| format!("kira-bt exited with {status}: {error}"),
        ));
    }
    Ok(Outcome::Completed)
}

pub fn spawn(config: Config, events: Sender<Event>, stop: Arc<AtomicBool>) -> JoinHandle<()> {
    thread::spawn(move || {
        let result = match &config.remote {
            Some(remote) => remote.run(&config, &events, &stop),
            None => run(&config, &events, &stop),
        };
        let status = result.unwrap_or_else(Outcome::Failed);
        let _ = events.send(Event::Finished { status });
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Cursor, Write};

    fn config(root: &Path) -> Config {
        Config {
            executable: root.join("kira-bt"),
            jobs: root.to_path_buf(),
            reference: root.join("GRCh38.fa"),
            index: None,
            worker_index: 1,
            workers: 2,
            cpu_percent: 10,
            ram_percent: 10,
            remote: None,
        }
    }

    #[test]
    fn markers_require_exact_protocol_and_worker_index() {
        assert_eq!(
            parse_marker("[KIRA_SOLID] worker 1 running job 7", 1),
            Some(Marker::Start(7))
        );
        assert_eq!(
            parse_marker("[KIRA_SOLID_PROGRESS] 3 12", 1),
            Some(Marker::Windows(3, 12))
        );
        assert_eq!(
            parse_marker("[KIRA_SOLID] completed job 7", 1),
            Some(Marker::Complete(7))
        );
        assert_eq!(
            parse_marker("[KIRA_SOLID] job 3 already complete", 1),
            Some(Marker::Resume(3))
        );
        for invalid in [
            "[KIRA_SOLID] worker 0 running job 7",
            "input name [KIRA_SOLID_PROGRESS] 3 12",
            "[KIRA_SOLID_PROGRESS] +3 12",
            "[KIRA_SOLID_PROGRESS] 3 12 trailing",
            " [KIRA_SOLID] completed job 7",
        ] {
            assert_eq!(parse_marker(invalid, 1), None);
        }
    }

    #[test]
    fn assignments_are_round_robin_in_manifest_order() {
        let dir = tempfile::tempdir().unwrap();
        fs::write(
            dir.path().join("manifest.json"),
            br#"{
                "version":1,
                "sample":"HG002",
                "jobs":[
                    {"ref_id":0,"windows":[{}]},
                    {"ref_id":1,"windows":[{},{}]},
                    {"ref_id":2,"windows":[{}]},
                    {"ref_id":3,"windows":[{}]}
                ]
            }"#,
        )
        .unwrap();
        fs::write(
            dir.path().join("header.sam"),
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:9\n@SQ\tLN:9\tSN:chr2\n@SQ\tSN:chr3\tLN:9\n@SQ\tSN:chr4\tLN:9\n",
        )
        .unwrap();
        let (sample, jobs) = assigned_jobs(&config(dir.path())).unwrap();
        assert_eq!(sample, "HG002");
        assert_eq!(
            jobs.iter()
                .map(|job| (job.id, job.label.as_str(), job.windows))
                .collect::<Vec<_>>(),
            [(1, "chr2", 2), (3, "chr4", 1)]
        );
        let (_, claimed) = jobs_for(&config(dir.path()), Some(2)).unwrap();
        assert_eq!(claimed.len(), 1);
        assert_eq!((claimed[0].id, claimed[0].label.as_str()), (2, "chr3"));
        assert!(jobs_for(&config(dir.path()), Some(4)).is_err());
        let mut invalid = config(dir.path());
        invalid.workers = 1;
        assert!(assigned_jobs(&invalid).is_err());
    }

    #[test]
    fn coordinate_jobs_display_their_inclusive_range() {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("manifest.json"), br#"{"version":2,"sample":"HG002","jobs":[{"ref_id":0,"range":[1000001,2000000],"windows":[{}]}]}"#).unwrap();
        fs::write(
            dir.path().join("header.sam"),
            "@SQ\tSN:chr20\tLN:64000000\n",
        )
        .unwrap();
        let (_, jobs) = jobs_for(&config(dir.path()), Some(0)).unwrap();
        assert_eq!(jobs[0].label, "chr20:1000001-2000000");
    }

    #[test]
    fn progress_is_monotonic_and_completion_requires_published_vcf() {
        let dir = tempfile::tempdir().unwrap();
        let job = Job {
            id: 3,
            label: "chr3".into(),
            windows: 4,
            complete: false,
        };
        let mut progress = Progress::new(vec![job]);
        assert!(progress.accept(Marker::Windows(1, 4), dir.path()).is_none());
        assert!(progress.accept(Marker::Start(4), dir.path()).is_none());
        assert!(progress.accept(Marker::Start(3), dir.path()).is_some());
        assert!(progress.accept(Marker::Windows(1, 5), dir.path()).is_none());
        assert!(matches!(
            progress.accept(Marker::Windows(2, 4), dir.path()),
            Some(Event::Progress {
                fraction: 0.5,
                completed: 0,
                total: 1,
                ..
            })
        ));
        assert!(progress.accept(Marker::Windows(1, 4), dir.path()).is_none());
        assert!(progress.accept(Marker::Complete(3), dir.path()).is_none());
        let results = dir.path().join("results");
        fs::create_dir(&results).unwrap();
        fs::write(results.join("00000003.vcf"), "##fileformat=VCFv4.2\n").unwrap();
        assert!(matches!(
            progress.accept(Marker::Complete(3), dir.path()),
            Some(Event::Progress {
                fraction: 1.0,
                completed: 1,
                total: 1,
                ..
            })
        ));
        assert!(progress.accept(Marker::Resume(3), dir.path()).is_none());
    }

    #[test]
    fn reader_bounds_diagnostic_lines_and_reads_following_marker() {
        let mut input = vec![b'a'; 25_000];
        writeln!(&mut input, "\n[KIRA_SOLID_PROGRESS] 1 3").unwrap();
        let mut reader = BufReader::with_capacity(37, Cursor::new(input));
        let mut buffer = Vec::new();
        assert_eq!(read_line(&mut reader, &mut buffer).unwrap(), Some(true));
        assert_eq!(buffer.len(), 8192);
        assert_eq!(read_line(&mut reader, &mut buffer).unwrap(), Some(false));
        assert_eq!(buffer, b"[KIRA_SOLID_PROGRESS] 1 3\n");
        assert_eq!(read_line(&mut reader, &mut buffer).unwrap(), None);
    }

    #[test]
    fn cancellation_before_start_reports_stopped_without_launching() {
        let dir = tempfile::tempdir().unwrap();
        let (events, receiver) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(true));
        spawn(config(dir.path()), events, stop).join().unwrap();
        assert!(matches!(
            receiver.recv().unwrap(),
            Event::Finished {
                status: Outcome::Stopped
            }
        ));
        assert!(receiver.recv().is_err());
    }

    #[test]
    fn stops_and_waits_for_active_child() {
        const CHILD: &str = "KIRA_SOLID_GUI_CANCELLATION_TEST_CHILD";
        const READY: &str = "cancellation test child ready";
        if std::env::var_os(CHILD).is_some() {
            eprintln!("{READY}");
            thread::sleep(Duration::from_secs(10));
            return;
        }

        let dir = tempfile::tempdir().unwrap();
        let namespace = module_path!().split_once("::").unwrap().1;
        let mut command = Command::new(std::env::current_exe().unwrap());
        command
            .arg(format!("{namespace}::stops_and_waits_for_active_child"))
            .args(["--exact", "--nocapture"])
            .env(CHILD, "1")
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        let mut child = ManagedChild::test_child(command);
        let (events, receiver) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(false));
        let cancel = Arc::clone(&stop);
        let stopper = thread::spawn(move || {
            let mut ready = false;
            while let Ok(event) = receiver.recv_timeout(Duration::from_secs(3)) {
                if matches!(event, Event::Log { message, .. } if message == READY) {
                    ready = true;
                    break;
                }
            }
            cancel.store(true, Ordering::Relaxed);
            ready
        });
        let outcome = run_child(
            &mut child,
            &config(dir.path()),
            &events,
            &stop,
            Progress::new(Vec::new()),
        );
        assert!(stopper.join().unwrap());
        assert_eq!(outcome, Ok(Outcome::Stopped));
        assert!(!child.try_wait().unwrap().unwrap().success());
    }
}
