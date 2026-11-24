use std::fs::{self, File};
use std::io::{self, Read};
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::Sender;
use std::time::Duration;

use serde::Deserialize;
use ureq::{Agent, Body, SendBody, http::Response};
use url::{Host, Url};

use super::{Config, Event, Outcome, assigned_jobs, run};

pub struct Remote {
    base: Url,
    authorization: String,
}

#[derive(Deserialize)]
struct Assignment {
    #[serde(default)]
    stage: Option<String>,
    #[serde(default)]
    sealed: bool,
    batch: String,
    alignment_batch: Option<String>,
    workers: usize,
    files: Vec<String>,
    tasks: Vec<usize>,
    completed: Vec<usize>,
}

#[derive(Deserialize)]
struct AlignmentInput {
    version: u32,
    sample: String,
    jobs: Vec<Reads>,
}

#[derive(Deserialize)]
struct Reads {
    pair_count: usize,
}

impl Remote {
    pub fn new(endpoint: &str, token: &str) -> Result<Self, String> {
        let base = Self::parse_endpoint(endpoint)?;
        if token.is_empty() || !token.bytes().all(|byte| byte.is_ascii_graphic()) {
            return Err("Enter a server token without spaces in Settings.".into());
        }
        Ok(Self {
            base,
            authorization: format!("Bearer {token}"),
        })
    }

    pub fn parse_endpoint(endpoint: &str) -> Result<Url, String> {
        let base = Url::parse(endpoint).map_err(|_| "Enter a valid SOLID server URL.")?;
        let loopback = match base.host() {
            Some(Host::Ipv4(ip)) => ip.is_loopback(),
            Some(Host::Ipv6(ip)) => ip.is_loopback(),
            Some(Host::Domain(host)) => host.eq_ignore_ascii_case("localhost"),
            None => false,
        };
        if base.host().is_none()
            || !base.username().is_empty()
            || base.password().is_some()
            || base.query().is_some()
            || base.fragment().is_some()
            || !(base.scheme() == "https" || (base.scheme() == "http" && loopback))
        {
            return Err("Use an HTTPS server URL, or HTTP for a local server, without credentials or a query.".into());
        }
        Ok(base)
    }

    pub(super) fn run(
        &self,
        config: &Config,
        events: &Sender<Event>,
        stop: &Arc<AtomicBool>,
    ) -> Result<Outcome, String> {
        if stop.load(Ordering::Relaxed) {
            return Ok(Outcome::Stopped);
        }
        let result = self.process(config, events, stop);
        if result.is_err() && stop.load(Ordering::Relaxed) {
            return Ok(Outcome::Stopped);
        }
        result
    }

    fn process(
        &self,
        config: &Config,
        events: &Sender<Event>,
        stop: &Arc<AtomicBool>,
    ) -> Result<Outcome, String> {
        let agent = Agent::config_builder()
            .max_redirects(0)
            .proxy(None)
            .timeout_connect(Some(Duration::from_secs(10)))
            .timeout_recv_response(Some(Duration::from_secs(120)))
            .timeout_per_read(Some(Duration::from_secs(10)))
            .timeout_per_write(Some(Duration::from_secs(10)))
            .build()
            .new_agent();
        let worker = format!(
            "{}/v1/workers/{}",
            self.base.as_str().trim_end_matches('/'),
            config.worker_index
        );
        fs::create_dir_all(&config.jobs)
            .map_err(|error| format!("Create client work directory: {error}"))?;
        let workspace = tempfile::Builder::new()
            .prefix("solid-server-")
            .tempdir_in(&config.jobs)
            .map_err(|error| format!("Create temporary job directory: {error}"))?;
        let mut assignment = self.assignment(&agent, &worker, config.worker_index, stop)?;
        while assignment.stage.as_deref() == Some("alignment") {
            let batch = assignment.batch.clone();
            self.download(
                &agent,
                &batch,
                &format!("{worker}/files/alignment.json"),
                &workspace.path().join("alignment.json"),
                stop,
            )?;
            let input: AlignmentInput = serde_json::from_reader(std::io::BufReader::new(
                File::open(workspace.path().join("alignment.json"))
                    .map_err(|error| error.to_string())?,
            ))
            .map_err(|error| format!("Invalid alignment manifest: {error}"))?;
            if input.version != 1
                || !assignment
                    .tasks
                    .iter()
                    .copied()
                    .eq((config.worker_index..input.jobs.len())
                        .step_by(assignment.workers)
                        .take(assignment.tasks.len()))
            {
                return Err("Alignment assignment differs from manifest.".into());
            }
            let total = assignment
                .tasks
                .iter()
                .try_fold(0usize, |n, &id| n.checked_add(input.jobs[id].pair_count))
                .ok_or("Alignment pair count overflow")?;
            let mut done: usize = assignment
                .completed
                .iter()
                .map(|&id| input.jobs[id].pair_count)
                .sum();
            let _ = events.send(Event::Started {
                genome: config
                    .reference
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .into_owned(),
                sample: input.sample,
                total,
                unit: "read pairs",
            });
            let local = Config {
                executable: config.executable.clone(),
                reference: config.reference.clone(),
                index: config.index.clone(),
                worker_index: config.worker_index,
                workers: assignment.workers,
                jobs: workspace.path().to_owned(),
                remote: None,
            };
            let progress = |done, phase| {
                let _ = events.send(Event::Progress {
                    phase,
                    completed: done,
                    total,
                    fraction: if total == 0 {
                        1.0
                    } else {
                        done as f32 / total as f32
                    },
                    unit: "read pairs",
                });
            };
            for &task in assignment
                .tasks
                .iter()
                .filter(|id| assignment.completed.binary_search(id).is_err())
            {
                progress(
                    done,
                    format!("Downloading read pairs for alignment job {task}"),
                );
                let reads = [1, 2].map(|mate| {
                    workspace
                        .path()
                        .join("reads")
                        .join(format!("{task:08}.R{mate}.fq.gz"))
                });
                for (index, path) in reads.iter().enumerate() {
                    self.download(
                        &agent,
                        &batch,
                        &format!("{worker}/alignment/reads/{task}/{}", index + 1),
                        path,
                        stop,
                    )?;
                }
                check_stop(stop).map_err(|error| error.to_string())?;
                progress(done, format!("Aligning read pairs for job {task}"));
                let mut child = super::spawn_cli(&local, Some(task))?;
                let mut previous = 0;
                if super::supervise(&mut child, config.worker_index, events, stop, |marker| {
                    if let super::Marker::Windows(current, target) = marker
                        && target == input.jobs[task].pair_count
                        && current > previous
                        && current <= target
                    {
                        previous = current;
                        progress(
                            done + current,
                            format!("Aligning job {task} · {current} of {target} read pairs"),
                        );
                    }
                    None
                })? == Outcome::Stopped
                {
                    return Ok(Outcome::Stopped);
                }
                let bam = workspace
                    .path()
                    .join("aligned")
                    .join(format!("{task:08}.bam"));
                phase(events, format!("Uploading aligned BAM for job {task}"));
                self.upload(
                    &agent,
                    &batch,
                    &format!("{worker}/alignment/results/{task}"),
                    &bam,
                    stop,
                )?;
                log(events, format!("Server accepted alignment job {task}"));
                for path in reads.into_iter().chain([bam]) {
                    fs::remove_file(path)
                        .map_err(|error| format!("Release alignment temporary file: {error}"))?;
                }
                done += input.jobs[task].pair_count;
                progress(done, format!("Aligned read pairs for job {task}"));
            }
            let finished_tasks = assignment.tasks.len();
            loop {
                progress(
                    done,
                    if assignment.sealed {
                        "Waiting for the server to assemble genomic windows"
                    } else {
                        "Waiting for more read pairs from the server"
                    }
                    .into(),
                );
                assignment = self.assignment(&agent, &worker, config.worker_index, stop)?;
                if assignment.stage.is_none() {
                    if assignment.alignment_batch.as_deref() != Some(batch.as_str()) {
                        return Err(
                            "The server's genomic windows belong to a different alignment batch."
                                .into(),
                        );
                    }
                    break;
                }
                if assignment.batch != batch {
                    return Err("The server's alignment batch changed during this run.".into());
                }
                if assignment.tasks.len() > finished_tasks {
                    break;
                }
                pause(stop, 20).map_err(|error| error.to_string())?;
            }
        }
        log(
            events,
            format!("Server assigned contig jobs {:?}", assignment.tasks),
        );
        fs::create_dir(workspace.path().join("results")).map_err(|error| error.to_string())?;
        for (index, name) in assignment.files.iter().enumerate() {
            phase(
                events,
                format!(
                    "Downloading file {} of {}",
                    index + 1,
                    assignment.files.len()
                ),
            );
            self.download(
                &agent,
                &assignment.batch,
                &format!("{worker}/files/{name}"),
                &workspace.path().join(name),
                stop,
            )?;
        }
        for task in &assignment.completed {
            phase(events, format!("Retrieving completed job {task}"));
            self.download(
                &agent,
                &assignment.batch,
                &format!("{worker}/results/{task}"),
                &result_path(workspace.path(), *task),
                stop,
            )?;
        }

        let local = Config {
            executable: config.executable.clone(),
            jobs: workspace.path().to_owned(),
            reference: config.reference.clone(),
            index: config.index.clone(),
            worker_index: config.worker_index,
            workers: assignment.workers,
            remote: None,
        };
        let (_, jobs) = assigned_jobs(&local)?;
        if !jobs
            .iter()
            .map(|job| job.id)
            .eq(assignment.tasks.iter().copied())
        {
            return Err("Server assignment does not match the downloaded manifest.".into());
        }
        let outcome = run(&local, events, stop)?;
        if outcome != Outcome::Completed {
            return Ok(outcome);
        }
        for task in assignment
            .tasks
            .iter()
            .filter(|task| !assignment.completed.contains(task))
        {
            phase(events, format!("Uploading result for job {task}"));
            check_stop(stop).map_err(|error| error.to_string())?;
            self.upload(
                &agent,
                &assignment.batch,
                &format!("{worker}/results/{task}"),
                &result_path(workspace.path(), *task),
                stop,
            )?;
            log(events, format!("Server accepted contig job {task}"));
        }
        Ok(Outcome::Completed)
    }

    fn assignment(
        &self,
        agent: &Agent,
        worker: &str,
        index: usize,
        stop: &AtomicBool,
    ) -> Result<Assignment, String> {
        let bytes = transfer(stop, "request assignment", || {
            let mut response = success(
                agent
                    .get(format!("{worker}/assignment"))
                    .header("Authorization", &self.authorization)
                    .call()?,
            )?;
            response
                .body_mut()
                .with_config()
                .limit(4 * 1024 * 1024)
                .read_to_vec()
        })?;
        let assignment: Assignment = serde_json::from_slice(&bytes)
            .map_err(|error| format!("Invalid server assignment: {error}"))?;
        assignment.validate(index)?;
        Ok(assignment)
    }

    fn upload(
        &self,
        agent: &Agent,
        batch: &str,
        url: &str,
        path: &Path,
        stop: &Arc<AtomicBool>,
    ) -> Result<(), String> {
        let mut file = File::open(path).map_err(|error| error.to_string())?;
        let len = file.metadata().map_err(|error| error.to_string())?.len();
        let reply_timeout = Duration::from_secs(120 + len.div_ceil(4 << 20));
        let agent = agent.clone();
        let url = url.to_owned();
        let authorization = self.authorization.clone();
        let batch = batch.to_owned();
        let interrupted = Arc::clone(stop);
        let (sender, receiver) = std::sync::mpsc::sync_channel(1);
        std::thread::spawn(move || {
            let result = transfer(&interrupted, "upload result", || {
                std::io::Seek::rewind(&mut file)?;
                let mut reader = Cancellable {
                    reader: &mut file,
                    stop: &interrupted,
                };
                agent
                    .put(url.as_str())
                    .config()
                    .timeout_recv_response(Some(reply_timeout))
                    .timeout_per_read(Some(reply_timeout))
                    .build()
                    .header("Authorization", &authorization)
                    .header("X-Kira-Solid-Batch", &batch)
                    .header("Content-Length", len.to_string())
                    .header("Content-Type", "application/octet-stream")
                    .send(SendBody::from_reader(&mut reader))
                    .and_then(success)
                    .map(|_| ())
            });
            let _ = sender.send(result);
        });
        loop {
            check_stop(stop).map_err(|error| error.to_string())?;
            match receiver.recv_timeout(Duration::from_millis(100)) {
                Ok(result) => return result,
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {}
                Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
                    return Err("Upload worker disconnected.".into());
                }
            }
        }
    }

    fn download(
        &self,
        agent: &Agent,
        batch: &str,
        url: &str,
        target: &Path,
        stop: &AtomicBool,
    ) -> Result<(), String> {
        check_stop(stop).map_err(|error| error.to_string())?;
        fs::create_dir_all(target.parent().unwrap()).map_err(|error| error.to_string())?;
        transfer(stop, "download job file", || {
            let response = agent
                .get(url)
                .header("Authorization", &self.authorization)
                .header("X-Kira-Solid-Batch", batch)
                .call()
                .and_then(success)?;
            let mut file = File::create(target)?;
            let mut reader = Cancellable {
                reader: response.into_body().into_reader(),
                stop,
            };
            io::copy(&mut reader, &mut file)?;
            Ok(())
        })
    }
}

impl Assignment {
    fn validate(&self, worker: usize) -> Result<(), String> {
        if worker >= self.workers
            || self.batch.is_empty()
            || !self
                .batch
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-')
            || match self.stage.as_deref() {
                Some("alignment") => self.files != ["alignment.json"],
                None => !self.files.iter().all(|name| is_job_file(name)),
                Some(_) => true,
            }
            || self.tasks.windows(2).any(|pair| pair[0] >= pair[1])
            || self.tasks.iter().any(|task| task % self.workers != worker)
            || self.completed.windows(2).any(|pair| pair[0] >= pair[1])
            || self
                .completed
                .iter()
                .any(|task| self.tasks.binary_search(task).is_err())
        {
            return Err("Server returned an invalid worker assignment.".into());
        }
        Ok(())
    }
}

fn is_job_file(path: &str) -> bool {
    if matches!(path, "manifest.json" | "header.sam" | "ploidy.txt") {
        return true;
    }
    let path = path.strip_prefix("coordinate/").unwrap_or(path);
    path.strip_prefix("w_")
        .and_then(|path| path.strip_suffix(".bam"))
        .and_then(|path| path.split_once('_'))
        .is_some_and(|(contig, window)| {
            [contig, window].iter().all(|component| {
                !component.is_empty() && component.bytes().all(|byte| byte.is_ascii_digit())
            })
        })
}

fn success(response: Response<Body>) -> Result<Response<Body>, ureq::Error> {
    if response.status().is_success() {
        Ok(response)
    } else {
        Err(ureq::Error::StatusCode(response.status().as_u16()))
    }
}

fn transfer<T>(
    stop: &AtomicBool,
    operation: &str,
    mut request: impl FnMut() -> Result<T, ureq::Error>,
) -> Result<T, String> {
    for attempt in 1..=3 {
        check_stop(stop).map_err(|error| error.to_string())?;
        match request() {
            Ok(value) => return Ok(value),
            Err(ureq::Error::StatusCode(410)) => {
                return Err("The server's FASTQ preparation was interrupted. Ask the operator to prepare the batch in a new directory and restart the server.".into());
            }
            Err(
                ureq::Error::Io(_) | ureq::Error::Timeout(_) | ureq::Error::StatusCode(502..=504),
            ) if attempt < 3 => {
                pause(stop, 5 * attempt).map_err(|error| error.to_string())?;
            }
            Err(error) => return Err(format!("Could not {operation}: {error}")),
        }
    }
    unreachable!()
}

fn pause(stop: &AtomicBool, intervals: usize) -> io::Result<()> {
    for _ in 0..intervals {
        check_stop(stop)?;
        std::thread::sleep(Duration::from_millis(100));
    }
    Ok(())
}

fn result_path(root: &Path, task: usize) -> std::path::PathBuf {
    root.join("results").join(format!("{task:08}.vcf"))
}

fn phase(events: &Sender<Event>, message: String) {
    let _ = events.send(Event::Phase(message));
}

fn log(events: &Sender<Event>, message: String) {
    let _ = events.send(Event::Log {
        message,
        detailed: false,
    });
}

struct Cancellable<'a, R> {
    reader: R,
    stop: &'a AtomicBool,
}

impl<R: Read> Read for Cancellable<'_, R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        check_stop(self.stop)?;
        self.reader.read(buffer)
    }
}

fn check_stop(stop: &AtomicBool) -> io::Result<()> {
    if stop.load(Ordering::Relaxed) {
        return Err(io::Error::other("Stop requested"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, BufReader, Write};

    #[test]
    fn remote_url_does_not_allow_plain_http_off_host_or_embedded_credentials() {
        for url in [
            "http://127.0.0.1:9020/",
            "http://[::1]:9020",
            "https://worker.example/jobs",
        ] {
            assert!(Remote::new(url, "secret").is_ok());
        }
        for url in [
            "http://worker.example",
            "https://user:secret@worker.example",
            "https://worker.example/?token=secret",
            "file:///tmp",
        ] {
            assert!(Remote::new(url, "secret").is_err());
        }
    }

    #[test]
    fn files_cannot_escape_the_temporary_workspace() {
        for path in [
            "manifest.json",
            "header.sam",
            "ploidy.txt",
            "w_1_0.bam",
            "coordinate/w_15_10.bam",
        ] {
            assert!(is_job_file(path));
        }
        for path in [
            "../header.sam",
            "w_0_1.bam/..",
            "C:/w_0_1.bam",
            "coordinate/../w_1_0.bam",
            "coordinate\\w_1_0.bam",
            "w_0_2%2f.bam",
            "results/00000001.vcf",
        ] {
            assert!(!is_job_file(path));
        }
    }

    #[test]
    fn stop_releases_the_client_while_the_server_validates_an_upload() {
        let server = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}", server.local_addr().unwrap());
        let dir = tempfile::tempdir().unwrap();
        let archive = dir.path().join("part.bam");
        fs::write(&archive, b"BAM").unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        std::thread::scope(|scope| {
            let (received, accepted) = std::sync::mpsc::channel();
            let (release, wait) = std::sync::mpsc::channel();
            scope.spawn(move || {
                let (mut peer, _) = server.accept().unwrap();
                peer.set_read_timeout(Some(Duration::from_secs(5))).unwrap();
                let mut request = BufReader::new(&peer);
                let mut line = String::new();
                loop {
                    line.clear();
                    assert!(request.read_line(&mut line).unwrap() > 0);
                    if line == "\r\n" {
                        break;
                    }
                }
                let mut bytes = [0; 3];
                request.read_exact(&mut bytes).unwrap();
                assert_eq!(&bytes, b"BAM");
                received.send(()).unwrap();
                wait.recv_timeout(Duration::from_secs(5)).unwrap();
                let _ = peer.write_all(b"HTTP/1.1 204 No Content\r\nConnection: close\r\n\r\n");
            });
            let (finished, outcome) = std::sync::mpsc::channel();
            let flag = Arc::clone(&stop);
            scope.spawn(move || {
                let remote = Remote::new(&url, "test").unwrap();
                let agent = Agent::config_builder().proxy(None).build().new_agent();
                finished
                    .send(remote.upload(&agent, "batch", &url, &archive, &flag))
                    .unwrap();
            });
            accepted.recv_timeout(Duration::from_secs(5)).unwrap();
            stop.store(true, Ordering::Relaxed);
            assert!(
                outcome
                    .recv_timeout(Duration::from_secs(2))
                    .unwrap()
                    .is_err()
            );
            release.send(()).unwrap();
        });
    }
}
