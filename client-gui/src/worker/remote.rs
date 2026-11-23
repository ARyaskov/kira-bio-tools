use std::fs::{self, File};
use std::io::{self, Read};
use std::path::Path;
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
    batch: String,
    workers: usize,
    files: Vec<String>,
    tasks: Vec<usize>,
    completed: Vec<usize>,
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
        stop: &AtomicBool,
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
        stop: &AtomicBool,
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
        let mut response = checked_response(
            agent
                .get(format!("{worker}/assignment"))
                .header("Authorization", &self.authorization)
                .call(),
            "request assignment",
        )?;
        let bytes = response
            .body_mut()
            .with_config()
            .limit(4 * 1024 * 1024)
            .read_to_vec()
            .map_err(|error| format!("Read assignment: {error}"))?;
        let assignment: Assignment = serde_json::from_slice(&bytes)
            .map_err(|error| format!("Invalid server assignment: {error}"))?;
        assignment.validate(config.worker_index)?;
        log(
            events,
            format!("Server assigned contig jobs {:?}", assignment.tasks),
        );

        fs::create_dir_all(&config.jobs)
            .map_err(|error| format!("Create client work directory: {error}"))?;
        let workspace = tempfile::Builder::new()
            .prefix("solid-server-")
            .tempdir_in(&config.jobs)
            .map_err(|error| format!("Create temporary job directory: {error}"))?;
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
            let file = File::open(result_path(workspace.path(), *task))
                .map_err(|error| error.to_string())?;
            let len = file.metadata().map_err(|error| error.to_string())?.len();
            let mut reader = Cancellable { reader: file, stop };
            checked_response(
                agent
                    .put(format!("{worker}/results/{task}"))
                    .header("Authorization", &self.authorization)
                    .header("X-Kira-Solid-Batch", &assignment.batch)
                    .header("Content-Type", "text/plain")
                    .header("Content-Length", len.to_string())
                    .send(SendBody::from_reader(&mut reader)),
                "upload VCF result",
            )?;
            log(events, format!("Server accepted contig job {task}"));
        }
        Ok(Outcome::Completed)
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
        let response = checked_response(
            agent
                .get(url)
                .header("Authorization", &self.authorization)
                .header("X-Kira-Solid-Batch", batch)
                .call(),
            "download job file",
        )?;
        fs::create_dir_all(target.parent().unwrap()).map_err(|error| error.to_string())?;
        let mut file = File::create(target).map_err(|error| error.to_string())?;
        let mut reader = Cancellable {
            reader: response.into_body().into_reader(),
            stop,
        };
        io::copy(&mut reader, &mut file).map_err(|error| format!("Download job file: {error}"))?;
        Ok(())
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
            || !self.files.iter().all(|name| is_job_file(name))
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

fn checked_response(
    response: Result<Response<Body>, ureq::Error>,
    operation: &str,
) -> Result<Response<Body>, String> {
    let response = response.map_err(|error| format!("Could not {operation}: {error}"))?;
    if !response.status().is_success() {
        return Err(format!(
            "Could not {operation}: HTTP {}",
            response.status().as_u16()
        ));
    }
    Ok(response)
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
}
