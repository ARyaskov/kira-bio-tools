use std::fs::{self, File};
use std::io::{self, Read};
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, RecvTimeoutError, Sender};
use std::time::{Duration, Instant};

use serde::Deserialize;
use ureq::tls::{RootCerts, TlsConfig};
use ureq::{Agent, Body, SendBody, http::Response};
use url::{Host, Url};

use super::session::JobSession;
use super::{
    Cli, Config, Event, Marker, Outcome, assigned_jobs, published_result, result_file, run,
};

mod lease;
use lease::{Claim, Lease, Scheduler, Stage, lease_result};
mod preflight;
use preflight::Preflight;
mod windows;
use windows::WindowCache;

pub struct Remote {
    base: Url,
    authorization: String,
    wait_for_work: bool,
    identity: Option<(String, String)>,
}

#[derive(Deserialize)]
struct Assignment {
    #[serde(default)]
    stage: Option<String>,
    scheduling: Option<String>,
    #[serde(default)]
    persistent_alignment: bool,
    #[serde(default)]
    persistent_pileup: bool,
    #[serde(default)]
    sealed: bool,
    batch: String,
    alignment_batch: Option<String>,
    workers: usize,
    files: Vec<String>,
    tasks: Vec<usize>,
    completed: Vec<usize>,
    preflight: Option<Preflight>,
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

#[derive(Clone, Copy)]
struct Access<'a> {
    agent: &'a Agent,
    worker: &'a str,
    batch: &'a str,
    lease: Option<&'a Lease>,
    stop: &'a Arc<AtomicBool>,
}

impl<'a> Access<'a> {
    fn new(
        agent: &'a Agent,
        worker: &'a str,
        batch: &'a str,
        lease: Option<&'a Lease>,
        stop: &'a Arc<AtomicBool>,
    ) -> Self {
        Self {
            agent,
            worker,
            batch,
            lease,
            stop: lease.map_or(stop, |lease| &lease.stop),
        }
    }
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
            wait_for_work: false,
            identity: None,
        })
    }

    pub fn waiting(mut self, enabled: bool) -> Self {
        self.wait_for_work = enabled;
        self
    }

    pub fn identified(mut self, id: String, name: String) -> Self {
        self.identity = Some((id, name));
        self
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
        let result = self.run_batches(config, events, stop);
        if result.is_err() && stop.load(Ordering::Relaxed) {
            return Ok(Outcome::Stopped);
        }
        result
    }

    fn run_batches(
        &self,
        config: &Config,
        events: &Sender<Event>,
        stop: &Arc<AtomicBool>,
    ) -> Result<Outcome, String> {
        let agent = Agent::config_builder()
            .max_redirects(0)
            .proxy(None)
            .tls_config(
                TlsConfig::builder()
                    .root_certs(RootCerts::PlatformVerifier)
                    .build(),
            )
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
        std::thread::scope(|scope| {
            let (finished, done) = mpsc::channel();
            if let Some((id, name)) = &self.identity {
                let agent = agent.clone();
                scope.spawn(move || self.poll_presence(&agent, events, &done, id, name));
            }
            let result = self.process_batches(config, events, stop, &agent, &worker);
            drop(finished);
            result
        })
    }

    fn poll_presence(
        &self,
        agent: &Agent,
        events: &Sender<Event>,
        done: &Receiver<()>,
        id: &str,
        name: &str,
    ) {
        #[derive(Deserialize)]
        struct Online {
            online: usize,
        }
        let endpoint = format!("{}/v1/presence", self.base.as_str().trim_end_matches('/'));
        let mut previous = String::new();
        let mut registered = false;
        loop {
            let result = agent
                .post(&endpoint)
                .header("Authorization", &self.authorization)
                .header("X-Kira-Client-Id", id)
                .header("X-Kira-Client-Name", name)
                .config()
                .timeout_global(Some(Duration::from_secs(3)))
                .build()
                .send_empty()
                .and_then(success)
                .and_then(|mut reply| {
                    let bytes = reply.body_mut().with_config().limit(1024).read_to_vec()?;
                    Ok(serde_json::from_slice::<Online>(&bytes).ok())
                });
            let status = match result {
                Ok(Some(online)) => {
                    registered = true;
                    format!("{} connected", online.online)
                }
                Err(ureq::Error::StatusCode(409)) => "Client name in use".into(),
                Err(ureq::Error::StatusCode(404)) => "Online count unavailable".into(),
                Err(ureq::Error::StatusCode(401 | 403)) => "Server rejected token".into(),
                _ => "Server not connected".into(),
            };
            if status != previous {
                if events
                    .send(Event::Presence {
                        status: status.clone(),
                    })
                    .is_err()
                {
                    break;
                }
                previous = status;
            }
            if done.recv_timeout(Duration::from_secs(10)) != Err(RecvTimeoutError::Timeout) {
                break;
            }
        }
        if registered {
            let _ = agent
                .delete(&endpoint)
                .header("Authorization", &self.authorization)
                .header("X-Kira-Client-Id", id)
                .header("X-Kira-Client-Name", name)
                .config()
                .timeout_global(Some(Duration::from_secs(1)))
                .build()
                .call();
        }
    }

    fn process_batches(
        &self,
        config: &Config,
        events: &Sender<Event>,
        stop: &Arc<AtomicBool>,
        agent: &Agent,
        worker: &str,
    ) -> Result<Outcome, String> {
        if !self.wait_for_work {
            let assignment = self.assignment(agent, worker, config.worker_index, stop)?;
            let batch = assignment.batch.clone();
            let access = Access::new(agent, worker, &batch, None, stop);
            return self.process(config, events, &access, assignment);
        }
        let mut last_batch = None;
        loop {
            phase(events, "Waiting for work from coordinator".into());
            let assignment = loop {
                check_stop(stop).map_err(|error| error.to_string())?;
                match self.request_assignment(agent, worker, Some(Duration::from_secs(5))) {
                    Ok(bytes) => {
                        let assignment = Self::parse_assignment(&bytes, config.worker_index)?;
                        if !assignment.matches_batch(last_batch.as_deref()) {
                            break assignment;
                        }
                    }
                    Err(error) if coordinator_unavailable(&error) => {}
                    Err(error) => return Err(format!("Could not request assignment: {error}")),
                }
                pause(stop, 30).map_err(|error| error.to_string())?;
            };
            let batch = assignment.batch.clone();
            let access = Access::new(agent, worker, &batch, None, stop);
            let _ = events.send(Event::BatchStarted);
            match self.process(config, events, &access, assignment)? {
                Outcome::Completed => {
                    let _ = events.send(Event::BatchCompleted);
                    last_batch = Some(batch);
                }
                outcome => return Ok(outcome),
            }
        }
    }

    fn process(
        &self,
        config: &Config,
        events: &Sender<Event>,
        access: &Access<'_>,
        mut assignment: Assignment,
    ) -> Result<Outcome, String> {
        let Access {
            agent,
            worker,
            stop,
            ..
        } = *access;
        fs::create_dir_all(&config.jobs)
            .map_err(|error| format!("Create client work directory: {error}"))?;
        let workspace = tempfile::Builder::new()
            .prefix("solid-server-")
            .rand_bytes(16)
            .tempdir_in(&config.jobs)
            .map_err(|error| format!("Create temporary job directory: {error}"))?;
        let preflight = assignment.preflight()?.clone();
        phase(events, "Checking kira-bt and server job inputs".into());
        preflight.verify_version(config, workspace.path(), stop)?;
        if assignment.uses_leases() {
            return self.process_scheduled(config, events, access, workspace.path(), assignment);
        }
        let mut session = None;
        let mut alignment_inputs_checked = false;
        while assignment.stage.as_deref() == Some("alignment") {
            let batch = assignment.batch.clone();
            let access = Access::new(agent, worker, &batch, None, stop);
            let input = self.read_alignment_input(&access, workspace.path(), &preflight)?;
            if !alignment_inputs_checked {
                Preflight::verify_alignment(config, workspace.path(), stop)?;
                alignment_inputs_checked = true;
                log(events, "Verified alignment inputs and parameters".into());
            }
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
                cpu_percent: config.cpu_percent,
                ram_percent: config.ram_percent,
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
                self.align_and_upload(
                    &access,
                    &local,
                    events,
                    (task, input.jobs[task].pair_count),
                    assignment.persistent_alignment.then_some(&mut session),
                    |current, phase| progress(done + current, phase),
                )?;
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
                assignment = self.assignment(agent, worker, config.worker_index, stop)?;
                assignment.check_unchanged_preflight(&preflight)?;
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
        if let Some(session) = session {
            session.close(events)?;
        }
        let access = Access::new(agent, worker, &assignment.batch, None, stop);
        self.check_pileup_input(config, events, &access, workspace.path(), &assignment)?;
        log(
            events,
            format!("Server assigned pileup jobs {:?}", assignment.tasks),
        );
        fs::create_dir(workspace.path().join("results")).map_err(|error| error.to_string())?;
        for (index, name) in assignment
            .files
            .iter()
            .filter(|name| is_window_file(name))
            .enumerate()
        {
            phase(events, format!("Downloading window BAM {}", index + 1));
            self.download(
                &access,
                &format!("files/{name}"),
                &workspace.path().join(name),
            )?;
        }
        for task in &assignment.completed {
            phase(events, format!("Retrieving completed job {task}"));
            let path = result_file(workspace.path(), *task);
            self.download(&access, &format!("results/{task}"), &path)?;
            restore_result_extension(&path).map_err(|error| error.to_string())?;
        }

        let local = Config {
            executable: config.executable.clone(),
            jobs: workspace.path().to_owned(),
            reference: config.reference.clone(),
            index: config.index.clone(),
            worker_index: config.worker_index,
            workers: assignment.workers,
            cpu_percent: config.cpu_percent,
            ram_percent: config.ram_percent,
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
                &access,
                &format!("results/{task}"),
                &published_result(workspace.path(), *task)?,
            )?;
            log(events, format!("Server accepted pileup job {task}"));
        }
        Ok(Outcome::Completed)
    }

    fn read_alignment_input(
        &self,
        access: &Access<'_>,
        root: &Path,
        preflight: &Preflight,
    ) -> Result<AlignmentInput, String> {
        let temporary = tempfile::NamedTempFile::new_in(root).map_err(|error| error.to_string())?;
        self.download(access, "files/alignment.json", temporary.path())?;
        let manifest = preflight::read_manifest(temporary.path())?;
        let manifest = preflight.verify_manifest(manifest, true)?;
        let input: AlignmentInput = serde_json::from_value(manifest)
            .map_err(|error| format!("Invalid alignment manifest: {error}"))?;
        if input.version != 1 {
            return Err("Unsupported alignment manifest format".into());
        }
        temporary
            .persist(root.join("alignment.json"))
            .map_err(|error| format!("Could not publish alignment manifest: {error}"))?;
        Ok(input)
    }

    fn check_pileup_input(
        &self,
        config: &Config,
        events: &Sender<Event>,
        access: &Access<'_>,
        root: &Path,
        assignment: &Assignment,
    ) -> Result<(), String> {
        phase(events, "Checking pileup inputs and parameters".into());
        for name in assignment.files.iter().filter(|name| !is_window_file(name)) {
            self.download(access, &format!("files/{name}"), &root.join(name))?;
        }
        let preflight = assignment.preflight()?;
        preflight.verify_manifest(
            preflight::read_manifest(&root.join("manifest.json"))?,
            false,
        )?;
        preflight.verify_pileup_files(config, root, access.stop)?;
        log(events, "Verified pileup inputs and parameters".into());
        Ok(())
    }

    fn align_and_upload(
        &self,
        access: &Access<'_>,
        local: &Config,
        events: &Sender<Event>,
        (task, pairs): (usize, usize),
        session: Option<&mut Option<JobSession>>,
        progress: impl Fn(usize, String),
    ) -> Result<(), String> {
        let reads = [1, 2].map(|mate| {
            local
                .jobs
                .join("reads")
                .join(format!("{task:08}.R{mate}.fq.gz"))
        });
        let bam = local.jobs.join("aligned").join(format!("{task:08}.bam"));
        let result = (|| {
            progress(
                0,
                format!("Downloading read pairs for alignment job {task}"),
            );
            for (index, path) in reads.iter().enumerate() {
                self.download(
                    access,
                    &format!("alignment/reads/{task}/{}", index + 1),
                    path,
                )?;
            }
            check_stop(access.stop).map_err(|error| error.to_string())?;
            progress(0, format!("Aligning read pairs for job {task}"));
            let mut previous = 0;
            let mut on_progress = |marker| {
                if let Marker::Windows(current, target) = marker
                    && target == pairs
                    && current > previous
                    && current <= target
                {
                    previous = current;
                    progress(
                        current,
                        format!("Aligning job {task} · {current} of {target} read pairs"),
                    );
                }
            };
            if let Some(session) = session {
                if session.is_none() {
                    *session = Some(JobSession::start(local, events, access.stop)?);
                }
                if let Err(error) =
                    session
                        .as_mut()
                        .unwrap()
                        .execute(task, events, access.stop, on_progress)
                {
                    drop(session.take());
                    return Err(error);
                }
            } else {
                let mut child = super::spawn_cli(local, Cli::Align(task), events)?;
                if super::supervise(
                    &mut child,
                    local.worker_index,
                    events,
                    access.stop,
                    |marker| {
                        on_progress(marker);
                        None
                    },
                )? == Outcome::Stopped
                {
                    return Err("Alignment interrupted".into());
                }
            }
            phase(events, format!("Uploading aligned BAM for job {task}"));
            self.upload(access, &format!("alignment/results/{task}"), &bam)?;
            log(events, format!("Server accepted alignment job {task}"));
            Ok(())
        })();
        cleanup(reads.into_iter().chain([bam]), result)
    }

    fn process_scheduled(
        &self,
        config: &Config,
        events: &Sender<Event>,
        access: &Access<'_>,
        root: &Path,
        mut assignment: Assignment,
    ) -> Result<Outcome, String> {
        let instance = root
            .file_name()
            .and_then(|name| name.to_str())
            .ok_or("Invalid worker instance identifier")?;
        let local = Config {
            jobs: root.to_owned(),
            executable: config.executable.clone(),
            reference: config.reference.clone(),
            index: config.index.clone(),
            worker_index: config.worker_index,
            workers: assignment.workers,
            cpu_percent: config.cpu_percent,
            ram_percent: config.ram_percent,
            remote: None,
        };
        if assignment.stage.as_deref() == Some("alignment") {
            let mut session = None;
            let preflight = assignment.preflight()?.clone();
            let mut manifest = self.read_alignment_input(access, root, &preflight)?;
            Preflight::verify_alignment(&local, root, access.stop)?;
            log(events, "Verified alignment inputs and parameters".into());
            let scheduler = Scheduler {
                remote: self,
                agent: access.agent,
                worker: access.worker,
                instance,
                batch: access.batch,
                stage: Stage::Alignment,
            };
            loop {
                match scheduler.claim(access.stop)? {
                    Claim::Active(task) => {
                        scheduler.work(&task, events, access.stop, |lease| {
                            if !task.files.is_empty() {
                                return Err("Alignment claim contained unexpected files.".into());
                            }
                            let task_access = Access::new(
                                access.agent,
                                access.worker,
                                access.batch,
                                Some(lease),
                                access.stop,
                            );
                            if manifest.jobs.get(task.id).is_none() {
                                manifest =
                                    self.read_alignment_input(&task_access, root, &preflight)?;
                            }
                            let target = manifest
                                .jobs
                                .get(task.id)
                                .ok_or("The server assigned an unknown alignment job")?
                                .pair_count;
                            let _ = events.send(Event::Started {
                                genome: config
                                    .reference
                                    .file_name()
                                    .unwrap_or_default()
                                    .to_string_lossy()
                                    .into_owned(),
                                sample: manifest.sample.clone(),
                                total: target,
                                unit: "read pairs",
                            });
                            log(events, format!("Claimed alignment job {}", task.id));
                            self.align_and_upload(
                                &task_access,
                                &local,
                                events,
                                (task.id, target),
                                Some(&mut session),
                                |completed, phase| {
                                    let _ = events.send(Event::Progress {
                                        phase,
                                        completed,
                                        total: target,
                                        fraction: if target == 0 {
                                            1.0
                                        } else {
                                            completed as f32 / target as f32
                                        },
                                        unit: "read pairs",
                                    });
                                },
                            )
                        })?;
                    }
                    Claim::Wait | Claim::Finished => {
                        phase(events, "Waiting for read pairs or genomic windows".into());
                        assignment = self.assignment(
                            access.agent,
                            access.worker,
                            config.worker_index,
                            access.stop,
                        )?;
                        assignment.check_unchanged_preflight(&preflight)?;
                        if !assignment.uses_leases() || assignment.workers != local.workers {
                            return Err(
                                "The server changed the worker scheduling during this run.".into(),
                            );
                        }
                        if assignment.stage.is_none() {
                            if assignment.alignment_batch.as_deref() != Some(access.batch) {
                                return Err("The server's genomic windows belong to a different alignment batch.".into());
                            }
                            break;
                        }
                        if assignment.batch != access.batch {
                            return Err(
                                "The server's alignment batch changed during this run.".into()
                            );
                        }
                        pause(access.stop, 10).map_err(|error| error.to_string())?;
                    }
                }
            }
            if let Some(session) = session {
                session.close(events)?;
            }
        }
        self.process_scheduled_pileup(events, &local, access, instance, &assignment)
    }

    fn process_scheduled_pileup(
        &self,
        events: &Sender<Event>,
        config: &Config,
        access: &Access<'_>,
        instance: &str,
        assignment: &Assignment,
    ) -> Result<Outcome, String> {
        let access = Access::new(
            access.agent,
            access.worker,
            &assignment.batch,
            None,
            access.stop,
        );
        self.check_pileup_input(config, events, &access, &config.jobs, assignment)?;
        fs::create_dir_all(config.jobs.join("results")).map_err(|error| error.to_string())?;
        let scheduler = Scheduler {
            remote: self,
            agent: access.agent,
            worker: access.worker,
            instance,
            batch: access.batch,
            stage: Stage::Pileup,
        };
        let mut session = assignment
            .persistent_pileup
            .then(|| JobSession::pileup(config, events, access.stop))
            .transpose()?;
        let mut cache = WindowCache::new(&config.jobs);
        loop {
            match scheduler.claim(access.stop)? {
                Claim::Finished => {
                    if let Some(session) = session {
                        session.close(events)?;
                    }
                    return Ok(Outcome::Completed);
                }
                Claim::Wait => {
                    phase(events, "Waiting for remaining pileup jobs".into());
                    pause(access.stop, 10).map_err(|error| error.to_string())?;
                }
                Claim::Active(task) => {
                    scheduler.work(&task, events, access.stop, |lease| {
                        let task_access = Access::new(
                            access.agent,
                            access.worker,
                            access.batch,
                            Some(lease),
                            access.stop,
                        );
                        let result = (|| {
                            log(events, format!("Claimed pileup job {}", task.id));
                            cache.prepare(&task.files, events, |name, path| {
                                self.download(&task_access, &format!("files/{name}"), path)
                            })?;
                            if let Some(session) = &mut session {
                                let (sample, jobs) = super::jobs_for(config, Some(task.id))?;
                                let mut progress = super::Progress::new(jobs);
                                let _ = events.send(Event::Started {
                                    genome: config
                                        .reference
                                        .file_name()
                                        .unwrap_or_default()
                                        .to_string_lossy()
                                        .into_owned(),
                                    sample,
                                    total: progress.jobs.len(),
                                    unit: "pileup jobs",
                                });
                                session.execute(task.id, events, task_access.stop, |marker| {
                                    if let Some(event) = progress.accept(marker, &config.jobs) {
                                        let _ = events.send(event);
                                    }
                                })?;
                            } else if super::run_selected(
                                config,
                                events,
                                task_access.stop,
                                Some(task.id),
                            )? != Outcome::Completed
                            {
                                return Err("Pileup job interrupted".into());
                            }
                            phase(events, format!("Uploading result for job {}", task.id));
                            self.upload(
                                &task_access,
                                &format!("results/{}", task.id),
                                &published_result(&config.jobs, task.id)?,
                            )?;
                            log(events, format!("Server accepted pileup job {}", task.id));
                            Ok(())
                        })();
                        cleanup_pileup(&config.jobs, task.id, result)
                    })?;
                }
            }
        }
    }

    fn assignment(
        &self,
        agent: &Agent,
        worker: &str,
        index: usize,
        stop: &AtomicBool,
    ) -> Result<Assignment, String> {
        let bytes = transfer(stop, "request assignment", || {
            self.request_assignment(agent, worker, None)
        })?;
        Self::parse_assignment(&bytes, index)
    }

    fn request_assignment(
        &self,
        agent: &Agent,
        worker: &str,
        timeout: Option<Duration>,
    ) -> Result<Vec<u8>, ureq::Error> {
        let mut response = success(
            agent
                .get(format!("{worker}/assignment"))
                .header("Authorization", &self.authorization)
                .header("X-Kira-Solid-Scheduling", "lease-v1")
                .config()
                .timeout_global(timeout)
                .build()
                .call()?,
        )?;
        response
            .body_mut()
            .with_config()
            .limit(4 * 1024 * 1024)
            .read_to_vec()
    }

    fn parse_assignment(bytes: &[u8], index: usize) -> Result<Assignment, String> {
        let assignment: Assignment = serde_json::from_slice(bytes)
            .map_err(|error| format!("Invalid server assignment: {error}"))?;
        assignment.validate(index)?;
        assignment.preflight()?.validate()?;
        Ok(assignment)
    }

    fn upload(&self, access: &Access<'_>, route: &str, path: &Path) -> Result<(), String> {
        let Access {
            agent,
            worker,
            batch,
            lease,
            stop,
        } = *access;
        let compute_ms = if route.starts_with("results/") {
            File::open(path.with_extension("timing.json"))
                .ok()
                .and_then(|file| {
                    serde_json::from_reader::<_, serde_json::Value>(file.take(4096)).ok()
                })
                .and_then(|timing| timing["elapsed_ms"].as_u64())
        } else {
            None
        };
        let mut file = File::open(path).map_err(|error| error.to_string())?;
        let len = file.metadata().map_err(|error| error.to_string())?.len();
        let reply_timeout = Duration::from_secs(120 + len.div_ceil(4 << 20));
        let agent = agent.clone();
        let url = format!("{worker}/{route}");
        let lease = lease.cloned();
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
                let mut request = agent
                    .put(url.as_str())
                    .config()
                    .timeout_recv_response(Some(reply_timeout))
                    .timeout_per_read(Some(reply_timeout))
                    .build()
                    .header("Authorization", &authorization)
                    .header("X-Kira-Solid-Batch", &batch)
                    .header("Content-Length", len.to_string())
                    .header("Content-Type", "application/octet-stream");
                if let Some(compute_ms) = compute_ms {
                    request = request.header("X-Kira-Solid-Compute-Millis", compute_ms.to_string());
                }
                if let Some(lease) = &lease {
                    request = request.header("X-Kira-Solid-Lease", lease.token());
                }
                lease_result(
                    lease.as_ref(),
                    request
                        .send(SendBody::from_reader(&mut reader))
                        .and_then(success),
                )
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

    fn download(&self, access: &Access<'_>, route: &str, target: &Path) -> Result<u64, String> {
        let Access {
            agent,
            worker,
            batch,
            lease,
            stop,
        } = *access;
        check_stop(stop).map_err(|error| error.to_string())?;
        fs::create_dir_all(target.parent().unwrap()).map_err(|error| error.to_string())?;
        transfer(stop, "download job file", || {
            let mut request = agent
                .get(format!("{worker}/{route}"))
                .header("Authorization", &self.authorization)
                .header("X-Kira-Solid-Batch", batch);
            if let Some(lease) = lease {
                request = request.header("X-Kira-Solid-Lease", lease.token());
            }
            let response = lease_result(lease, request.call().and_then(success))?;
            let expected = response.body().content_length();
            if response.status().as_u16() != 200 {
                return Err(io::Error::other("Expected a complete file response").into());
            }
            let mut file = File::create(target)?;
            let mut reader = Cancellable {
                reader: response.into_body().into_reader(),
                stop,
            };
            let copied = io::copy(&mut reader, &mut file)?;
            if expected.is_some_and(|length| length != copied) {
                return Err(
                    io::Error::new(io::ErrorKind::UnexpectedEof, "Incomplete job file").into(),
                );
            }
            Ok(copied)
        })
    }
}

impl Assignment {
    fn matches_batch(&self, previous: Option<&str>) -> bool {
        previous.is_some_and(|id| id == self.batch || self.alignment_batch.as_deref() == Some(id))
    }
    fn preflight(&self) -> Result<&Preflight, String> {
        self.preflight.as_ref().ok_or_else(|| {
            "The server job has no input verification metadata. Ask the operator to update kira-bt and prepare or export the batch again.".into()
        })
    }

    fn check_unchanged_preflight(&self, previous: &Preflight) -> Result<(), String> {
        let current = self.preflight()?;
        let unchanged = if self.stage.is_some() {
            current == previous
        } else {
            current.same_reference_and_version(previous)
        };
        if !unchanged {
            return Err("The server changed SOLID inputs or parameters during this run. Contact the operator before restarting the task.".into());
        }
        Ok(())
    }

    fn uses_leases(&self) -> bool {
        self.scheduling.as_deref() == Some("lease")
    }

    fn validate(&self, worker: usize) -> Result<(), String> {
        if worker >= self.workers
            || self.batch.is_empty()
            || !self
                .batch
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-')
            || self
                .scheduling
                .as_deref()
                .is_some_and(|mode| !matches!(mode, "lease" | "static" | "weighted"))
            || (self.scheduling.as_deref() == Some("weighted") && self.stage.is_some())
            || (self.uses_leases()
                && (!self.tasks.is_empty()
                    || !self.completed.is_empty()
                    || (self.stage.is_none()
                        && (self.files.iter().any(|name| is_window_file(name))
                            || !self.files.iter().any(|name| name == "manifest.json")
                            || !self.files.iter().any(|name| name == "header.sam")))))
            || match self.stage.as_deref() {
                Some("alignment") => self.files != ["alignment.json"],
                None => !self.files.iter().all(|name| is_job_file(name)),
                Some(_) => true,
            }
            || self.tasks.windows(2).any(|pair| pair[0] >= pair[1])
            || (self.scheduling.as_deref() != Some("weighted")
                && self.tasks.iter().any(|task| task % self.workers != worker))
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
    matches!(path, "manifest.json" | "header.sam" | "ploidy.txt") || is_window_file(path)
}

fn is_window_file(path: &str) -> bool {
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

fn cleanup(
    files: impl IntoIterator<Item = std::path::PathBuf>,
    result: Result<(), String>,
) -> Result<(), String> {
    let mut cleanup_error = None;
    for path in files {
        if let Err(error) = fs::remove_file(&path)
            && error.kind() != io::ErrorKind::NotFound
        {
            cleanup_error = Some(format!("Could not remove {}: {error}", path.display()));
        }
    }
    result.and(cleanup_error.map_or(Ok(()), Err))
}

fn success(response: Response<Body>) -> Result<Response<Body>, ureq::Error> {
    if response.status().is_success() {
        Ok(response)
    } else {
        Err(ureq::Error::StatusCode(response.status().as_u16()))
    }
}

fn coordinator_unavailable(error: &ureq::Error) -> bool {
    match error {
        ureq::Error::StatusCode(502..=504)
        | ureq::Error::Timeout(_)
        | ureq::Error::ConnectionFailed => true,
        ureq::Error::Io(error) => matches!(
            error.kind(),
            io::ErrorKind::ConnectionRefused
                | io::ErrorKind::ConnectionReset
                | io::ErrorKind::ConnectionAborted
                | io::ErrorKind::NetworkUnreachable
                | io::ErrorKind::HostUnreachable
                | io::ErrorKind::TimedOut
                | io::ErrorKind::UnexpectedEof
        ),
        _ => false,
    }
}

fn transfer<T>(
    stop: &AtomicBool,
    operation: &str,
    mut request: impl FnMut() -> Result<T, ureq::Error>,
) -> Result<T, String> {
    let deadline = Instant::now() + Duration::from_secs(60);
    let mut delay = 5;
    loop {
        check_stop(stop).map_err(|error| error.to_string())?;
        match request() {
            Ok(value) => return Ok(value),
            Err(ureq::Error::StatusCode(410)) => {
                return Err("The server's FASTQ preparation was interrupted. Ask the operator to prepare the batch in a new directory and restart the server.".into());
            }
            Err(
                ureq::Error::Io(_)
                | ureq::Error::ConnectionFailed
                | ureq::Error::Timeout(_)
                | ureq::Error::StatusCode(502..=504),
            ) if Instant::now() + Duration::from_millis(100 * delay as u64) < deadline => {
                pause(stop, delay).map_err(|error| error.to_string())?;
                delay = (2 * delay).min(50);
            }
            Err(error) => return Err(format!("Could not {operation}: {error}")),
        }
    }
}

fn pause(stop: &AtomicBool, intervals: usize) -> io::Result<()> {
    for _ in 0..intervals {
        check_stop(stop)?;
        std::thread::sleep(Duration::from_millis(100));
    }
    Ok(())
}

fn restore_result_extension(path: &Path) -> io::Result<()> {
    let mut prefix = [0; 5];
    File::open(path)?.read_exact(&mut prefix)?;
    if prefix == *b"BCF\x02\x02" {
        fs::rename(path, path.with_extension("bcf"))?;
    }
    Ok(())
}

fn cleanup_pileup(root: &Path, task: usize, result: Result<(), String>) -> Result<(), String> {
    let path = result_file(root, task);
    cleanup(
        [
            path.with_extension("timing.json"),
            path.with_extension("bcf"),
            path,
        ],
        result,
    )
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
    fn pileup_results_resolve_after_execution_and_clean_up_both_formats() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        fs::create_dir(root.join("results")).unwrap();
        let vcf = result_file(root, 17);
        let bcf = vcf.with_extension("bcf");
        let timing = vcf.with_extension("timing.json");
        assert!(published_result(root, 17).is_err());
        fs::write(&vcf, b"##fileformat=VCFv4.2\n").unwrap();
        restore_result_extension(&vcf).unwrap();
        assert_eq!(published_result(root, 17).unwrap(), vcf);
        fs::write(&bcf, b"").unwrap();
        assert!(published_result(root, 17).is_err());
        fs::write(&bcf, b"BCF\x02\x02").unwrap();
        assert_eq!(published_result(root, 17).unwrap(), bcf);
        fs::write(&timing, b"{}").unwrap();
        cleanup_pileup(root, 17, Ok(())).unwrap();
        assert!(!vcf.exists() && !bcf.exists() && !timing.exists());
        fs::write(&vcf, b"BCF\x02\x02").unwrap();
        restore_result_extension(&vcf).unwrap();
        assert_eq!(published_result(root, 17).unwrap(), bcf);
        fs::write(&timing, b"{}").unwrap();
        assert_eq!(
            cleanup_pileup(root, 17, Err("interrupted".into())).unwrap_err(),
            "interrupted"
        );
        assert!(!bcf.exists() && !timing.exists());
    }

    #[test]
    fn assignment_preserves_legacy_static_scheduling_and_validates_lease_mode() {
        let mut assignment = serde_json::json!({
            "stage": "alignment",
            "batch": "batch",
            "workers": 2,
            "files": ["alignment.json"],
            "tasks": [1, 3],
            "completed": [1],
        });
        let read = |assignment: &serde_json::Value| {
            serde_json::from_value::<Assignment>(assignment.clone()).unwrap()
        };
        let legacy = read(&assignment);
        assert!(legacy.validate(1).is_ok());
        assert!(!legacy.persistent_alignment);

        assignment["scheduling"] = "static".into();
        assignment["persistent_alignment"] = true.into();
        let static_session = read(&assignment);
        assert!(static_session.validate(1).is_ok());
        assert!(static_session.persistent_alignment);
        assert!(!static_session.uses_leases());

        assignment["scheduling"] = "lease".into();
        assert!(read(&assignment).validate(1).is_err());
        assignment["tasks"] = serde_json::json!([]);
        assignment["completed"] = serde_json::json!([]);
        let leased = read(&assignment);
        assert!(leased.validate(1).is_ok());
        assert!(leased.uses_leases());
    }

    #[test]
    fn weighted_assignment_allows_non_modulo_pileup_jobs() {
        let mut assignment = serde_json::json!({
            "scheduling": "weighted",
            "batch": "batch",
            "workers": 2,
            "files": ["manifest.json", "header.sam"],
            "tasks": [0, 3],
            "completed": [],
        });
        let read = |assignment: &serde_json::Value| {
            serde_json::from_value::<Assignment>(assignment.clone()).unwrap()
        };
        assert!(read(&assignment).validate(0).is_ok());
        assignment["scheduling"] = "static".into();
        assert!(read(&assignment).validate(0).is_err());
        assignment["scheduling"] = "weighted".into();
        assignment["stage"] = "alignment".into();
        assignment["files"] = serde_json::json!(["alignment.json"]);
        assert!(read(&assignment).validate(0).is_err());
    }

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
                    .send(remote.upload(
                        &Access::new(&agent, &url, "batch", None, &flag),
                        "upload",
                        &archive,
                    ))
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
