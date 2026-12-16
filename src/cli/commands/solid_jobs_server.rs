use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read, Seek, Write};
use std::net::SocketAddr;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::OnceLock;
use std::time::{Duration, Instant};

use anyhow::{Context, Result, ensure};
use serde::Serialize;
use subtle::ConstantTimeEq;
use tempfile::NamedTempFile;
use tiny_http::{Header, Method, Request, Response, ResponseBox, Server, StatusCode};

use super::{
    HEADER_NAME, MANIFEST_NAME, PLOIDY_NAME, PloidyInput, Preflight, RESULTS_NAME, ResultBatch,
    collect, copy_vcf_records, load_jobs, new_batch_id, result_path, validate_window, window_path,
    worker_assignments,
};

use super::timing::{self, JobTiming, TimingSource};

const BATCH_NAME: &str = "server-batch-id";
const MAX_RESULT_BYTES: u64 = 4 * (1 << 30);
const MAX_WORKERS: usize = 256;

#[path = "solid_alignment_server.rs"]
mod alignment;

#[path = "solid_job_leases.rs"]
mod leases;
use leases::LeaseQueue;
#[path = "solid_job_verification.rs"]
mod verification;
use verification::{Decision, Policy, Verification};
#[path = "solid_web_workers.rs"]
mod web;
use web::{Presence, WebBatch};
#[path = "solid_browser_window.rs"]
mod browser_window;
use browser_window::BrowserWindow;

struct PileupTask {
    contig: Option<Vec<u8>>,
    range: Option<(u64, u64)>,
    windows: Vec<String>,
}

struct WindowInput {
    path: PathBuf,
    static_workers: BTreeSet<usize>,
}

struct AlignmentOrigin {
    batch: String,
    ploidy: PloidyInput,
    manifest_sha256: Option<String>,
}

#[derive(Serialize)]
struct Assignment<'a> {
    batch: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    alignment_batch: Option<&'a str>,
    workers: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    scheduling: Option<&'static str>,
    files: Vec<&'a str>,
    tasks: &'a [usize],
    completed: Vec<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    preflight: Option<&'a Preflight>,
}

struct Progress {
    leases: Option<LeaseQueue>,
    assignment_started: BTreeMap<usize, Instant>,
    complete: Vec<bool>,
    header: Option<Vec<u8>>,
    published: bool,
    verification: Option<Verification>,
}

struct Batch {
    root: PathBuf,
    output: PathBuf,
    identifier: String,
    alignment_batch: Option<String>,
    preflight: Option<Preflight>,
    authorization: String,
    sample: String,
    collect_metrics: bool,
    results: ResultBatch,
    tasks: Vec<PileupTask>,
    windows: BTreeMap<String, WindowInput>,
    shared_files: BTreeMap<&'static str, PathBuf>,
    shards: Vec<Vec<usize>>,
    progress: Mutex<Progress>,
    browser: Option<BrowserWindow>,
    _coordinator: Option<File>,
}

pub(super) enum BrowserOptions {
    Checksums {
        site: PathBuf,
        input: PathBuf,
    },
    Window {
        site: PathBuf,
        task: usize,
        reference: PathBuf,
    },
}

pub(super) fn serve(
    root: PathBuf,
    output: PathBuf,
    listen: SocketAddr,
    workers: usize,
    token: String,
    static_alignment: bool,
    alignment_lease_seconds: u64,
    verify_percent: Option<u8>,
    advertise_lan: Option<&str>,
    browser: Option<BrowserOptions>,
) -> Result<()> {
    ensure!(
        (1..=MAX_WORKERS).contains(&workers),
        "worker count must be within 1..={MAX_WORKERS}"
    );
    ensure!(
        !token.is_empty() && token.bytes().all(|byte| byte.is_ascii_graphic()),
        "SOLID server token must contain printable ASCII without spaces"
    );
    let mut service = Service::open(
        root,
        output,
        workers,
        token,
        (!static_alignment).then(|| Duration::from_secs(alignment_lease_seconds)),
        verify_percent,
    )?;
    match browser {
        Some(BrowserOptions::Checksums { site, input }) => {
            service.web = Some(WebBatch::open(site, &input)?);
        }
        Some(BrowserOptions::Window {
            site,
            task,
            reference,
        }) => {
            let batch = service
                .pileup
                .get_mut()
                .context("browser windows require a centrally exported SOLID pileup batch")?;
            batch.enable_browser_window(site, task, &reference)?;
        }
        None => {}
    }
    let server =
        Server::http(listen).map_err(|error| anyhow::anyhow!("bind SOLID job server: {error}"))?;
    if let Some(endpoint) = advertise_lan {
        advertise(endpoint)?;
    }
    eprintln!("SOLID job server listening on {}", server.server_addr());
    std::thread::scope(|scope| {
        for _ in 1..workers.saturating_add(4) {
            scope.spawn(|| serve_requests(&server, &service));
        }
        serve_requests(&server, &service)
    });
    Ok(())
}

fn advertise(endpoint: &str) -> Result<()> {
    use std::net::{SocketAddrV4, UdpSocket};

    let authority = endpoint.trim_end_matches('/').strip_prefix("https://");
    let address = authority
        .and_then(|authority| authority.parse::<SocketAddrV4>().ok())
        .context("--advertise-lan expects https://LAN-IPv4:port")?;
    ensure!(
        address.ip().is_private() && address.port() != 0,
        "--advertise-lan requires a private IPv4 address and nonzero HTTPS port"
    );
    let socket = UdpSocket::bind("0.0.0.0:39020").context("bind SOLID LAN discovery UDP 39020")?;
    let reply = format!("kira-solid-server/1 https://{address}");
    std::thread::spawn(move || {
        let mut packet = [0; 256];
        while let Ok((size, peer)) = socket.recv_from(&mut packet) {
            if &packet[..size] == b"kira-solid-discover/1" {
                let _ = socket.send_to(reply.as_bytes(), peer);
            }
        }
    });
    eprintln!("SOLID LAN discovery advertises https://{address} on UDP 39020");
    Ok(())
}

struct Service {
    alignment: Option<alignment::AlignmentBatch>,
    pileup: OnceLock<Batch>,
    merge: Mutex<Merge>,
    verification: Option<Policy>,
    authorization: String,
    presence: Mutex<Presence>,
    web: Option<WebBatch>,
    _coordinator: File,
}

#[derive(Default)]
struct Merge {
    failures: u32,
    retry_after: Option<Instant>,
}

impl Service {
    fn open(
        root: PathBuf,
        output: PathBuf,
        workers: usize,
        token: String,
        lease_ttl: Option<Duration>,
        verify_percent: Option<u8>,
    ) -> Result<Self> {
        let coordinator = lock_coordinator(&root)?;
        let authorization = format!("Bearer {token}");
        let verification = Policy::open(&root, verify_percent, workers, lease_ttl.is_some())?;
        let pileup = OnceLock::new();
        let alignment = if root.join("alignment.json").try_exists()? {
            Some(alignment::AlignmentBatch::open(
                root, output, workers, token, lease_ttl,
            )?)
        } else {
            let _ = pileup.set(Batch::open(
                root,
                output,
                workers,
                token,
                lease_ttl,
                None,
                verification.as_ref(),
            )?);
            None
        };
        Ok(Self {
            alignment,
            pileup,
            merge: Mutex::default(),
            verification,
            authorization,
            presence: Mutex::default(),
            web: None,
            _coordinator: coordinator,
        })
    }

    fn route(&self, request: &mut Request) -> Result<ResponseBox> {
        if request.url() == "/v1/presence" {
            let supplied = header(request, "Authorization").unwrap_or_default();
            if !bool::from(supplied.as_bytes().ct_eq(self.authorization.as_bytes())) {
                return Ok(text(401, "authentication required"));
            }
            return web::presence(request, &self.presence, web::Scope::Native);
        }
        if let Some(batch) = &self.web
            && let Some(reply) = batch.route(request, &self.presence)?
        {
            return Ok(reply);
        }
        if let Some(batch) = self.pileup.get()
            && let Some(browser) = &batch.browser
            && let Some(reply) = browser.route(batch, request, &self.presence)?
        {
            return Ok(reply);
        }
        if let Some(alignment) = &self.alignment
            && (self.pileup.get().is_none()
                || request.url().contains("/alignment/")
                || request.url().ends_with("/files/alignment.json"))
        {
            let reply = alignment.route(request)?;
            if reply.status_code() == StatusCode(200)
                && request.url().ends_with("/assignment")
                && self.merge.try_lock().is_ok_and(|merge| merge.failures >= 3)
            {
                return Ok(text(
                    500,
                    "could not assemble aligned shards, see server log",
                ));
            }
            return Ok(reply);
        }
        self.pileup
            .get()
            .context("missing SOLID batch")?
            .route(request)
    }

    fn advance(&self) -> Result<()> {
        if let Some(alignment) = &self.alignment
            && self.pileup.get().is_none()
            && alignment.complete()
            && let Ok(mut merge) = self.merge.try_lock()
            && self.pileup.get().is_none()
            && merge.failures < 3
            && merge.retry_after.is_none_or(|next| next <= Instant::now())
        {
            match alignment.pileup(self.verification.as_ref()) {
                Ok(batch) => {
                    let _ = self.pileup.set(batch);
                }
                Err(error) => {
                    merge.failures += 1;
                    merge.retry_after = Some(Instant::now() + Duration::from_secs(10));
                    return Err(error);
                }
            }
        }
        if let Some(batch) = self.pileup.get() {
            batch.collect_if_complete(&mut batch.progress.lock().unwrap())?;
        }
        Ok(())
    }
}

fn lock_coordinator(root: &Path) -> Result<File> {
    let lock = OpenOptions::new()
        .create(true)
        .truncate(false)
        .write(true)
        .open(root.join("server-coordinator.lock"))?;
    lock.try_lock()
        .with_context(|| format!("lock SOLID coordinator for {}", root.display()))?;
    Ok(lock)
}

fn serve_requests(server: &Server, service: &Service) {
    for mut request in server.incoming_requests() {
        let reply = match service.route(&mut request) {
            Ok(reply) => reply,
            Err(error) => {
                eprintln!("SOLID job server request failed: {error:#}");
                text(500, "SOLID job server request failed")
            }
        };
        let advance = reply.status_code() == StatusCode(204)
            || (reply.status_code() == StatusCode(200)
                && request.method() == &Method::Put
                && request.url().starts_with("/v1/web/chunk/")
                && service
                    .pileup
                    .get()
                    .is_some_and(|batch| batch.browser.is_some()))
            || (service.pileup.get().is_none()
                && reply.status_code() == StatusCode(200)
                && request.url().ends_with("/assignment"));
        if let Err(error) = request.respond(reply) {
            eprintln!("SOLID job server response failed: {error}");
        }
        if advance && let Err(error) = service.advance() {
            eprintln!("SOLID job server could not assemble the final VCF: {error:#}");
        }
    }
}

impl Batch {
    fn open(
        root: PathBuf,
        output: PathBuf,
        workers: usize,
        token: String,
        lease_ttl: Option<Duration>,
        origin: Option<AlignmentOrigin>,
        policy: Option<&Policy>,
    ) -> Result<Self> {
        let coordinator = if origin.is_some() {
            Some(lock_coordinator(&root)?)
        } else {
            None
        };
        let (manifest, sam_header, preflight) = load_jobs(&root)?;
        if let Some(origin) = &origin {
            ensure!(
                manifest.alignment_manifest_sha256 == origin.manifest_sha256,
                "SOLID pileup manifest does not match its sealed alignment manifest"
            );
            ensure!(
                origin.ploidy.is_legacy() || manifest.ploidy == origin.ploidy,
                "SOLID pileup ploidy does not match its alignment batch"
            );
        }
        let alignment_batch = origin.map(|origin| origin.batch);
        let lease_ttl = lease_ttl.filter(|_| alignment_batch.is_some() || manifest.version >= 2);
        ensure!(
            policy.is_none() || lease_ttl.is_some(),
            "SOLID verification requires leased coordinate ranges"
        );
        ensure!(
            root.join(RESULTS_NAME).is_dir(),
            "missing SOLID results directory"
        );
        let mut shared_files = BTreeMap::from([
            (MANIFEST_NAME, root.join(MANIFEST_NAME)),
            (HEADER_NAME, root.join(HEADER_NAME)),
        ]);
        if manifest.has_ploidy_file {
            shared_files.insert(PLOIDY_NAME, root.join(PLOIDY_NAME));
        }
        let mut shards = vec![Vec::new(); workers];
        let mut tasks = Vec::with_capacity(manifest.jobs.len());
        let mut windows = BTreeMap::new();
        let results = ResultBatch::load(&root)?;
        let mut progress = Progress {
            leases: None,
            assignment_started: BTreeMap::new(),
            complete: vec![false; manifest.jobs.len()],
            header: None,
            published: false,
            verification: None,
        };
        let assignments = worker_assignments(&manifest.jobs, workers);
        for (task, (job, worker)) in manifest.jobs.iter().zip(assignments).enumerate() {
            shards[worker].push(task);
            let name = job.ref_id.map(|id| {
                let (name, _) = sam_header.reference_sequences().get_index(id).unwrap();
                let bytes: &[u8] = name.as_ref();
                bytes.to_vec()
            });
            let path = result_path(&root, task);
            if results.valid(task, &path)? {
                let header = validate_result(
                    &File::open(path)?,
                    name.as_deref(),
                    job.range,
                    &manifest.sample,
                    manifest.settings.collect_metrics
                        && !super::browser_counts(&root, task).exists(),
                )
                .with_context(|| format!("invalid existing SOLID job result {task}"))?;
                progress.record(task, header)?;
            }
            let mut inputs = Vec::with_capacity(job.windows.len());
            for window in &job.windows {
                let reference = job.ref_id.context("window without an assigned contig")?;
                let path = window_path(
                    &root,
                    manifest.settings.bam_markdup,
                    reference,
                    window.index,
                );
                let file = format!("w_{reference}_{}.bam", window.index);
                let relative = if manifest.settings.bam_markdup {
                    format!("coordinate/{file}")
                } else {
                    file
                };
                let input = match windows.entry(relative.clone()) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        validate_window(&path, window)?;
                        entry.insert(WindowInput {
                            path,
                            static_workers: BTreeSet::new(),
                        })
                    }
                };
                input.static_workers.insert(worker);
                inputs.push(relative);
            }
            tasks.push(PileupTask {
                contig: name,
                range: job.range,
                windows: inputs,
            });
        }
        let identifier = batch_id(&root)?;
        if let Some(policy) = policy {
            let verification =
                Verification::open(&root, &identifier, results.clone(), policy, tasks.len())?;
            for (task, input) in tasks.iter().enumerate() {
                if !verification.sampled(task) {
                    continue;
                }
                for vote in verification.votes(task) {
                    validate_result(
                        &File::open(&vote.path)?,
                        input.contig.as_deref(),
                        input.range,
                        &manifest.sample,
                        manifest.settings.collect_metrics
                            && !super::browser_counts(&root, task).exists(),
                    )
                    .with_context(|| {
                        format!("invalid saved SOLID verification vote for range {task}")
                    })?;
                }
                let destination = result_path(&root, task);
                if let Decision::Winner(winner) = verification.decision(task) {
                    verification.publish(&results, task, winner, &destination)?;
                    timing::publish_replica(&root, task, verification.votes(task)[winner].worker);
                    let header = validate_result(
                        &File::open(result_path(&root, task))?,
                        input.contig.as_deref(),
                        input.range,
                        &manifest.sample,
                        manifest.settings.collect_metrics
                            && !super::browser_counts(&root, task).exists(),
                    )?;
                    progress.record(task, header)?;
                } else {
                    ensure!(
                        !progress.complete[task],
                        "verified SOLID range {task} has a saved VCF without a majority of votes"
                    );
                }
            }
            progress.verification = Some(verification);
        }
        if let Some(ttl) = lease_ttl {
            let inputs: BTreeMap<_, _> = windows
                .iter()
                .enumerate()
                .map(|(id, (name, input))| {
                    let bytes = input.path.metadata().map_or(0, |metadata| metadata.len());
                    (name.as_str(), (id, bytes))
                })
                .collect();
            let task_inputs = tasks
                .iter()
                .map(|task| {
                    task.windows
                        .iter()
                        .map(|name| inputs[name.as_str()])
                        .collect()
                })
                .collect();
            let mut runnable = progress.complete.clone();
            if let Some(verification) = &progress.verification {
                for (task, done) in runnable.iter_mut().enumerate() {
                    *done |= verification.disagreement(task);
                }
            }
            let mut queue = LeaseQueue::for_pileup(workers, ttl, &runnable, task_inputs);
            if let Some(verification) = &progress.verification {
                for task in 0..tasks.len() {
                    for vote in verification.votes(task) {
                        queue.restore_receipt(task, vote.worker, vote.token.clone());
                    }
                }
            }
            progress.leases = Some(queue);
        }
        if output.try_exists()? && progress.complete.iter().all(|&done| done) {
            collect(&root, &output)?;
            progress.published = true;
        }
        let batch = Self {
            root,
            output,
            identifier,
            alignment_batch,
            preflight,
            authorization: format!("Bearer {token}"),
            sample: manifest.sample,
            collect_metrics: manifest.settings.collect_metrics,
            results,
            tasks,
            windows,
            shared_files,
            shards,
            progress: Mutex::new(progress),
            browser: None,
            _coordinator: coordinator,
        };
        batch.collect_if_complete(&mut batch.progress.lock().unwrap())?;
        Ok(batch)
    }

    fn collect_if_complete(&self, progress: &mut Progress) -> Result<()> {
        if let Some(verification) = &progress.verification {
            for (task, input) in self.tasks.iter().enumerate() {
                if !progress.complete[task]
                    && let Decision::Winner(winner) = verification.decision(task)
                {
                    let destination = result_path(&self.root, task);
                    let candidate = &verification.votes(task)[winner].path;
                    let header = validate_result(
                        &File::open(candidate)?,
                        input.contig.as_deref(),
                        input.range,
                        &self.sample,
                        self.collect_metrics && !super::browser_counts(&self.root, task).exists(),
                    )?;
                    ensure!(
                        progress
                            .header
                            .as_ref()
                            .is_none_or(|known| *known == header),
                        "SOLID verification majority header for range {task} differs from the batch"
                    );
                    verification.publish(&self.results, task, winner, &destination)?;
                    timing::publish_replica(
                        &self.root,
                        task,
                        verification.votes(task)[winner].worker,
                    );
                    choose_header(&mut progress.header, task, header)?;
                    progress.complete[task] = true;
                }
            }
        }
        if !progress.published && progress.complete.iter().all(|&done| done) {
            collect(&self.root, &self.output).context("collect distributed SOLID VCF")?;
            progress.published = true;
            eprintln!("SOLID job server collected {}", self.output.display());
        }
        Ok(())
    }

    fn route(&self, request: &mut Request) -> Result<ResponseBox> {
        let supplied = header(request, "Authorization").unwrap_or_default();
        if !bool::from(supplied.as_bytes().ct_eq(self.authorization.as_bytes())) {
            return Ok(text(401, "authentication required"));
        }
        let Some((worker, route)) = request
            .url()
            .strip_prefix("/v1/workers/")
            .and_then(|path| path.split_once('/'))
            .and_then(|(worker, route)| Some((worker.parse::<usize>().ok()?, route)))
        else {
            return Ok(text(404, "unknown SOLID endpoint"));
        };
        let Some(shard) = self.shards.get(worker) else {
            return Ok(text(404, "unknown SOLID worker index"));
        };
        if route == "assignment" {
            if *request.method() != Method::Get {
                return Ok(text(405, "assignment requires GET"));
            }
            if self.progress.lock().unwrap().leases.is_some()
                && header(request, "X-Kira-Solid-Scheduling") != Some("lease-v1")
            {
                return Ok(text(
                    426,
                    "Update the SOLID client for leased jobs or restart the server with --static-alignment.",
                ));
            }
            return self.assignment(shard);
        }
        if header(request, "X-Kira-Solid-Batch") != Some(self.identifier.as_str()) {
            return Ok(text(409, "SOLID batch has changed; refresh the assignment"));
        }
        if let Some(action) = route.strip_prefix("pileup/") {
            let mut progress = self.progress.lock().unwrap();
            if action == "claim" && progress.leases.is_some() {
                self.collect_if_complete(&mut progress)?;
            }
            let finished = progress.published;
            let disagreement = progress
                .verification
                .as_ref()
                .and_then(Verification::first_disagreement);
            if let Some(queue) = &mut progress.leases {
                return queue.endpoint(request, worker, action, finished, disagreement, |task| {
                    self.tasks[task].windows.clone()
                });
            }
            return Ok(text(404, "unknown pileup operation"));
        }
        if let Some(file) = route.strip_prefix("files/") {
            if *request.method() != Method::Get {
                return Ok(text(405, "file download requires GET"));
            }
            if let Some(path) = self.shared_files.get(file) {
                return download(path);
            }
            let Some(input) = self.windows.get(file) else {
                return Ok(text(404, "unknown window"));
            };
            let progress = self.progress.lock().unwrap();
            if let Some(queue) = &progress.leases {
                let Some(task) = queue.active_task(
                    worker,
                    header(request, "X-Kira-Solid-Lease"),
                    Instant::now(),
                ) else {
                    return Ok(text(412, "SOLID lease expired or replaced"));
                };
                if !self.tasks[task].windows.iter().any(|name| name == file) {
                    return Ok(text(404, "file is outside the assignment"));
                }
            } else if !input.static_workers.contains(&worker) {
                return Ok(text(404, "file is outside the assignment"));
            }
            drop(progress);
            return download(&input.path);
        }
        let Some(task) = route
            .strip_prefix("results/")
            .and_then(|task| task.parse::<usize>().ok())
        else {
            return Ok(text(404, "unknown SOLID endpoint"));
        };
        let allowed = {
            let progress = self.progress.lock().unwrap();
            if let Some(queue) = &progress.leases {
                if !queue.allows(
                    worker,
                    task,
                    header(request, "X-Kira-Solid-Lease"),
                    Instant::now(),
                ) {
                    return Ok(text(412, "SOLID lease expired or replaced"));
                }
                true
            } else {
                shard.binary_search(&task).is_ok()
            }
        };
        if !allowed {
            return Ok(text(404, "result is outside the assignment"));
        }
        let destination = result_path(&self.root, task);
        match request.method() {
            Method::Get if self.progress.lock().unwrap().complete[task] => download(&destination),
            Method::Get => Ok(text(404, "result is not complete")),
            Method::Put => self.upload(request, worker, task, &destination, None),
            _ => Ok(text(405, "result requires GET or PUT")),
        }
    }

    fn assignment(&self, shard: &[usize]) -> Result<ResponseBox> {
        let mut progress = self.progress.lock().unwrap();
        let mut files: Vec<_> = self.shared_files.keys().copied().collect();
        if progress.leases.is_some() {
            let mut assignment = serde_json::json!({"batch":self.identifier,"alignment_batch":self.alignment_batch,
                "workers":self.shards.len(),"scheduling":"lease","persistent_pileup":true,"tasks":[],"completed":[],"files":files});
            if let Some(preflight) = &self.preflight {
                assignment["preflight"] = serde_json::to_value(preflight)?;
            }
            let data = serde_json::to_vec(&assignment)?;
            return Ok(Response::from_data(data)
                .with_header(content_type("application/json"))
                .boxed());
        }
        let now = Instant::now();
        for &task in shard {
            if !progress.complete[task] {
                progress.assignment_started.entry(task).or_insert(now);
            }
        }
        let windows: BTreeSet<_> = shard
            .iter()
            .copied()
            .filter(|&task| !progress.complete[task])
            .flat_map(|task| self.tasks[task].windows.iter().map(String::as_str))
            .collect();
        files.extend(windows);
        let weighted = self
            .shards
            .iter()
            .enumerate()
            .any(|(worker, tasks)| tasks.iter().any(|task| task % self.shards.len() != worker));
        let assignment = Assignment {
            scheduling: weighted.then_some("weighted"),
            batch: &self.identifier,
            alignment_batch: self.alignment_batch.as_deref(),
            workers: self.shards.len(),
            files,
            tasks: shard,
            completed: shard
                .iter()
                .copied()
                .filter(|&task| progress.complete[task])
                .collect(),
            preflight: self.preflight.as_ref(),
        };
        let body = serde_json::to_vec(&assignment)?;
        Ok(Response::from_data(body)
            .with_header(content_type("application/json"))
            .boxed())
    }

    fn upload(
        &self,
        request: &mut Request,
        worker: usize,
        task: usize,
        destination: &Path,
        browser_name: Option<&str>,
    ) -> Result<ResponseBox> {
        let limit = if browser_name.is_some() {
            4 << 20
        } else {
            MAX_RESULT_BYTES
        };
        let expected = request.body_length().map(|bytes| bytes as u64);
        if expected.is_some_and(|bytes| bytes > limit) {
            return Ok(text(413, "SOLID result exceeds the upload size limit"));
        }
        let mut temporary = NamedTempFile::new_in(self.root.join(RESULTS_NAME))?;
        let copied = io::copy(
            &mut request.as_reader().take(limit + 1),
            temporary.as_file_mut(),
        )?;
        if copied > limit {
            return Ok(text(413, "SOLID result exceeds the upload size limit"));
        }
        if expected.is_some_and(|expected| copied != expected) {
            return Ok(text(400, "truncated SOLID result upload"));
        }
        temporary.as_file_mut().rewind()?;
        let uploaded_header = match validate_result(
            temporary.as_file(),
            self.tasks[task].contig.as_deref(),
            self.tasks[task].range,
            &self.sample,
            self.collect_metrics && browser_name.is_none(),
        ) {
            Ok(header) => header,
            Err(error) => return Ok(text(422, format!("invalid SOLID result: {error}"))),
        };
        temporary.as_file().sync_all()?;
        let mut progress = self.progress.lock().unwrap();
        let accepted_at = Instant::now();
        let token = header(request, "X-Kira-Solid-Lease");
        if progress
            .leases
            .as_ref()
            .is_some_and(|q| !q.allows(worker, task, token, Instant::now()))
        {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        let timing = completion_timing(
            header(request, "X-Kira-Solid-Compute-Millis"),
            &progress,
            worker,
            task,
            token,
            accepted_at,
        );
        if let Some(verification) = progress.verification.as_ref().filter(|v| v.sampled(task)) {
            let token = token.context("missing SOLID verification lease")?;
            if let Some(vote) = verification
                .votes(task)
                .iter()
                .find(|vote| vote.worker == worker && vote.token == token)
                && progress
                    .leases
                    .as_ref()
                    .unwrap()
                    .receipted(worker, task, token)
            {
                return replay_upload(&mut temporary, &vote.path);
            }
            let decision = progress
                .verification
                .as_mut()
                .unwrap()
                .accept(task, worker, token, temporary)?;
            if let Some(timing) = timing {
                timing::record(&self.root, task, Some(worker), timing);
            }
            progress.leases.as_mut().unwrap().finish_replica(
                worker,
                task,
                decision == Decision::Pending,
            );
            if decision == Decision::Disagreement {
                eprintln!(
                    "SOLID verification failed for range {task}: three workers returned different results"
                );
            }
            return Ok(Response::empty(StatusCode(204)).boxed());
        }
        if progress
            .header
            .as_ref()
            .is_some_and(|header| *header != uploaded_header)
        {
            return Ok(text(422, "SOLID result header differs from the batch"));
        }
        if progress.complete[task] {
            drop(progress);
            return replay_upload(&mut temporary, destination);
        }
        let already_stored = self.results.valid(task, destination)?;
        if already_stored {
            temporary.as_file_mut().rewind()?;
            if !same_bytes(temporary.as_file(), &File::open(destination)?)? {
                return Ok(text(
                    409,
                    "a different result is already stored for this task",
                ));
            }
        } else {
            self.results
                .publish(task, temporary, destination)
                .context("publish uploaded SOLID result")?;
        }
        progress.record(task, uploaded_header)?;
        progress.assignment_started.remove(&task);
        if !already_stored && let Some(timing) = timing {
            timing::record(&self.root, task, None, timing);
        }
        if let Some(queue) = &mut progress.leases {
            queue.finish(worker, task);
        }
        if let Some(name) = browser_name {
            eprintln!("SOLID browser client {name} completed window {task}");
        }
        Ok(Response::empty(StatusCode(204)).boxed())
    }
}

fn completion_timing(
    compute_ms: Option<&str>,
    progress: &Progress,
    worker: usize,
    task: usize,
    token: Option<&str>,
    now: Instant,
) -> Option<JobTiming> {
    if let Some(elapsed_ms) = compute_ms.and_then(|value| value.parse::<u64>().ok()) {
        return Some(JobTiming {
            worker,
            source: TimingSource::RemoteCompute,
            elapsed_ms,
        });
    }
    if let Some(queue) = &progress.leases {
        let elapsed = queue.active_elapsed(worker, task, token?, now)?;
        return Some(JobTiming::elapsed(
            worker,
            TimingSource::LeaseToResult,
            elapsed,
        ));
    }
    let started = progress.assignment_started.get(&task)?;
    Some(JobTiming::elapsed(
        worker,
        TimingSource::AssignmentToResult,
        now.saturating_duration_since(*started),
    ))
}

impl Progress {
    fn record(&mut self, task: usize, header: Vec<u8>) -> Result<()> {
        choose_header(&mut self.header, task, header)?;
        self.complete[task] = true;
        Ok(())
    }
}

fn choose_header(known: &mut Option<Vec<u8>>, task: usize, header: Vec<u8>) -> Result<()> {
    if let Some(previous) = known {
        ensure!(
            *previous == header,
            "header of SOLID job {task} differs from the batch"
        );
    } else {
        *known = Some(header);
    }
    Ok(())
}

fn batch_id(root: &Path) -> Result<String> {
    let path = root.join(BATCH_NAME);
    if !path.try_exists()? {
        let mut temporary = NamedTempFile::new_in(root)?;
        temporary.write_all(new_batch_id()?.as_bytes())?;
        temporary.as_file().sync_all()?;
        match temporary.persist_noclobber(&path) {
            Ok(_) => {}
            Err(error) if error.error.kind() == io::ErrorKind::AlreadyExists => {}
            Err(error) => return Err(error).context("store SOLID batch ID"),
        }
    }
    let mut stored = String::new();
    File::open(path)?.take(33).read_to_string(&mut stored)?;
    ensure!(
        stored.len() == 32 && stored.bytes().all(|byte| byte.is_ascii_hexdigit()),
        "invalid persisted SOLID batch ID"
    );
    Ok(stored)
}

fn validate_result(
    file: &File,
    contig: Option<&[u8]>,
    range: Option<(u64, u64)>,
    sample: &str,
    require_counts: bool,
) -> Result<Vec<u8>> {
    let mut reader = BufReader::new(file);
    let (header, counts, dict) = super::binary::job_header::<true>(&mut reader)?;
    ensure!(
        !require_counts || counts.is_some(),
        "missing SOLID observation counts"
    );
    ensure!(
        header.starts_with(b"##fileformat=VCF"),
        "missing VCF file format header"
    );
    let sample_column = header
        .strip_suffix(b"\n")
        .and_then(|header| header.rsplit(|&byte| byte == b'\n').next())
        .and_then(|line| line.splitn(10, |&byte| byte == b'\t').nth(9));
    ensure!(
        sample_column == Some(sample.as_bytes()),
        "result sample does not match the batch"
    );
    if let Some(dict) = dict {
        super::binary::records(&mut reader, &dict, contig, range, |_, _| Ok(()))?;
    } else {
        copy_vcf_records::<true>(&mut reader, &mut io::sink(), contig, range)?;
    }
    Ok(header)
}

fn replay_upload(file: &mut NamedTempFile, destination: &Path) -> Result<ResponseBox> {
    file.as_file_mut().rewind()?;
    if same_bytes(file.as_file(), &File::open(destination)?)? {
        Ok(Response::empty(StatusCode(204)).boxed())
    } else {
        Ok(text(
            409,
            "a different result is already stored for this task",
        ))
    }
}

pub(super) fn same_bytes(left: &File, right: &File) -> io::Result<bool> {
    if left.metadata()?.len() != right.metadata()?.len() {
        return Ok(false);
    }
    let mut left = BufReader::new(left);
    let mut right = BufReader::new(right);
    loop {
        let left_bytes = left.fill_buf()?;
        let right_bytes = right.fill_buf()?;
        let len = left_bytes.len().min(right_bytes.len());
        if len == 0 {
            return Ok(left_bytes.len() == right_bytes.len());
        }
        if left_bytes[..len] != right_bytes[..len] {
            return Ok(false);
        }
        left.consume(len);
        right.consume(len);
    }
}

fn header<'a>(request: &'a Request, name: &'static str) -> Option<&'a str> {
    let mut matches = request
        .headers()
        .iter()
        .filter(|header| header.field.equiv(name));
    let value = matches.next()?.value.as_str();
    matches.next().is_none().then_some(value)
}

fn download(path: &Path) -> Result<ResponseBox> {
    match File::open(path) {
        Ok(file) if file.metadata()?.is_file() => Ok(Response::from_file(file)
            .with_header(content_type("application/octet-stream"))
            .boxed()),
        Ok(_) => Ok(text(404, "SOLID file not found")),
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            Ok(text(404, "SOLID file not found"))
        }
        Err(error) => Err(error).context("open SOLID transfer file"),
    }
}

fn content_type(value: &'static str) -> Header {
    Header::from_bytes("Content-Type", value).expect("static HTTP content type")
}

fn text(status: u16, message: impl Into<String>) -> ResponseBox {
    Response::from_string(message.into())
        .with_status_code(StatusCode(status))
        .boxed()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tiny_http::TestRequest;

    fn authorized(method: Method, path: &str, batch: &str) -> TestRequest {
        TestRequest::new()
            .with_method(method)
            .with_path(path)
            .with_header(Header::from_bytes("Authorization", "Bearer test-token").unwrap())
            .with_header(Header::from_bytes("X-Kira-Solid-Batch", batch).unwrap())
    }

    #[test]
    fn static_timing_falls_back_to_assignment_age_for_older_workers() {
        let now = Instant::now();
        let progress = Progress {
            leases: None,
            assignment_started: BTreeMap::from([(0, now - Duration::from_millis(30))]),
            complete: vec![false],
            header: None,
            published: false,
            verification: None,
        };
        let measurement = completion_timing(Some("invalid"), &progress, 2, 0, None, now).unwrap();
        assert_eq!(
            (
                measurement.worker,
                measurement.elapsed_ms,
                measurement.source.as_str()
            ),
            (2, 30, "assignment_to_result")
        );
        assert!(completion_timing(None, &progress, 2, 1, None, now).is_none());
    }

    #[test]
    fn weighted_static_worker_downloads_only_assigned_windows() -> Result<()> {
        use crate::cli::args::SolidArgs;
        use clap::Parser;
        use serde_json::{Value, json};

        let directory = tempfile::tempdir()?;
        let root = directory.path();
        fs::create_dir(root.join(RESULTS_NAME))?;
        let mut header = String::from("@HD\tVN:1.6\n");
        let mut jobs = Vec::new();
        for (id, records) in [12, 1, 11, 1].into_iter().enumerate() {
            header.push_str(&format!("@SQ\tSN:chr{id}\tLN:10\n"));
            fs::write(root.join(format!("w_{id}_0.bam")), b"window")?;
            jobs.push(json!({
                "ref_id": id, "range": [1, 10], "read_starts": [1, 10],
                "estimated_read_records": records,
                "windows": [{"index": 0, "records": records}]
            }));
        }
        fs::write(root.join(HEADER_NAME), header)?;
        let settings = SolidArgs::try_parse_from([
            "solid",
            "--aligner-ref",
            "ref",
            "--aligner-r1",
            "r1",
            "--window-mb",
            "1",
            "--mpileup-max-depth",
            "12",
            "-o",
            "unused.vcf",
        ])?;
        fs::write(
            root.join(MANIFEST_NAME),
            serde_json::to_vec(&json!({
                "version": 2, "reference_sha256": "0".repeat(64), "settings": settings,
                "sample": "sample", "has_ploidy_file": false, "jobs": jobs,
            }))?,
        )?;
        let output = root.join("merged.vcf");
        let batch = Batch::open(
            root.to_owned(),
            output,
            2,
            "test-token".into(),
            None,
            None,
            None,
        )?;
        let get =
            |path: &str| batch.route(&mut authorized(Method::Get, path, &batch.identifier).into());
        let assignment = get("/v1/workers/0/assignment")?;
        let assignment: Value = serde_json::from_reader(assignment.into_reader())?;
        assert_eq!(assignment["scheduling"], "weighted");
        assert_eq!(assignment["tasks"], json!([0, 3]));
        assert_eq!(get("/v1/workers/0/files/w_3_0.bam")?.status_code().0, 200);
        assert_eq!(get("/v1/workers/0/files/w_2_0.bam")?.status_code().0, 404);
        Ok(())
    }

    #[test]
    fn sampled_results_require_distinct_workers_and_survive_restart() -> Result<()> {
        use crate::cli::args::SolidArgs;
        use clap::Parser;
        use serde_json::{Value, json};

        for alternatives in [("C", "C"), ("G", "C"), ("G", "T")] {
            let dir = tempfile::tempdir()?;
            let root = dir.path();
            let output = root.join("merged.vcf");
            let settings = SolidArgs::try_parse_from([
                "solid",
                "--aligner-ref",
                "ref",
                "--aligner-r1",
                "r1",
                "--window-mb",
                "1",
                "--mpileup-max-depth",
                "12",
                "-o",
                "unused.vcf",
            ])?;
            fs::create_dir(root.join(RESULTS_NAME))?;
            fs::write(
                root.join(HEADER_NAME),
                b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\n",
            )?;
            let mut manifest = json!({
                "version": 2, "kira_bt_version": env!("CARGO_PKG_VERSION"),
                "reference_sha256": "0".repeat(64), "settings": settings, "sample": "sample",
                "has_ploidy_file": false, "ploidy": "absent", "jobs": [{
                    "ref_id": 0, "range": [1, 10], "read_starts": [1, 10],
                    "windows": [{"index": 0, "records": 1}]
                }]
            });
            manifest["parameters_sha256"] =
                super::super::stamp_parameters(&manifest, false)?.into();
            let path = root.join(MANIFEST_NAME);
            fs::write(&path, serde_json::to_vec(&manifest)?)?;
            let ttl = Some(Duration::from_secs(60));
            let open = |percent| {
                Service::open(
                    root.to_owned(),
                    output.clone(),
                    3,
                    "test-token".into(),
                    ttl,
                    percent,
                )
            };
            let ordinary_coordinator = open(None)?;
            let error = open(Some(100))
                .err()
                .expect("a second coordinator must not change verification");
            assert!(error.to_string().contains("lock SOLID coordinator"));
            drop(ordinary_coordinator);
            let mut service = open(Some(100))?;
            let batch = batch_id(root)?;
            let claim = |service: &Service, worker, session: &str| -> Result<(u16, Value)> {
                let url = format!("/v1/workers/{worker}/pileup/claim");
                let mut request = authorized(Method::Post, &url, &batch)
                    .with_header(Header::from_bytes("X-Kira-Solid-Client", session).unwrap())
                    .into();
                let reply = service.route(&mut request)?;
                let status = reply.status_code().0;
                let value = if status == 200 {
                    serde_json::from_reader(reply.into_reader())?
                } else {
                    Value::Null
                };
                Ok((status, value))
            };
            let upload = |service: &Service, worker, lease: &str, alt| -> Result<u16> {
                let url = format!("/v1/workers/{worker}/results/0");
                macro_rules! result {
                    ($alt:literal) => {
                        concat!(
                            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
                            "chr1\t1\t.\tA\t", $alt, "\t20\tPASS\t.\tGT\t0/1\n"
                        )
                    };
                }
                let body = match alt {
                    "C" => result!("C"),
                    "G" => result!("G"),
                    "T" => result!("T"),
                    _ => unreachable!(),
                };
                let mut request = authorized(Method::Put, &url, &batch)
                    .with_header(Header::from_bytes("X-Kira-Solid-Lease", lease).unwrap())
                    .with_header(
                        Header::from_bytes(
                            "X-Kira-Solid-Compute-Millis",
                            format!("{}", 100 + worker),
                        )
                        .unwrap(),
                    )
                    .with_body(body)
                    .into();
                Ok(service.route(&mut request)?.status_code().0)
            };

            let first = claim(&service, 0, "first")?.1;
            assert_eq!(first["task"], 0);
            let lease = first["lease"].as_str().unwrap();
            assert_eq!(upload(&service, 0, lease, "C")?, 204);
            assert!(claim(&service, 0, "another-session")?.1["task"].is_null());
            assert!(!result_path(root, 0).exists());
            drop(service);
            let mut changed = manifest.clone();
            changed["settings"]["mpileup_max_depth"] = 13.into();
            fs::write(&path, serde_json::to_vec(&changed)?)?;
            let error = open(None)
                .err()
                .expect("restart must reject changed parameters");
            assert!(format!("{error:#}").contains("SOLID job parameters SHA-256 mismatch"));
            fs::write(&path, serde_json::to_vec(&manifest)?)?;
            assert!(open(Some(0)).is_err());
            service = open(None)?;
            assert!(claim(&service, 0, "first-restarted")?.1["task"].is_null());
            assert_eq!(upload(&service, 0, lease, "C")?, 204);
            assert_eq!(upload(&service, 0, lease, "T")?, 409);
            assert_eq!(upload(&service, 1, lease, "C")?, 412);

            let second = claim(&service, 1, "second")?.1;
            assert_eq!(second["task"], 0);
            assert_eq!(
                upload(
                    &service,
                    1,
                    second["lease"].as_str().unwrap(),
                    alternatives.0
                )?,
                204
            );
            service.advance()?;
            if alternatives.0 != "C" {
                assert!(!output.exists());
                assert!(claim(&service, 1, "second")?.1["task"].is_null());
                drop(service);
                service = open(None)?;
                let third = claim(&service, 2, "third")?.1;
                assert_eq!(third["task"], 0);
                assert_eq!(
                    upload(
                        &service,
                        2,
                        third["lease"].as_str().unwrap(),
                        alternatives.1
                    )?,
                    204
                );
                drop(service);
                service = open(None)?;
                service.advance()?;
            }
            if alternatives.1 == "T" {
                assert_eq!(claim(&service, 0, "first")?.0, 409);
                assert!(!output.exists());
                assert!(!result_path(root, 0).exists());
            } else {
                assert_eq!(claim(&service, 0, "first")?.1["finished"], true);
                assert!(fs::read_to_string(&output)?.contains("chr1\t1\t.\tA\tC\t"));
                let measurement = timing::read(root, 0)?.unwrap();
                if alternatives.0 == "C" {
                    assert_eq!(measurement.worker, 1);
                } else {
                    assert!([0, 2].contains(&measurement.worker));
                }
                assert_eq!(measurement.elapsed_ms, 100 + measurement.worker as u64);
                assert_eq!(measurement.source.as_str(), "remote_compute");
                let measured_replica = fs::read_dir(root.join("verification").join("0"))?
                    .collect::<std::io::Result<Vec<_>>>()?
                    .into_iter()
                    .find(|entry| {
                        entry
                            .file_name()
                            .to_string_lossy()
                            .starts_with(&format!("{}_", measurement.worker))
                    })
                    .unwrap();
                assert_eq!(
                    fs::read(measured_replica.path())?,
                    fs::read(result_path(root, 0))?
                );
                assert_eq!(upload(&service, 0, lease, "C")?, 204);
                let result = result_path(root, 0);
                let original = fs::read(&result)?;
                fs::write(&result, b"damaged result")?;
                drop(service);
                service = open(None)?;
                assert_eq!(claim(&service, 0, "first")?.1["finished"], true);
                assert_eq!(fs::read(&result)?, original);
                let restored = timing::read(root, 0)?.unwrap();
                assert_eq!(
                    (restored.worker, restored.elapsed_ms),
                    (measurement.worker, measurement.elapsed_ms)
                );
            }
        }
        Ok(())
    }

    #[test]
    fn worker_routes_validate_batch_and_publish_only_valid_idempotent_results() {
        const URL: &str = "/v1/workers/0/results/0";
        const VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\nchr1\t1\t.\tA\tC\t20\tPASS\t.\tGT\t0/1\n";
        const OTHER_VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\nchr1\t2\t.\tA\tC\t20\tPASS\t.\tGT\t0/1\n";
        const WRONG_CONTIG: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\nchr2\t1\t.\tA\tC\t20\tPASS\t.\tGT\t0/1\n";
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path().to_path_buf();
        fs::create_dir(root.join(RESULTS_NAME)).unwrap();
        let mut windows = BTreeMap::new();
        for (name, workers) in [
            ("w_0_0.bam", vec![0]),
            ("w_0_1.bam", vec![0, 1]),
            ("w_0_2.bam", vec![1]),
        ] {
            let path = root.join(name);
            fs::write(&path, name).unwrap();
            windows.insert(
                name.to_string(),
                WindowInput {
                    path,
                    static_workers: workers.into_iter().collect(),
                },
            );
        }
        let batch = Batch {
            root: root.clone(),
            output: root.join("merged.vcf"),
            identifier: batch_id(&root).unwrap(),
            alignment_batch: None,
            preflight: None,
            authorization: "Bearer test-token".into(),
            sample: "sample".into(),
            collect_metrics: false,
            results: ResultBatch("test".into()),
            tasks: vec![
                PileupTask {
                    contig: Some(b"chr1".to_vec()),
                    range: Some((1, 2)),
                    windows: vec!["w_0_0.bam".into(), "w_0_1.bam".into()],
                },
                PileupTask {
                    contig: Some(b"chr1".to_vec()),
                    range: Some((3, 4)),
                    windows: vec!["w_0_1.bam".into(), "w_0_2.bam".into()],
                },
            ],
            shared_files: BTreeMap::new(),
            windows,
            shards: vec![vec![0], vec![1]],
            progress: Mutex::new(Progress {
                leases: None,
                assignment_started: BTreeMap::new(),
                complete: vec![false, false],
                header: None,
                published: false,
                verification: None,
            }),
            browser: None,
            _coordinator: None,
        };
        assert_eq!(batch_id(&root).unwrap(), batch.identifier);
        let status =
            |request: TestRequest| batch.route(&mut request.into()).unwrap().status_code().0;
        assert_eq!(status(TestRequest::new().with_path(URL)), 401);
        assert_eq!(status(authorized(Method::Get, URL, "stale-batch")), 409);
        assert_eq!(
            status(authorized(
                Method::Get,
                "/v1/workers/1/results/0",
                &batch.identifier
            )),
            404
        );
        assert_eq!(
            status(authorized(
                Method::Get,
                "/v1/workers/0/files/../server-batch-id",
                &batch.identifier
            )),
            404
        );
        let put = |body| status(authorized(Method::Put, URL, &batch.identifier).with_body(body));
        assert_eq!(put(WRONG_CONTIG), 422);
        const OUTSIDE: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\nchr1\t3\t.\tA\tC\t20\tPASS\t.\tGT\t0/1\n";
        assert_eq!(put(OUTSIDE), 422);
        assert!(!result_path(&root, 0).exists());
        assert!(timing::read(&root, 0).unwrap().is_none());
        assert_eq!(
            status(
                authorized(Method::Put, URL, &batch.identifier)
                    .with_header(Header::from_bytes("X-Kira-Solid-Compute-Millis", "123").unwrap())
                    .with_body(VCF)
            ),
            204
        );
        assert_eq!(
            status(
                authorized(Method::Put, URL, &batch.identifier)
                    .with_header(Header::from_bytes("X-Kira-Solid-Compute-Millis", "999").unwrap())
                    .with_body(VCF)
            ),
            204
        );
        assert_eq!(put(OTHER_VCF), 409);
        let measurement = timing::read(&root, 0).unwrap().unwrap();
        assert_eq!(
            (measurement.elapsed_ms, measurement.source.as_str()),
            (123, "remote_compute")
        );
        assert_eq!(fs::read(result_path(&root, 0)).unwrap(), VCF.as_bytes());
        let assignment = batch
            .route(
                &mut authorized(Method::Get, "/v1/workers/0/assignment", &batch.identifier).into(),
            )
            .unwrap();
        let body: serde_json::Value = serde_json::from_reader(assignment.into_reader()).unwrap();
        assert_eq!(body["tasks"], serde_json::json!([0]));
        assert_eq!(body["completed"], serde_json::json!([0]));
        {
            let mut progress = batch.progress.lock().unwrap();
            progress.leases = Some(LeaseQueue::new(
                2,
                Duration::from_secs(60),
                &progress.complete,
            ));
        }
        let claim = authorized(
            Method::Post,
            "/v1/workers/0/pileup/claim",
            &batch.identifier,
        )
        .with_header(Header::from_bytes("X-Kira-Solid-Client", "survivor").unwrap());
        let claim: serde_json::Value =
            serde_json::from_reader(batch.route(&mut claim.into()).unwrap().into_reader()).unwrap();
        assert_eq!(claim["task"], 1);
        assert_eq!(
            claim["files"],
            serde_json::json!(["w_0_1.bam", "w_0_2.bam"])
        );
        let lease =
            Header::from_bytes("X-Kira-Solid-Lease", claim["lease"].as_str().unwrap()).unwrap();
        for (window, expected) in [("w_0_0.bam", 404), ("w_0_1.bam", 200), ("w_0_2.bam", 200)] {
            let path = format!("/v1/workers/0/files/{window}");
            assert_eq!(
                status(
                    authorized(Method::Get, &path, &batch.identifier).with_header(lease.clone())
                ),
                expected
            );
        }
    }
}
