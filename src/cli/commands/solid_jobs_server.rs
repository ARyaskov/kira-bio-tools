use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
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
    HEADER_NAME, MANIFEST_NAME, PLOIDY_NAME, PloidyInput, RESULTS_NAME, collect, copy_vcf_records,
    load_jobs, new_batch_id, result_exists, result_path, vcf_header, window_path, write_collected,
};

const BATCH_NAME: &str = "server-batch-id";
const MAX_RESULT_BYTES: u64 = 4 * (1 << 30);
const MAX_WORKERS: usize = 256;

#[path = "solid_alignment_server.rs"]
mod alignment;

#[path = "solid_job_leases.rs"]
mod leases;
use leases::LeaseQueue;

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
    files: Vec<&'a str>,
    tasks: &'a [usize],
    completed: Vec<usize>,
}

struct Progress {
    leases: Option<LeaseQueue>,
    complete: Vec<bool>,
    header: Option<Vec<u8>>,
    published: bool,
}

struct Batch {
    root: PathBuf,
    output: PathBuf,
    identifier: String,
    alignment_batch: Option<String>,
    authorization: String,
    sample: String,
    tasks: Vec<PileupTask>,
    windows: BTreeMap<String, WindowInput>,
    shared_files: BTreeMap<&'static str, PathBuf>,
    shards: Vec<Vec<usize>>,
    progress: Mutex<Progress>,
}

pub(super) fn serve(
    root: PathBuf,
    output: PathBuf,
    listen: SocketAddr,
    workers: usize,
    token: String,
    static_alignment: bool,
    alignment_lease_seconds: u64,
) -> Result<()> {
    ensure!(
        (1..=MAX_WORKERS).contains(&workers),
        "worker count must be within 1..={MAX_WORKERS}"
    );
    ensure!(
        !token.is_empty() && token.bytes().all(|byte| byte.is_ascii_graphic()),
        "SOLID server token must contain printable ASCII without spaces"
    );
    let service = Service::open(
        root,
        output,
        workers,
        token,
        (!static_alignment).then(|| Duration::from_secs(alignment_lease_seconds)),
    )?;
    let server =
        Server::http(listen).map_err(|error| anyhow::anyhow!("bind SOLID job server: {error}"))?;
    eprintln!("SOLID job server listening on {}", server.server_addr());
    std::thread::scope(|scope| {
        for _ in 1..workers.saturating_add(4) {
            scope.spawn(|| serve_requests(&server, &service));
        }
        serve_requests(&server, &service)
    });
    Ok(())
}

struct Service {
    alignment: Option<alignment::AlignmentBatch>,
    pileup: OnceLock<Batch>,
    merge: Mutex<Merge>,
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
    ) -> Result<Self> {
        let pileup = OnceLock::new();
        let alignment = if root.join("alignment.json").try_exists()? {
            Some(alignment::AlignmentBatch::open(
                root, output, workers, token, lease_ttl,
            )?)
        } else {
            let _ = pileup.set(Batch::open(root, output, workers, token, lease_ttl, None)?);
            None
        };
        Ok(Self {
            alignment,
            pileup,
            merge: Mutex::default(),
        })
    }

    fn route(&self, request: &mut Request) -> Result<ResponseBox> {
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
            match alignment.pileup() {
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
    ) -> Result<Self> {
        let (manifest, sam_header) = load_jobs(&root)?;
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
        let mut progress = Progress {
            leases: None,
            complete: vec![false; manifest.jobs.len()],
            header: None,
            published: false,
        };
        for (task, job) in manifest.jobs.iter().enumerate() {
            shards[task % workers].push(task);
            let name = job.ref_id.map(|id| {
                let (name, _) = sam_header.reference_sequences().get_index(id).unwrap();
                let bytes: &[u8] = name.as_ref();
                bytes.to_vec()
            });
            let path = result_path(&root, task);
            if result_exists(&path)? {
                let header = validate_result(
                    &File::open(path)?,
                    name.as_deref(),
                    job.range,
                    &manifest.sample,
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
                let input = windows
                    .entry(relative.clone())
                    .or_insert_with(|| WindowInput {
                        path,
                        static_workers: BTreeSet::new(),
                    });
                input.static_workers.insert(task % workers);
                inputs.push(relative);
            }
            tasks.push(PileupTask {
                contig: name,
                range: job.range,
                windows: inputs,
            });
        }
        if let Some(ttl) = lease_ttl.filter(|_| alignment_batch.is_some() || manifest.version >= 2)
        {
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
            progress.leases = Some(LeaseQueue::for_pileup(
                workers,
                ttl,
                &progress.complete,
                task_inputs,
            ));
        }
        let identifier = batch_id(&root)?;
        if output.try_exists()? {
            ensure!(
                output.is_file() && progress.complete.iter().all(|&done| done),
                "collected VCF {} already exists before all jobs completed",
                output.display()
            );
            verify_collected(&root, &output).with_context(|| {
                format!("existing VCF {} does not match the batch", output.display())
            })?;
            progress.published = true;
        }
        let batch = Self {
            root,
            output,
            identifier,
            alignment_batch,
            authorization: format!("Bearer {token}"),
            sample: manifest.sample,
            tasks,
            windows,
            shared_files,
            shards,
            progress: Mutex::new(progress),
        };
        batch.collect_if_complete(&mut batch.progress.lock().unwrap())?;
        Ok(batch)
    }

    fn collect_if_complete(&self, progress: &mut Progress) -> Result<()> {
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
            if let Some(queue) = &mut progress.leases {
                return queue.endpoint(request, worker, action, finished, |task| {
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
            Method::Get => download(&destination),
            Method::Put => self.upload(request, worker, task, &destination),
            _ => Ok(text(405, "result requires GET or PUT")),
        }
    }

    fn assignment(&self, shard: &[usize]) -> Result<ResponseBox> {
        let progress = self.progress.lock().unwrap();
        let mut files: Vec<_> = self.shared_files.keys().copied().collect();
        if progress.leases.is_some() {
            let data = serde_json::to_vec(
                &serde_json::json!({"batch":self.identifier,"alignment_batch":self.alignment_batch,
                "workers":self.shards.len(),"scheduling":"lease","tasks":[],"completed":[],"files":files}),
            )?;
            return Ok(Response::from_data(data)
                .with_header(content_type("application/json"))
                .boxed());
        }
        let windows: BTreeSet<_> = shard
            .iter()
            .copied()
            .filter(|&task| !progress.complete[task])
            .flat_map(|task| self.tasks[task].windows.iter().map(String::as_str))
            .collect();
        files.extend(windows);
        let assignment = Assignment {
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
    ) -> Result<ResponseBox> {
        let expected = request.body_length().map(|bytes| bytes as u64);
        if expected.is_some_and(|bytes| bytes > MAX_RESULT_BYTES) {
            return Ok(text(413, "SOLID result exceeds the upload size limit"));
        }
        let mut temporary = NamedTempFile::new_in(self.root.join(RESULTS_NAME))?;
        let copied = io::copy(
            &mut request.as_reader().take(MAX_RESULT_BYTES + 1),
            temporary.as_file_mut(),
        )?;
        if copied > MAX_RESULT_BYTES {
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
        ) {
            Ok(header) => header,
            Err(error) => return Ok(text(422, format!("invalid SOLID result: {error}"))),
        };
        temporary.as_file().sync_all()?;
        let mut progress = self.progress.lock().unwrap();
        if progress.leases.as_ref().is_some_and(|q| {
            !q.allows(
                worker,
                task,
                header(request, "X-Kira-Solid-Lease"),
                Instant::now(),
            )
        }) {
            return Ok(text(412, "SOLID lease expired or replaced"));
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
        if result_exists(destination)? {
            temporary.as_file_mut().rewind()?;
            if !same_bytes(temporary.as_file(), &File::open(destination)?)? {
                return Ok(text(
                    409,
                    "a different result is already stored for this task",
                ));
            }
        } else {
            temporary
                .persist_noclobber(destination)
                .context("publish uploaded SOLID result")?;
        }
        progress.record(task, uploaded_header)?;
        if let Some(queue) = &mut progress.leases {
            queue.finish(worker, task);
        }
        Ok(Response::empty(StatusCode(204)).boxed())
    }
}

impl Progress {
    fn record(&mut self, task: usize, header: Vec<u8>) -> Result<()> {
        if let Some(previous) = &self.header {
            ensure!(
                *previous == header,
                "header of SOLID job {task} differs from the batch"
            );
        } else {
            self.header = Some(header);
        }
        self.complete[task] = true;
        Ok(())
    }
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
) -> Result<Vec<u8>> {
    let mut reader = BufReader::new(file);
    let header = vcf_header::<true>(&mut reader)?;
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
    copy_vcf_records::<true>(&mut reader, &mut io::sink(), contig, range)?;
    Ok(header)
}

fn verify_collected(root: &Path, output: &Path) -> Result<()> {
    struct Verify(BufReader<File>);

    impl Write for Verify {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            let expected = self.0.fill_buf()?;
            let count = bytes.len().min(expected.len());
            if expected[..count] != bytes[..count] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "different VCF content",
                ));
            }
            self.0.consume(count);
            Ok(count)
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    let mut output = Verify(BufReader::new(File::open(output)?));
    write_collected(root, &mut output)?;
    ensure!(
        output.0.fill_buf()?.is_empty(),
        "unexpected data at the end of the VCF"
    );
    Ok(())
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

fn same_bytes(left: &File, right: &File) -> io::Result<bool> {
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
            authorization: "Bearer test-token".into(),
            sample: "sample".into(),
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
                complete: vec![false, false],
                header: None,
                published: false,
            }),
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
        assert_eq!(put(VCF), 204);
        assert_eq!(put(VCF), 204);
        assert_eq!(put(OTHER_VCF), 409);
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
