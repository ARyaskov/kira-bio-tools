use super::super::{PloidyInput, Preflight, fingerprint_file, read_attested_manifest};
use super::LeaseQueue;
use std::fs::{self, File};
use std::io::{self, BufReader, Read, Seek};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

use crate::cli::commands::solid_window_archive;
use anyhow::{Context, Result, ensure};
use noodles_sam as sam;
use serde::Deserialize;
use subtle::ConstantTimeEq;
use tempfile::NamedTempFile;
use tiny_http::{Method, Request, Response, ResponseBox, StatusCode};

use super::{
    AlignmentOrigin, Batch, MAX_RESULT_BYTES, batch_id, content_type, download, header, same_bytes,
    text,
};

#[derive(Deserialize)]
struct Input {
    version: u32,
    #[serde(default)]
    ploidy: PloidyInput,
    source_id: Option<String>,
    #[serde(skip)]
    sealed_sha256: Option<String>,
    #[serde(skip)]
    preflight: Option<Preflight>,
    jobs: Vec<Reads>,
    settings: Settings,
    sealed: bool,
}

impl Input {
    fn read(root: &Path) -> Result<Self> {
        let mut source = File::open(root.join("alignment.json"))?;
        let (mut input, preflight): (Self, _) =
            read_attested_manifest(BufReader::new(&mut source), true)?;
        input.preflight = preflight;
        input
            .ploidy
            .validate_alignment_id(input.source_id.as_deref())?;
        if input.sealed && !input.ploidy.is_legacy() {
            source.rewind()?;
            input.sealed_sha256 = Some(fingerprint_file(source)?);
        }
        Ok(input)
    }
}

#[derive(Deserialize, PartialEq)]
struct Settings {
    window_mb: u32,
    bam_markdup: bool,
}

#[derive(Deserialize, PartialEq)]
struct Reads {
    pair_count: u64,
    first_pair: u64,
    sha256: [String; 2],
}

struct State {
    leases: Option<LeaseQueue>,
    input: Input,
    complete: Vec<bool>,
}

pub(super) struct AlignmentBatch {
    root: PathBuf,
    output: PathBuf,
    token: String,
    workers: usize,
    identifier: String,
    header: sam::Header,
    window_len: u32,
    lease_ttl: Option<Duration>,
    state: Mutex<State>,
}

impl AlignmentBatch {
    pub(super) fn open(
        root: PathBuf,
        output: PathBuf,
        workers: usize,
        token: String,
        lease_ttl: Option<Duration>,
    ) -> Result<Self> {
        let input = Input::read(&root)?;
        ensure!(input.version == 1, "unsupported SOLID alignment format");
        input.ploidy.validate(&root)?;
        let header = sam::io::Reader::new(BufReader::new(File::open(root.join("header.sam"))?))
            .read_header()?;
        let window_len = input.settings.window_mb.saturating_mul(1_000_000);
        ensure!(window_len > 0, "alignment jobs require genomic windows");
        fs::create_dir_all(root.join("aligned"))?;
        let mut complete = Vec::with_capacity(input.jobs.len());
        for (id, job) in input.jobs.iter().enumerate() {
            let path = root.join("aligned").join(format!("{id:08}.bam"));
            if path.try_exists()? {
                solid_window_archive::validate(
                    &mut File::open(path)?,
                    &header,
                    job.pair_count,
                    id,
                    window_len,
                    input.settings.bam_markdup,
                )
                .with_context(|| format!("invalid saved alignment job {id}"))?;
                complete.push(true);
            } else {
                complete.push(false);
            }
        }
        Ok(Self {
            identifier: batch_id(&root)?,
            root,
            output,
            token,
            workers,
            header,
            window_len,
            lease_ttl,
            state: Mutex::new(State {
                leases: lease_ttl.map(|ttl| LeaseQueue::new(workers, ttl, &complete)),
                input,
                complete,
            }),
        })
    }

    pub(super) fn complete(&self) -> bool {
        let state = self.state.lock().unwrap();
        state.input.sealed && state.complete.iter().all(|&done| done)
    }

    fn refresh(&self, state: &mut State) -> Result<bool> {
        if !state.input.sealed {
            ensure!(
                !self.root.join("prepare.failed").try_exists()?,
                "SOLID FASTQ preparation failed"
            );
            let read = || Input::read(&self.root);
            let mut next = read()?;
            if !next.sealed {
                let lock = File::open(self.root.join("prepare.lock"))
                    .context("open FASTQ preparation lock")?;
                match lock.try_lock() {
                    Ok(()) => {
                        next = read()?;
                        if !next.sealed {
                            return Ok(false);
                        }
                    }
                    Err(fs::TryLockError::WouldBlock) => {}
                    Err(fs::TryLockError::Error(error)) => {
                        return Err(error).context("check FASTQ preparation lock");
                    }
                }
            }
            ensure!(
                next.version == state.input.version
                    && next.ploidy == state.input.ploidy
                    && next.source_id == state.input.source_id
                    && next.preflight == state.input.preflight
                    && next.settings == state.input.settings
                    && next.jobs.starts_with(&state.input.jobs),
                "published alignment assignment changed"
            );
            state.complete.resize(next.jobs.len(), false);
            if let Some(queue) = &mut state.leases {
                queue.discover(&state.complete);
            }
            state.input = next;
        }
        Ok(true)
    }

    pub(super) fn pileup(&self, policy: Option<&super::Policy>) -> Result<Batch> {
        let origin = {
            let state = self.state.lock().unwrap();
            AlignmentOrigin {
                batch: self.identifier.clone(),
                ploidy: state.input.ploidy.clone(),
                manifest_sha256: state.input.sealed_sha256.clone(),
            }
        };
        let jobs = self.root.join("pileup");
        if !jobs.join("manifest.json").try_exists()? {
            super::super::alignment::collect_windows(&self.root, &jobs)?;
        }
        Batch::open(
            jobs,
            self.output.clone(),
            self.workers,
            self.token.clone(),
            self.lease_ttl,
            Some(origin),
            policy,
        )
    }

    pub(super) fn route(&self, request: &mut Request) -> Result<ResponseBox> {
        let auth = header(request, "Authorization").and_then(|value| value.strip_prefix("Bearer "));
        if !bool::from(
            auth.unwrap_or_default()
                .as_bytes()
                .ct_eq(self.token.as_bytes()),
        ) {
            return Ok(text(401, "authentication required"));
        }
        let Some((worker, route)) = request
            .url()
            .strip_prefix("/v1/workers/")
            .and_then(|path| path.split_once('/'))
            .and_then(|(id, route)| Some((id.parse::<usize>().ok()?, route)))
            .filter(|(id, _)| *id < self.workers)
        else {
            return Ok(text(404, "unknown SOLID worker or endpoint"));
        };
        if route == "assignment" && *request.method() == Method::Get {
            let mut state = self.state.lock().unwrap();
            if state.leases.is_some()
                && header(request, "X-Kira-Solid-Scheduling") != Some("lease-v1")
            {
                return Ok(text(
                    426,
                    "Update the SOLID client for leased jobs or restart the server with --static-alignment.",
                ));
            }
            if !self.refresh(&mut state)? {
                return Ok(text(
                    410,
                    "FASTQ preparation was interrupted. Prepare the batch in a new directory and restart the server.",
                ));
            }
            let tasks: Vec<_> = if state.leases.is_some() {
                Vec::new()
            } else {
                (worker..state.input.jobs.len())
                    .step_by(self.workers)
                    .collect()
            };
            let completed: Vec<_> = tasks
                .iter()
                .copied()
                .filter(|&task| state.complete[task])
                .collect();
            let mut assignment = serde_json::json!({
                "stage": "alignment", "scheduling": if state.leases.is_some() {"lease"} else {"static"}, "persistent_alignment":true, "sealed": state.input.sealed, "batch": self.identifier, "workers": self.workers,
                "tasks": tasks, "completed": completed, "files": ["alignment.json"]
            });
            if let Some(preflight) = &state.input.preflight {
                assignment["preflight"] = serde_json::to_value(preflight)?;
            }
            let data = serde_json::to_vec(&assignment)?;
            return Ok(Response::from_data(data)
                .with_header(content_type("application/json"))
                .boxed());
        }
        if header(request, "X-Kira-Solid-Batch") != Some(self.identifier.as_str()) {
            return Ok(text(409, "SOLID batch has changed; refresh the assignment"));
        }
        if route == "files/alignment.json" && *request.method() == Method::Get {
            return download(&self.root.join("alignment.json"));
        }
        let Some(route) = route.strip_prefix("alignment/") else {
            return Ok(text(404, "unknown alignment operation"));
        };
        let mut state = self.state.lock().unwrap();
        if route == "claim" || route.starts_with("renew/") || route.starts_with("release/") {
            if let Some(queue) = &mut state.leases {
                return queue.endpoint(request, worker, route, false, None, |_| Vec::new());
            }
            return Ok(text(404, "static worker assignment"));
        }
        let token = header(request, "X-Kira-Solid-Lease");
        let check = |id: usize| -> Option<ResponseBox> {
            if id >= state.input.jobs.len() {
                return Some(text(404, "unknown alignment job"));
            }
            if let Some(queue) = &state.leases {
                if !queue.allows(worker, id, token, Instant::now()) {
                    return Some(text(412, "SOLID lease expired or replaced"));
                }
            } else if id % self.workers != worker {
                return Some(text(404, "job outside the alignment assignment"));
            }
            None
        };
        if let Some((id, mate)) = route
            .strip_prefix("reads/")
            .and_then(|path| path.split_once('/'))
            .and_then(|(id, mate)| Some((id.parse::<usize>().ok()?, mate)))
            && *request.method() == Method::Get
            && matches!(mate, "1" | "2")
        {
            if let Some(reply) = check(id) {
                return Ok(reply);
            }
            drop(state);
            return download(
                &self
                    .root
                    .join("reads")
                    .join(format!("{id:08}.R{mate}.fq.gz")),
            );
        }
        if let Some(id) = route
            .strip_prefix("results/")
            .and_then(|id| id.parse::<usize>().ok())
            && *request.method() == Method::Put
        {
            if let Some(reply) = check(id) {
                return Ok(reply);
            }
            drop(state);
            return self.upload(worker, id, request);
        }
        Ok(text(404, "file or result outside the alignment assignment"))
    }

    fn upload(&self, worker: usize, id: usize, request: &mut Request) -> Result<ResponseBox> {
        let expected = request.body_length().map(|n| n as u64);
        if expected.is_some_and(|n| n > MAX_RESULT_BYTES) {
            return Ok(text(413, "alignment BAM exceeds upload size limit"));
        }
        let directory = self.root.join("aligned");
        let destination = directory.join(format!("{id:08}.bam"));
        let mut file = NamedTempFile::new_in(directory)?;
        let bytes = io::copy(
            &mut request.as_reader().take(MAX_RESULT_BYTES + 1),
            file.as_file_mut(),
        )?;
        if bytes > MAX_RESULT_BYTES {
            return Ok(text(413, "alignment BAM exceeds upload size limit"));
        }
        if expected.is_some_and(|n| n != bytes) {
            return Ok(text(400, "truncated alignment upload"));
        }
        let (pairs, markdup) = {
            let state = self.state.lock().unwrap();
            (
                state.input.jobs[id].pair_count,
                state.input.settings.bam_markdup,
            )
        };
        if let Err(error) = solid_window_archive::validate(
            file.as_file_mut(),
            &self.header,
            pairs,
            id,
            self.window_len,
            markdup,
        ) {
            return Ok(text(422, format!("invalid alignment BAM: {error}")));
        }
        file.as_file().sync_all()?;
        let mut state = self.state.lock().unwrap();
        if state.leases.as_ref().is_some_and(|q| {
            !q.allows(
                worker,
                id,
                header(request, "X-Kira-Solid-Lease"),
                Instant::now(),
            )
        }) {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        if state.complete[id] {
            drop(state);
            return super::replay_upload(&mut file, &destination);
        }
        if let Err(mut error) = file.persist_noclobber(&destination) {
            if error.error.kind() != io::ErrorKind::AlreadyExists {
                return Err(error).context("publish aligned BAM");
            }
            error.file.as_file_mut().rewind()?;
            if !same_bytes(error.file.as_file(), &File::open(destination)?)? {
                return Ok(text(
                    409,
                    "different BAM already stored for this alignment job",
                ));
            }
        }
        state.complete[id] = true;
        if let Some(queue) = &mut state.leases {
            queue.finish(worker, id);
        }
        Ok(Response::empty(StatusCode(204)).boxed())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};
    use tiny_http::{Header, TestRequest};

    #[test]
    fn coordinator_checks_ploidy_before_resuming_alignment() {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let mut manifest = json!({
            "version": 1, "source_id": "1".repeat(32), "ploidy": { "sha256": "0".repeat(64) }, "jobs": [], "sealed": true,
            "settings": { "window_mb": 1, "bam_markdup": false }
        });
        fs::write(root.join("alignment.json"), manifest.to_string()).unwrap();
        fs::write(root.join("ploidy.txt"), b"* * * F 1\n").unwrap();
        let error = AlignmentBatch::open(
            root.to_owned(),
            root.join("out.vcf"),
            3,
            "test".into(),
            None,
        )
        .err()
        .expect("changed ploidy must prevent restart");
        assert!(error.to_string().contains("ploidy file SHA-256 mismatch"));
        manifest.as_object_mut().unwrap().remove("ploidy");
        fs::write(root.join("alignment.json"), manifest.to_string()).unwrap();
        assert!(Input::read(root).is_err());
    }

    #[test]
    fn workers_discover_new_read_shards_until_the_manifest_is_sealed() {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        fs::write(
            root.join("header.sam"),
            b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:64\n",
        )
        .unwrap();
        let publish = |jobs: &[Value], sealed| {
            fs::write(
                root.join("alignment.json"),
                serde_json::to_vec(&json!({
                    "version": 1, "jobs": jobs, "sealed": sealed,
                    "settings": { "window_mb": 1, "bam_markdup": false }
                }))
                .unwrap(),
            )
            .unwrap();
        };
        let producer = File::create(root.join("prepare.lock")).unwrap();
        producer.lock().unwrap();
        publish(&[], false);
        let batch = AlignmentBatch::open(
            root.to_owned(),
            root.join("out.vcf"),
            2,
            "test".into(),
            None,
        )
        .unwrap();
        let assignment = || {
            let mut request = TestRequest::new()
                .with_path("/v1/workers/1/assignment")
                .with_header(Header::from_bytes("Authorization", "Bearer test").unwrap())
                .into();
            let reply = batch.route(&mut request)?;
            ensure!(reply.status_code().0 == 200);
            Ok::<Value, anyhow::Error>(serde_json::from_reader(reply.into_reader())?)
        };
        let first = assignment().unwrap();
        assert_eq!(first["tasks"], json!([]));
        assert!(!batch.complete());
        let mut jobs: Vec<_> = (0..3)
            .map(|id| {
                json!({
                    "first_pair": id, "pair_count": 1, "sha256": ["one", "two"]
                })
            })
            .collect();
        publish(&jobs, false);
        let next = assignment().unwrap();
        assert_eq!(next["batch"], first["batch"]);
        assert_eq!(next["tasks"], json!([1]));
        fs::write(root.join("prepare.failed"), b"source truncated").unwrap();
        assert!(assignment().is_err());
        fs::remove_file(root.join("prepare.failed")).unwrap();
        jobs[0]["pair_count"] = json!(7);
        publish(&jobs, true);
        assert!(assignment().is_err());
        jobs[0]["pair_count"] = json!(1);
        publish(&jobs, true);
        assert_eq!(assignment().unwrap()["sealed"], json!(true));
        assert!(!batch.complete());
    }

    #[test]
    fn unlocked_unsealed_manifest_reports_interrupted_preparation() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let root = dir.path();
        fs::write(root.join("header.sam"), b"@HD\tVN:1.6\n")?;
        let producer = File::create(root.join("prepare.lock"))?;
        producer.lock()?;
        fs::write(root.join("alignment.json"), br#"{"version":1,"sealed":false,"settings":{"window_mb":1,"bam_markdup":false},"jobs":[]}"#)?;
        let batch = AlignmentBatch::open(
            root.to_owned(),
            root.join("out.vcf"),
            2,
            "test".into(),
            None,
        )?;
        let poll = || -> Result<u16> {
            let mut request = TestRequest::new()
                .with_path("/v1/workers/0/assignment")
                .with_header(Header::from_bytes("Authorization", "Bearer test").unwrap())
                .into();
            Ok(batch.route(&mut request)?.status_code().0)
        };
        assert_eq!(poll()?, 200);
        drop(producer);
        assert_eq!(poll()?, 410);
        Ok(())
    }

    #[test]
    fn sealed_calibration_only_batch_advances_and_recovers_after_restart() -> Result<()> {
        use super::super::Service;
        use crate::cli::args::SolidArgs;
        use clap::Parser;

        let fixture = tempfile::tempdir()?;
        let dir = fixture.path();
        let root = dir.join("jobs");
        let output = dir.join("out.vcf");
        let mut settings = SolidArgs::try_parse_from([
            "solid",
            "--aligner-ref",
            "ref",
            "--aligner-r1",
            "r1",
            "--window-mb",
            "1",
            "--mpileup-max-depth",
            "12",
            "--threads",
            "1",
            "-o",
            "unused.vcf",
        ])?;
        settings.aligner_ref = dir.join("ref.fa");
        settings.aligner_r1 = dir.join("r1.fq");
        settings.aligner_r2 = Some(dir.join("r2.fq"));
        fs::write(
            &settings.aligner_ref,
            format!(">chr1\n{}\n", "ACGT".repeat(256)),
        )?;
        let sequence = "ACGT".repeat(25);
        for (mate, path) in [Some(&settings.aligner_r1), settings.aligner_r2.as_ref()]
            .into_iter()
            .flatten()
            .enumerate()
        {
            fs::write(
                path,
                format!(
                    "@read/{}\n{sequence}\n+\n{}\n",
                    mate + 1,
                    "I".repeat(sequence.len())
                ),
            )?;
        }
        super::super::super::alignment::prepare(
            &root,
            std::num::NonZeroUsize::MIN,
            settings.clone(),
        )?;
        let open = || Service::open(root.clone(), output.clone(), 2, "token".into(), None, None);
        let assignment = |service: &Service| -> Result<Value> {
            let mut request = TestRequest::new()
                .with_path("/v1/workers/0/assignment")
                .with_header(Header::from_bytes("Authorization", "Bearer token").unwrap())
                .into();
            let reply = service.route(&mut request)?;
            ensure!(reply.status_code().0 == 200);
            Ok(serde_json::from_reader(reply.into_reader())?)
        };
        let service = open()?;
        let reads = assignment(&service)?;
        assert_eq!(reads["sealed"], true);
        assert_eq!(reads["tasks"], json!([]));
        service.advance()?;
        let pileup = assignment(&service)?;
        assert!(pileup.get("stage").is_none());
        assert_eq!(pileup["alignment_batch"], reads["batch"]);
        assert_eq!(pileup["tasks"], json!([0]));
        drop(service);
        let resumed = open()?;
        resumed.advance()?;
        assert_eq!(assignment(&resumed)?, pileup);
        drop(resumed);

        let other = dir.join("other");
        super::super::super::alignment::prepare(&other, std::num::NonZeroUsize::MIN, settings)?;
        super::super::super::alignment::collect_windows(&other, &other.join("pileup"))?;
        fs::rename(root.join("pileup"), dir.join("saved-pileup"))?;
        fs::rename(other.join("pileup"), root.join("pileup"))?;
        let swapped = dir.join("swapped.vcf");
        let restarted =
            Service::open(root.clone(), swapped.clone(), 2, "token".into(), None, None)?;
        let error = restarted
            .advance()
            .expect_err("a different alignment's pileup must prevent resuming");
        assert!(
            error
                .to_string()
                .contains("does not match its sealed alignment manifest")
        );
        assert!(!swapped.exists());
        Ok(())
    }
}
