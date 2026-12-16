use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch;
use noodles_bam as bam;
use noodles_sam::{self as sam, alignment::RecordBuf, alignment::io::Write as _};
use serde::{Deserialize, Serialize};

use super::super::solid;
use super::super::solid_alignment::{BatchAligner, InsertModel, tuning_fingerprint};
use super::super::solid_fastq::PairedFastqSharder;
use super::super::solid_records::append_batch_with_tags;
use super::super::solid_window_archive::{self, WindowArchiveWriter};
use super::{
    HEADER_NAME, PLOIDY_NAME, PloidyInput, export_jobs, fingerprint, fingerprint_fai,
    fingerprint_file, new_batch_id, read_attested_manifest, stamp_parameters,
};
use crate::cli::args::SolidArgs;

#[derive(Serialize, Deserialize)]
struct AlignmentManifest {
    sealed: bool,
    #[serde(flatten)]
    spec: AlignmentSpec,
    jobs: Vec<AlignmentJob>,
}

#[derive(PartialEq, Serialize, Deserialize)]
struct AlignmentSpec {
    version: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    kira_bt_version: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    parameters_sha256: Option<String>,
    algorithm: String,
    reference_sha256: String,
    reference_fai_sha256: Option<String>,
    index_sha256: Option<String>,
    alt_contigs: Vec<String>,
    tuning: String,
    sample: String,
    settings: SolidArgs,
    #[serde(default, skip_serializing_if = "PloidyInput::is_legacy")]
    ploidy: PloidyInput,
    #[serde(skip_serializing_if = "Option::is_none")]
    source_id: Option<String>,
    model: Option<InsertModel>,
    calibrated_pairs: u64,
}

#[derive(PartialEq, Serialize, Deserialize)]
struct AlignmentJob {
    first_pair: u64,
    pair_count: u64,
    sha256: [String; 2],
}

const ALIGNMENT_REQUEST_LIMIT: u64 = u64::MAX.ilog10() as u64 + 3;

fn alignment_algorithm() -> String {
    format!(
        "kira-bt/{}/kira-ls-aligner/{}/3",
        env!("CARGO_PKG_VERSION"),
        kira_ls_aligner::VERSION
    )
}

fn paths(root: &Path, id: usize) -> [PathBuf; 2] {
    [1, 2].map(|mate| root.join(format!("reads/{id:08}.R{mate}.fq.gz")))
}

fn json<T: serde::de::DeserializeOwned>(path: PathBuf) -> Result<T> {
    serde_json::from_reader(BufReader::new(File::open(&path)?))
        .with_context(|| format!("read {}", path.display()))
}

fn save(path: PathBuf, value: &impl Serialize) -> Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    serde_json::to_writer(&mut output, value)?;
    Ok(output.flush()?)
}

fn publish_manifest(root: &Path, m: &AlignmentManifest) -> Result<()> {
    let mut tmp = tempfile::NamedTempFile::new_in(root)?;
    {
        let mut writer = BufWriter::new(tmp.as_file_mut());
        serde_json::to_writer(&mut writer, m)?;
        writer.flush()?;
    }
    tmp.persist(root.join("alignment.json"))?;
    Ok(())
}

fn scratch(target: &Path) -> Result<tempfile::TempDir> {
    ensure!(!target.try_exists()?, "{} already exists", target.display());
    let parent = target
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(parent)?;
    Ok(tempfile::Builder::new()
        .prefix("kira-alignment-")
        .tempdir_in(parent)?)
}

fn alt_contigs(aligner: &kira_ls_aligner::aligner_core::Aligner) -> Vec<String> {
    let mut names: Vec<_> = aligner
        .config()
        .alt_contigs
        .iter()
        .flat_map(|names| names.iter())
        .cloned()
        .collect();
    names.sort_unstable();
    names
}

fn manifest(root: &Path) -> Result<AlignmentManifest> {
    let path = root.join("alignment.json");
    read_manifest(BufReader::new(File::open(&path)?))
        .with_context(|| format!("read {}", path.display()))
}

fn read_manifest(reader: impl Read) -> Result<AlignmentManifest> {
    let (m, _): (AlignmentManifest, _) = read_attested_manifest(reader, true)?;
    m.spec
        .ploidy
        .validate_alignment_id(m.spec.source_id.as_deref())?;
    ensure!(
        m.spec.version == 1,
        "incompatible distributed alignment version"
    );
    let expected = alignment_algorithm();
    ensure!(
        m.spec.algorithm == expected,
        "incompatible distributed alignment version: expected {expected}, found {}. Prepare a new job directory with matching binaries",
        m.spec.algorithm
    );
    let mut next = m.spec.calibrated_pairs;
    for job in &m.jobs {
        ensure!(
            job.first_pair == next && job.pair_count > 0 && m.spec.model.is_some(),
            "invalid alignment shard range or missing calibration"
        );
        next = next
            .checked_add(job.pair_count)
            .context("alignment range overflow")?;
    }
    Ok(m)
}

struct ShardBam<'a> {
    writer: bam::io::Writer<noodles_bgzf::io::Writer<BufWriter<File>>>,
    header: &'a sam::Header,
    markdup: bool,
    records: Vec<RecordBuf>,
    pairs: u64,
}

impl<'a> ShardBam<'a> {
    fn new(file: File, header: &'a sam::Header, markdup: bool) -> Result<Self> {
        let mut writer = bam::io::Writer::new(BufWriter::new(file));
        writer.write_header(header)?;
        Ok(Self {
            writer,
            header,
            markdup,
            records: Vec::new(),
            pairs: 0,
        })
    }

    fn append(&mut self, batch: ScoredBatch) -> Result<()> {
        ensure!(
            batch.reads.len().is_multiple_of(2),
            "incomplete paired alignment batch"
        );
        self.pairs += (batch.reads.len() / 2) as u64;
        self.records.clear();
        append_batch_with_tags(
            batch,
            solid::MAX_ALIGNMENTS,
            self.markdup,
            Some(self.header),
            false,
            &mut self.records,
        )?;
        for record in &self.records {
            self.writer.write_alignment_record(self.header, record)?;
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        self.writer.into_inner().finish()?.flush()?;
        Ok(())
    }
}

pub(super) fn prepare(root: &Path, size: NonZeroUsize, mut args: SolidArgs) -> Result<()> {
    ensure!(
        args.window_mb > 0 && args.mpileup_max_depth > 0 && args.export_jobs.is_none(),
        "paired alignment jobs require a positive window and max-depth"
    );
    ensure!(
        args.aligner_report.is_none(),
        "--aligner-report is only available for local solid runs"
    );
    super::SolidOutput::new(&args, &args.output)?;
    solid::build_call_config(&args)?;
    solid::build_mpileup_args(&args)?;
    args.load_mapq_profile()?;
    let r2 = args
        .aligner_r2
        .as_deref()
        .context("paired alignment requires --aligner-r2")?;
    let mut fastq = PairedFastqSharder::open(&args.aligner_r1, r2, args.aligner_batch)?;
    let staging = scratch(root)?;
    let dir = staging.path();
    fs::create_dir(dir.join("reads"))?;
    fs::create_dir(dir.join("aligned"))?;
    let (aligner, idx) = solid::make_aligner(&args)?;
    let reference = args.aligner_ref.canonicalize()?;
    let reference_sha256 = fingerprint(&reference)?;
    let reference_fai_sha256 = fingerprint_fai(&reference)?;
    let index_sha256 = idx.as_deref().map(fingerprint).transpose()?;
    let index = solid::load_index(&args, idx.as_deref())?;
    let header_bytes = aligner.sam_header_bytes(&index)?;
    let header = solid::parse_header(&header_bytes)?;
    fs::write(dir.join(HEADER_NAME), header_bytes)?;
    let mut engine = BatchAligner::new(&aligner, index, None)?;
    let mut prefix = ShardBam::new(
        File::create(dir.join("calibration.bam"))?,
        &header,
        args.bam_markdup,
    )?;
    let mut pilot = Vec::new();
    for _ in 0..kira_ls_aligner::pipeline::insert_estimate::PILOT_CHUNKS {
        if engine.locked_model()?.is_some() {
            break;
        }
        let Some(shard) = fastq.pilot(dir)? else {
            break;
        };
        ensure!(shard.batch_count == 1, "invalid calibration shard");
        engine.align_files(&shard.paths, |_| Ok(()))?;
        pilot.push(shard);
    }
    engine.freeze_model()?;
    for shard in pilot {
        engine.align_files(&shard.paths, |batch| prefix.append(batch))?;
        ensure!(
            prefix.pairs == shard.first_pair + shard.pair_count,
            "calibration input count mismatch"
        );
    }
    let model = engine.locked_model()?;
    drop(engine);
    let calibrated_pairs = prefix.pairs;
    prefix.finish()?;
    save(dir.join("origin.json"), &reference)?;
    let ploidy_file = args.call_ploidy_file.take().filter(|_| args.call);
    let ploidy = PloidyInput::copy(ploidy_file.as_deref(), dir)?;
    let sample = solid::sample_name(&args);
    args.aligner_ref.clear();
    args.aligner_index = None;
    args.aligner_r1.clear();
    args.aligner_r2 = None;
    args.window_tmpdir = None;
    args.output.clear();
    let mut m = AlignmentManifest {
        sealed: false,
        spec: AlignmentSpec {
            version: 1,
            kira_bt_version: Some(env!("CARGO_PKG_VERSION").to_owned()),
            parameters_sha256: None,
            algorithm: alignment_algorithm(),
            reference_sha256,
            reference_fai_sha256,
            index_sha256,
            alt_contigs: alt_contigs(&aligner),
            tuning: tuning_fingerprint()?,
            sample,
            settings: args,
            ploidy,
            source_id: Some(new_batch_id()?),
            model,
            calibrated_pairs,
        },
        jobs: Vec::new(),
    };
    m.spec.parameters_sha256 = Some(stamp_parameters(&m.spec, true)?);
    fs::rename(dir, root)?;
    let producer_lock = File::create_new(root.join("prepare.lock"))?;
    producer_lock.lock()?;
    publish_manifest(root, &m)?;
    let mut produce = || -> Result<()> {
        while let Some(shard) = fastq.next_shard(root, size)? {
            let [r1, r2] = paths(root, m.jobs.len());
            fs::rename(&shard.paths[0], &r1)?;
            fs::rename(&shard.paths[1], &r2)?;
            m.jobs.push(AlignmentJob {
                first_pair: shard.first_pair,
                pair_count: shard.pair_count,
                sha256: [fingerprint(&r1)?, fingerprint(&r2)?],
            });
            publish_manifest(root, &m)?;
        }
        m.sealed = true;
        publish_manifest(root, &m)?;
        eprintln!(
            "Prepared {} alignment jobs after calibrating on {calibrated_pairs} pairs",
            m.jobs.len()
        );
        Ok(())
    };
    if let Err(error) = produce() {
        fs::write(root.join("prepare.failed"), format!("{error:#}"))?;
        return Err(error);
    }
    Ok(())
}

pub(super) fn check_inputs(root: &Path, reference: &Path, index: Option<&Path>) -> Result<()> {
    let m = manifest(root)?;
    let expected_version = m.spec.kira_bt_version.as_deref().context(
        "SOLID task has no kira-bt version metadata. Ask the server operator to prepare it again",
    )?;
    ensure!(
        expected_version == env!("CARGO_PKG_VERSION"),
        "kira-bt version does not match the SOLID task. Install kira-bt {expected_version}"
    );
    validate_alignment_inputs(&m.spec, reference, true)?;
    check_aligner(&m.spec, &alignment_args(&m.spec, reference, index))?;
    Ok(())
}

fn alignment_args(spec: &AlignmentSpec, reference: &Path, index: Option<&Path>) -> SolidArgs {
    let mut args = spec.settings.clone();
    args.aligner_ref = reference.to_owned();
    args.aligner_index = index.map(Path::to_owned);
    args.aligner_r2 = Some(PathBuf::new());
    args
}

fn validate_alignment_inputs(
    spec: &AlignmentSpec,
    reference: &Path,
    check_fai: bool,
) -> Result<()> {
    ensure!(
        spec.reference_sha256 == fingerprint(reference)?,
        "reference FASTA does not match the SOLID task: {}. Select the same reference FASTA used by the server",
        reference.display()
    );
    if check_fai {
        ensure!(
            spec.reference_fai_sha256 == fingerprint_fai(reference)?,
            "reference FASTA index (.fai) does not match the SOLID task for {}. Match the FASTA index used by the server",
            reference.display()
        );
    }
    ensure!(
        spec.tuning == tuning_fingerprint()?,
        "SOLID parameters do not match the server's alignment tuning. Check the KIRA aligner environment settings with the coordinator"
    );
    Ok(())
}

fn check_aligner(
    spec: &AlignmentSpec,
    args: &SolidArgs,
) -> Result<(kira_ls_aligner::aligner_core::Aligner, Option<PathBuf>)> {
    let (aligner, index) = solid::make_aligner(args)?;
    ensure!(
        spec.index_sha256 == index.as_deref().map(fingerprint).transpose()?,
        "alignment index does not match the SOLID task: {}. Select the alignment index used by the server",
        index.as_deref().map_or_else(
            || "no index selected".into(),
            |path| path.display().to_string()
        )
    );
    ensure!(
        spec.alt_contigs == alt_contigs(&aligner),
        "SOLID parameters do not match the server's alternate contig annotations. Use the same reference and .alt annotation file as the server"
    );
    Ok((aligner, index))
}

pub(super) fn align(
    root: &Path,
    id: usize,
    reference: &Path,
    index: Option<&Path>,
    threads: Option<NonZeroUsize>,
) -> Result<()> {
    let m = manifest(root)?;
    let job = m.jobs.get(id).context("unknown alignment job")?;
    AlignmentWorker::open(root, &m.spec, reference, index, threads)?.align(id, job, false)
}

pub(super) fn align_session(
    root: &Path,
    reference: &Path,
    index: Option<&Path>,
    threads: Option<NonZeroUsize>,
) -> Result<()> {
    let mut current = manifest(root)?;
    let started = std::time::Instant::now();
    let mut worker = AlignmentWorker::open(root, &current.spec, reference, index, threads)?;
    eprintln!(
        "[KIRA_SOLID] alignment session ready in {:.3}s",
        started.elapsed().as_secs_f64()
    );
    let mut input = io::stdin().lock();
    let mut output = io::stdout().lock();
    writeln!(output, "ready")?;
    output.flush()?;
    let mut line = String::new();
    loop {
        line.clear();
        if input
            .by_ref()
            .take(ALIGNMENT_REQUEST_LIMIT)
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
            .context("expected an alignment job ID followed by a newline")?;
        match align_session_job(root, &mut current, &mut worker, id) {
            Ok(()) => writeln!(output, "done {id}")?,
            Err(error) => {
                eprintln!("[KIRA_SOLID] alignment job {id}: {error:#}");
                writeln!(output, "error {id}")?;
            }
        }
        output.flush()?;
    }
}

fn align_session_job(
    root: &Path,
    current: &mut AlignmentManifest,
    worker: &mut AlignmentWorker<'_>,
    id: usize,
) -> Result<()> {
    let next = manifest(root)?;
    ensure!(
        next.spec == current.spec
            && next.jobs.starts_with(&current.jobs)
            && (!current.sealed || next.sealed && next.jobs.len() == current.jobs.len()),
        "alignment manifest changed during the session"
    );
    *current = next;
    let job = current.jobs.get(id).context("unknown alignment job")?;
    worker.align(id, job, true)
}

struct AlignmentWorker<'a> {
    root: &'a Path,
    results: PathBuf,
    engine: BatchAligner,
    header: sam::Header,
    window_len: u32,
    markdup: bool,
    report_progress: bool,
}

impl<'a> AlignmentWorker<'a> {
    fn open(
        root: &'a Path,
        spec: &AlignmentSpec,
        reference: &Path,
        index: Option<&Path>,
        threads: Option<NonZeroUsize>,
    ) -> Result<Self> {
        validate_alignment_inputs(spec, reference, false)?;
        let mut args = alignment_args(spec, reference, index);
        if let Some(threads) = threads {
            args.threads = threads.get();
        }
        crate::threads::set_budget(args.threads);
        crate::threads::init_rayon();
        let (aligner, idx) = check_aligner(spec, &args)?;
        let index = solid::load_index(&args, idx.as_deref())?;
        let header = solid::parse_header(&aligner.sam_header_bytes(&index)?)?;
        let engine = BatchAligner::new(&aligner, index, spec.model)?;
        let results = root.join("aligned");
        fs::create_dir_all(&results)?;
        Ok(Self {
            root,
            results,
            engine,
            header,
            window_len: args.window_mb.saturating_mul(1_000_000),
            markdup: args.bam_markdup,
            report_progress: std::env::var_os("KIRA_SOLID_PROGRESS").is_some(),
        })
    }

    fn align(&mut self, id: usize, job: &AlignmentJob, session: bool) -> Result<()> {
        let reads = paths(self.root, id);
        for (file, expected) in reads.iter().zip(&job.sha256) {
            ensure!(
                &fingerprint(file)? == expected,
                "FASTQ shard SHA-256 mismatch"
            );
        }
        let tmp = tempfile::NamedTempFile::new_in(&self.results)?;
        let mut archive = WindowArchiveWriter::new(
            &self.header,
            &self.results,
            self.window_len,
            self.markdup,
            id,
        )?;
        let mut pairs = 0;
        let mut records = Vec::new();
        let header = &self.header;
        self.engine.align_files(&reads, |batch| {
            ensure!(
                batch.reads.len().is_multiple_of(2),
                "incomplete paired alignment batch"
            );
            pairs += (batch.reads.len() / 2) as u64;
            records.clear();
            append_batch_with_tags(
                batch,
                solid::MAX_ALIGNMENTS,
                self.markdup,
                Some(header),
                false,
                &mut records,
            )?;
            for record in &mut records {
                archive.append(record)?;
            }
            if self.report_progress {
                if session {
                    eprintln!(
                        "[KIRA_SOLID_ALIGNMENT_PROGRESS] {id} {pairs} {}",
                        job.pair_count
                    );
                } else {
                    eprintln!("[KIRA_SOLID_PROGRESS] {pairs} {}", job.pair_count);
                }
            }
            Ok(())
        })?;
        ensure!(pairs == job.pair_count, "alignment job pair count mismatch");
        archive.finish(tmp.reopen()?)?;
        tmp.persist(self.results.join(format!("{id:08}.bam")))?;
        Ok(())
    }
}

pub(super) fn collect_windows(root: &Path, output: &Path) -> Result<()> {
    let path = root.join("alignment.json");
    let mut source = File::open(&path)?;
    let m = read_manifest(BufReader::new(&mut source))
        .with_context(|| format!("read {}", path.display()))?;
    ensure!(m.sealed, "FASTQ preparation is incomplete");
    let alignment_manifest_sha256 = if m.spec.ploidy.is_legacy() {
        None
    } else {
        source.rewind()?;
        Some(fingerprint_file(source)?)
    };
    let reference: PathBuf = json(root.join("origin.json"))?;
    ensure!(
        m.spec.reference_sha256 == fingerprint(&reference)?
            && m.spec.reference_fai_sha256 == fingerprint_fai(&reference)?,
        "reference changed after calibration"
    );
    let mut args = m.spec.settings;
    args.aligner_ref = reference;
    m.spec.ploidy.validate(root)?;
    if root.join(PLOIDY_NAME).is_file() {
        args.call_ploidy_file = Some(root.join(PLOIDY_NAME));
    }
    let staging = scratch(output)?;
    let dir = staging.path();
    let window_len = args.window_mb.saturating_mul(1_000_000);
    let bytes = fs::read(root.join(HEADER_NAME))?;
    let header = solid::parse_header(&bytes)?;
    let pairs: Vec<_> = m.jobs.iter().map(|job| job.pair_count).collect();
    let (windows, mean) = solid_window_archive::merge(
        root,
        &pairs,
        m.spec.calibrated_pairs,
        dir,
        &header,
        window_len,
        args.bam_markdup,
    )?;
    let mean = mean.filter(|_| solid::nm_weight_enabled(&args));
    export_jobs(
        dir,
        &args,
        &bytes,
        &m.spec.sample,
        &windows,
        mean,
        alignment_manifest_sha256,
    )?;
    m.spec.ploidy.validate(dir)?;
    fs::rename(dir, output)?;
    Ok(())
}
