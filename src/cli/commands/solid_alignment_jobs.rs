use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Write};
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
use super::super::solid_records::append_batch_with_markdup;
use super::super::solid_window_archive::{self, WindowArchiveWriter};
use super::{HEADER_NAME, PLOIDY_NAME, export_jobs, fingerprint, fingerprint_fai};
use crate::cli::args::SolidArgs;

#[derive(Serialize, Deserialize)]
struct AlignmentManifest {
    version: u32,
    sealed: bool,
    algorithm: String,
    reference_sha256: String,
    reference_fai_sha256: Option<String>,
    index_sha256: Option<String>,
    alt_contigs: Vec<String>,
    tuning: String,
    sample: String,
    settings: SolidArgs,
    model: Option<InsertModel>,
    calibrated_pairs: u64,
    jobs: Vec<AlignmentJob>,
}

#[derive(Serialize, Deserialize)]
struct AlignmentJob {
    first_pair: u64,
    pair_count: u64,
    sha256: [String; 2],
}

const ALGORITHM: &str = concat!(
    "kira-bt/",
    env!("CARGO_PKG_VERSION"),
    "/kira-ls-aligner/0.8.3/1"
);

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
    let m: AlignmentManifest = json(root.join("alignment.json"))?;
    ensure!(
        m.version == 1 && m.algorithm == ALGORITHM,
        "incompatible distributed alignment version"
    );
    let mut next = m.calibrated_pairs;
    for job in &m.jobs {
        ensure!(
            job.first_pair == next && job.pair_count > 0 && m.model.is_some(),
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
        append_batch_with_markdup(
            batch,
            solid::MAX_ALIGNMENTS,
            self.markdup,
            &mut self.records,
        );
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
    solid::build_call_config(&args)?;
    solid::build_mpileup_args(&args)?;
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
    while engine.locked_model()?.is_none() {
        let Some(shard) = fastq.next_shard(dir, NonZeroUsize::MIN)? else {
            break;
        };
        ensure!(shard.batch_count == 1, "invalid calibration shard");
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
    let reference = args.aligner_ref.canonicalize()?;
    save(dir.join("origin.json"), &reference)?;
    if let Some(path) = args.call_ploidy_file.take().filter(|_| args.call) {
        fs::copy(path, dir.join(PLOIDY_NAME))?;
    }
    let sample = solid::sample_name(&args);
    args.aligner_ref.clear();
    args.aligner_index = None;
    args.aligner_r1.clear();
    args.aligner_r2 = None;
    args.window_tmpdir = None;
    args.output.clear();
    let mut m = AlignmentManifest {
        version: 1,
        sealed: false,
        algorithm: ALGORITHM.into(),
        reference_sha256: fingerprint(&reference)?,
        reference_fai_sha256: fingerprint_fai(&reference)?,
        index_sha256: idx.as_deref().map(fingerprint).transpose()?,
        alt_contigs: alt_contigs(&aligner),
        tuning: tuning_fingerprint()?,
        sample,
        settings: args,
        model,
        calibrated_pairs,
        jobs: Vec::new(),
    };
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

pub(super) fn align(
    root: &Path,
    id: usize,
    reference: &Path,
    index: Option<&Path>,
    threads: Option<NonZeroUsize>,
) -> Result<()> {
    let m = manifest(root)?;
    let job = m.jobs.get(id).context("unknown alignment job")?;
    ensure!(
        m.reference_sha256 == fingerprint(reference)?,
        "alignment reference SHA-256 mismatch"
    );
    ensure!(
        m.tuning == tuning_fingerprint()?,
        "alignment tuning differs from coordinator"
    );
    let reads = paths(root, id);
    for (file, expected) in reads.iter().zip(&job.sha256) {
        ensure!(
            &fingerprint(file)? == expected,
            "FASTQ shard SHA-256 mismatch"
        );
    }
    let mut args = m.settings;
    if let Some(threads) = threads {
        args.threads = threads.get();
    }
    crate::threads::set_budget(args.threads);
    crate::threads::init_rayon();
    args.aligner_ref = reference.to_owned();
    args.aligner_index = index.map(Path::to_owned);
    args.aligner_r2 = Some(reads[1].clone());
    let (aligner, idx) = solid::make_aligner(&args)?;
    ensure!(
        m.alt_contigs == alt_contigs(&aligner),
        "alternate contig annotations differ"
    );
    ensure!(
        m.index_sha256 == idx.as_deref().map(fingerprint).transpose()?,
        "alignment index SHA-256 mismatch"
    );
    let index = solid::load_index(&args, idx.as_deref())?;
    let header = solid::parse_header(&aligner.sam_header_bytes(&index)?)?;
    let mut engine = BatchAligner::new(&aligner, index, m.model)?;
    let results = root.join("aligned");
    fs::create_dir_all(&results)?;
    let tmp = tempfile::NamedTempFile::new_in(&results)?;
    let mut archive = WindowArchiveWriter::new(
        &header,
        &results,
        args.window_mb.saturating_mul(1_000_000),
        args.bam_markdup,
        id,
    )?;
    let mut pairs = 0;
    let mut records = Vec::new();
    engine.align_files(&reads, |batch| {
        ensure!(
            batch.reads.len().is_multiple_of(2),
            "incomplete paired alignment batch"
        );
        pairs += (batch.reads.len() / 2) as u64;
        records.clear();
        append_batch_with_markdup(batch, solid::MAX_ALIGNMENTS, args.bam_markdup, &mut records);
        for record in &mut records {
            archive.append(record)?;
        }
        if std::env::var_os("KIRA_SOLID_PROGRESS").is_some() {
            eprintln!("[KIRA_SOLID_PROGRESS] {pairs} {}", job.pair_count);
        }
        Ok(())
    })?;
    ensure!(pairs == job.pair_count, "alignment job pair count mismatch");
    archive.finish(tmp.reopen()?)?;
    tmp.persist(results.join(format!("{id:08}.bam")))?;
    Ok(())
}

pub(super) fn collect_windows(root: &Path, output: &Path) -> Result<()> {
    let m = manifest(root)?;
    ensure!(m.sealed, "FASTQ preparation is incomplete");
    let reference: PathBuf = json(root.join("origin.json"))?;
    ensure!(
        m.reference_sha256 == fingerprint(&reference)?
            && m.reference_fai_sha256 == fingerprint_fai(&reference)?,
        "reference changed after calibration"
    );
    let mut args = m.settings;
    args.aligner_ref = reference;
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
        m.calibrated_pairs,
        dir,
        &header,
        window_len,
        args.bam_markdup,
    )?;
    let mean = mean.filter(|_| solid::nm_weight_enabled(&args));
    export_jobs(dir, &args, &bytes, &m.sample, &windows, mean)?;
    fs::rename(dir, output)?;
    Ok(())
}
