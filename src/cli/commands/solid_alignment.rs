use std::fmt::Write;
use std::path::PathBuf;
use std::sync::Arc;

use anyhow::{Context, Result, ensure};
use kira_ls_aligner::aligner_core::Aligner;
use kira_ls_aligner::exec::{DualPool, pool::DualPoolConfig};
use kira_ls_aligner::index::Index;
use kira_ls_aligner::io::{IngestMode, ReadStream};
use kira_ls_aligner::mapq::{MapqConfig, assign_mapq_preserving_primary};
use kira_ls_aligner::pipeline::insert_estimate::InsertEstimator;
use kira_ls_aligner::pipeline::{Pipeline, stage0_input, stage5_scoring::ScoredBatch};
use kira_ls_aligner::types::{Alignment, AlignmentKind, CigarKind, ReadRecord};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

fn paired_mapq(
    placements: &[Alignment],
    mates: &[Alignment],
    read: &ReadRecord,
    config: &MapqConfig,
    bonus: i32,
) -> Option<u8> {
    let ([primary, competitor], [mate]) = (placements, mates) else {
        return None;
    };
    const CAP: u8 = 20;
    if primary.mapq >= CAP
        || !(CAP..=60).contains(&mate.mapq)
        || !primary.mate.is_proper_pair
        || !mate.mate.is_proper_pair
        || primary.ref_id != mate.ref_id
        || primary.is_rev == mate.is_rev
        || primary.mate.mate_pos != mate.ref_start
        || mate.mate.mate_pos != primary.ref_start
        || !competitor.is_secondary
        || competitor.is_supplementary
        || primary.xs_score != Some(competitor.score)
        || competitor.score == primary.score
        || config.is_alt(competitor.ref_id)
        || config.is_alt(primary.ref_id)
        || [primary, mate].iter().any(|a| {
            a.kind == AlignmentKind::Rescued
                || a.is_secondary
                || a.is_supplementary
                || a.cigar.len() != 1
                || a.cigar[0].op != CigarKind::Match
                || a.cigar[0].len as usize >= config.short_read_len
                || a.nm.saturating_mul(20) > a.cigar[0].len
        })
    {
        return None;
    }
    if competitor.ref_id == mate.ref_id
        && competitor.is_rev != mate.is_rev
        && (competitor.ref_start <= mate.ref_start) != competitor.is_rev
    {
        return None;
    }
    let mut pair = [primary.clone(), competitor.clone()];
    pair[1].score = competitor.score.saturating_sub(bonus);
    if pair[1].score >= primary.score {
        return None;
    }
    assign_mapq_preserving_primary(
        &mut pair,
        read.seq.len(),
        read.qual.as_deref(),
        config.clone(),
        None,
        read.repeat_min_occ,
    );
    let adjusted = pair[0].mapq.min(CAP).min(mate.mapq);
    (adjusted > primary.mapq).then_some(adjusted)
}

pub(super) fn resolve_pair_mapq(batch: &mut ScoredBatch, config: &MapqConfig) {
    let bonus = kira_ls_aligner::knobs::value("KIRA_PAIR_BONUS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(30);
    if bonus <= 0 {
        return;
    }
    let (pairs, _) = batch.alignments.as_chunks_mut::<2>();
    let (reads, _) = batch.reads.as_chunks::<2>();
    for ([left, right], reads) in pairs.iter_mut().zip(reads) {
        if let Some(q) = paired_mapq(left, right, &reads[0], config, bonus) {
            left[0].mapq = q;
        } else if let Some(q) = paired_mapq(right, left, &reads[1], config, bonus) {
            right[0].mapq = q;
        }
    }
}

pub(super) fn tuning_fingerprint() -> Result<String> {
    let mut tuning = Vec::new();
    for knob in kira_ls_aligner::knobs::KNOBS {
        match knob.name {
            "KIRA_STATS"
            | "KIRA_PREFETCH"
            | "KIRA_BGZF_THREADS"
            | "KIRA_HYBRID_DISABLE"
            | "KIRA_AFFINITY_DEBUG"
            | "KIRA_INDEX_TMPDIR"
            | "KIRA_INDEX_RAM_MB"
            | "KIRA_HOT_CACHE_N"
            | "KIRA_HOT_CACHE_MAX_OCCS" => continue,
            _ => {}
        }
        match kira_ls_aligner::knobs::value(knob.name) {
            Ok(value) => tuning.push((knob.name, value)),
            Err(std::env::VarError::NotPresent) => {}
            Err(e) => return Err(e).with_context(|| format!("read {}", knob.name)),
        }
    }
    let mut hex = String::with_capacity(64);
    for byte in Sha256::digest(serde_json::to_vec(&tuning)?) {
        write!(hex, "{byte:02x}")?;
    }
    Ok(hex)
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct InsertModel {
    fitted: bool,
    min: u32,
    max: u32,
    mean: u32,
    sd: u32,
}

pub(super) struct BatchAligner {
    pipeline: Pipeline,
    index: Index,
    batch_bases: usize,
    keep_comment: bool,
}

impl BatchAligner {
    pub(super) fn new(
        aligner: &Aligner,
        mut index: Index,
        model: Option<InsertModel>,
    ) -> Result<Self> {
        let cfg = aligner.config();
        ensure!(
            cfg.auto_profiles.is_none() && cfg.pipeline.paired.mode == IngestMode::TwoFile,
            "distributed alignment requires the fixed, paired short-read preset"
        );
        let mut pipeline_cfg = cfg.pipeline.clone();
        let sketch = &mut pipeline_cfg.sketch;
        let actual = (index.short.k, index.short.w, index.long.k, index.long.w);
        let expected = (sketch.short_k, sketch.short_w, sketch.long_k, sketch.long_w);
        ensure!(
            !cfg.sketch_explicit || actual == expected,
            "explicit sketch parameters differ from the alignment index"
        );
        (sketch.short_k, sketch.short_w, sketch.long_k, sketch.long_w) = actual;
        if let Some(names) = &cfg.alt_contigs {
            let mask: Vec<bool> = index
                .reference
                .sequences
                .iter()
                .map(|contig| names.contains(&contig.name))
                .collect();
            pipeline_cfg.set_alt_mask(mask.iter().any(|&alt| alt).then(|| mask.into()));
        }
        let hot_n = kira_ls_aligner::knobs::value("KIRA_HOT_CACHE_N")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(50_000);
        if hot_n > 0 {
            let max_occs = kira_ls_aligner::knobs::value("KIRA_HOT_CACHE_MAX_OCCS")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(8_000_000);
            let mmap = index.mmap.as_deref().map(|bytes| &bytes[..]);
            index.short.build_hot_cache(mmap, hot_n, max_occs);
            if index.has_long_table() {
                index.long.build_hot_cache(mmap, hot_n / 4, max_occs / 4);
            }
        }
        let pool = DualPool::new(DualPoolConfig {
            p_threads: cfg.num_p_threads,
            e_threads: cfg.num_e_threads,
            total_threads: Some(cfg.threads),
        })
        .context("create the alignment thread pool")?;
        let mut pipeline = Pipeline::with_pool(pipeline_cfg, Arc::new(pool))
            .with_junctions(cfg.junctions.clone(), cfg.junc_bed_tolerance);
        pipeline.calibration = aligner.calibration();
        if let Some(model) = model {
            ensure!(
                model.min <= model.max && (!model.fitted || model.sd > 0),
                "invalid insert-size model"
            );
            let mut paired = pipeline.config.paired;
            paired.insert_min = model.min;
            paired.insert_max = model.max;
            paired.insert_mean = model.mean;
            paired.insert_sd = model.sd;
            paired.estimator_locked = model.fitted;
            let mut estimator = InsertEstimator::new(paired);
            estimator.freeze();
            pipeline.insert_estimator = Arc::new(std::sync::RwLock::new(estimator));
        }
        Ok(Self {
            pipeline,
            index,
            batch_bases: cfg.batch_bases,
            keep_comment: cfg.keep_comment,
        })
    }

    pub(super) fn freeze_model(&self) -> Result<()> {
        self.pipeline
            .insert_estimator
            .write()
            .map_err(|_| anyhow::anyhow!("insert-size estimator lock is poisoned"))?
            .freeze();
        Ok(())
    }

    pub(super) fn locked_model(&self) -> Result<Option<InsertModel>> {
        let estimator = self
            .pipeline
            .insert_estimator
            .read()
            .map_err(|_| anyhow::anyhow!("insert-size estimator lock is poisoned"))?;
        Ok(estimator.is_locked().then(|| {
            let config = estimator.current();
            InsertModel {
                fitted: config.estimator_locked,
                min: config.insert_min,
                max: config.insert_max,
                mean: config.insert_mean,
                sd: config.insert_sd,
            }
        }))
    }

    pub(super) fn align_reads(&mut self, reads: Vec<ReadRecord>) -> Result<ScoredBatch> {
        let (mut scored, _) = self
            .pipeline
            .process_batch_scored(stage0_input::run(reads), &self.index)?;
        super::solid::prepare_batch(
            &mut scored,
            self.index.has_long_table(),
            self.pipeline
                .calibration
                .is_none()
                .then_some(&self.pipeline.config.mapq),
        )?;
        Ok(scored)
    }

    pub(super) fn align_files(
        &mut self,
        paths: &[PathBuf],
        mut sink: impl FnMut(ScoredBatch) -> Result<()>,
    ) -> Result<()> {
        let mut stream = ReadStream::new_multi_with_opts(
            paths,
            self.batch_bases,
            IngestMode::TwoFile,
            self.keep_comment,
        )?;
        while let Some(reads) = stream.next_batch()? {
            sink(self.align_reads(reads)?)?;
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "../../../tests/unit/solid_alignment.rs"]
mod tests;
