use super::solid_output::SolidOutput;
use super::solid_report::{Report, snapshot};
use std::fs::File;
use std::io::Write;

use anyhow::{Context, Result};
use clap::Parser;
use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};
use noodles_sam::{self as sam, alignment::RecordBuf};

use crate::bam::BamReader;
use crate::bam::pileup::{LiveRead, build_live_from_cram};
use crate::call::pedigree::parse_ploidy_file;
use crate::call::stream::{CallConfig, CallMode, CallSink};
use crate::cli::args::{MpileupArgs, PileupOutput, SolidArgs};
use crate::cli::commands::mpileup::{
    Fasta, PileupWriter, TextOutput, WindowOutput, load_fasta, run_mpileup_from_bams_with_writer,
};
use crate::regions::RegionSet;

use super::solid_windows::{SpilledWindow, WindowSpiller};

use kira_ls_aligner::cli::commands::mem::{FusedAlignerParams, build_short_pe_aligner};
use kira_ls_aligner::index::{Index, IndexConfig};
use kira_ls_aligner::io::read_reference;

/// Fused align → sort/markdup → mpileup → call pipeline in a single process.
pub fn cmd_solid(mut args: SolidArgs) -> Result<()> {
    if let Some(dir) = &args.export_jobs {
        anyhow::ensure!(
            args.window_mb > 0 && args.mpileup_max_depth > 0,
            "--export-jobs requires --window-mb and --mpileup-max-depth greater than zero"
        );
        anyhow::ensure!(
            !dir.try_exists()?,
            "job directory already exists: {}",
            dir.display()
        );
    }
    let call_cfg = build_call_config(&args)?;
    let mut out = SolidOutput::local(&args)?;
    args.load_mapq_profile()?;
    eprintln!(
        "[KIRA_SOLID] fused pipeline: align -> sort/markdup -> mpileup{}",
        if call_cfg.is_some() { " -> call" } else { "" }
    );

    // ── 1. Build the aligner + resolve/load the index ───────────────────────
    // Accept literal `\t` in --aligner-rg (shells don't expand it).
    let (aligner, path) = make_aligner(&args)?;
    let index = load_index(&args, path.as_deref())?;
    let mut reads = vec![args.aligner_r1.clone()];
    if let Some(r2) = &args.aligner_r2 {
        reads.push(r2.clone());
    }

    let mp_args = configured_pileup(&args, call_cfg.as_ref())?;
    let sample = sample_name(&args);

    if args.window_mb > 0 {
        return run_windowed(
            &args,
            aligner,
            index,
            &reads,
            &mp_args,
            &sample,
            call_cfg.as_ref(),
            out,
        );
    }

    // ── 2. Align → records, batch by batch, no SAM text ─────────────────────
    let t = std::time::Instant::now();
    let mut report = alignment_report(&args, &aligner, &index, None)?;
    let has_long = index.has_long_table();
    let mapq = args
        .aligner_mapq_calibration
        .is_none()
        .then(|| aligner.config().pipeline.mapq.clone());
    let header = parse_header(&aligner.sam_header_bytes(&index).context("SAM header")?)?;
    let dump_bam = std::env::var("KIRA_SOLID_DUMP_BAM").ok();
    let measure_lengths = nm_weight_enabled(&args);
    let compact = !args.bam_markdup && dump_bam.is_none();
    let mut lengths = ReadLengths::default();
    let mut live: Vec<LiveRead> = Vec::new();
    let mut aligned = 0usize;
    let mut records: Vec<RecordBuf> = Vec::new();
    let model = aligner
        .align_streaming_with_model(index, &reads, |mut batch| {
            prepare_batch(&mut batch, has_long, mapq.as_ref())?;
            let start = records.len();
            super::solid_records::append_batch_with_tags(
                batch,
                MAX_ALIGNMENTS,
                args.bam_markdup,
                Some(&header),
                dump_bam.is_some(),
                &mut records,
            )?;
            if let Some(r) = &mut report {
                for rec in &records[start..] {
                    r.reads.observe(rec);
                }
            }
            aligned += records.len() - start;
            if measure_lengths {
                lengths.observe(&records[start..]);
            }
            if compact {
                live.extend(
                    records
                        .drain(..)
                        .filter_map(|rb| build_live_from_cram(&rb, 0)),
                );
            }
            Ok(())
        })
        .context("alignment")?;
    if let Some(r) = &mut report {
        r.stage("alignment", t);
    }
    if compact {
        records.shrink_to_fit();
    }
    eprintln!(
        "[KIRA_SOLID] aligned {} records in {:.1}s (no SAM text)",
        aligned,
        t.elapsed().as_secs_f64()
    );

    // ── 4. Coordinate sort (+markdup) in RAM ────────────────────────────────
    let t = std::time::Instant::now();
    let sorted = if compact {
        use rayon::prelude::*;
        live.par_sort_by_key(|r| (r.ref_id, r.ref_start, r.is_reverse()));
        Vec::new()
    } else {
        super::solid_sort::sort_and_markdup(records, args.bam_markdup).context("sort/markdup")?
    };
    eprintln!(
        "[KIRA_SOLID] sorted{} {} records in {:.1}s",
        if args.bam_markdup { "+markdup" } else { "" },
        sorted.len() + live.len(),
        t.elapsed().as_secs_f64()
    );

    // KIRA_SOLID_DUMP_BAM=path — dump the post-markdup BAM for offline caller iteration.
    if let Some(r) = &mut report {
        r.stage("sort_and_markdup", t);
        for rec in sorted.iter().filter(|r| r.flags().is_duplicate()) {
            r.reads.observe_duplicate(rec);
        }
    }
    if let Some(dump) = dump_bam {
        use noodles_bam as bam;
        use noodles_sam::alignment::io::Write as _;
        let mut sorted_header = header.clone();
        if let Some(hd) = sorted_header.header_mut() {
            hd.other_fields_mut().insert(
                sam::header::record::value::map::header::tag::SORT_ORDER,
                "coordinate".into(),
            );
        }
        let path = std::path::Path::new(&dump);
        let temp = SolidOutput::temporary(path)?;
        let f = temp.reopen().context("create dump BAM")?;
        let mut w = bam::io::Writer::new(f);
        w.write_header(&sorted_header)
            .context("write dump BAM header")?;
        for rb in &sorted {
            w.write_alignment_record(&header, rb as &dyn sam::alignment::Record)
                .context("write dump BAM record")?;
        }
        w.try_finish().context("finish dump BAM")?;
        drop(w);
        temp.as_file().sync_all()?;
        temp.persist(path)?;
        eprintln!("[KIRA_SOLID] dumped post-markdup BAM -> {}", dump);
    }

    live.extend(
        sorted
            .into_iter()
            .filter_map(|rb| build_live_from_cram(&rb, 0)),
    );

    // ── 6. In-memory BamReader ──────────────────────────────────────────────
    let ref_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|k| k.to_string())
        .collect();
    let bam = BamReader::from_parts(live, header, vec![sample], ref_names);

    let t = std::time::Instant::now();
    let fasta = load_fasta(&args.aligner_ref)?;
    run_pileup(
        vec![bam],
        &mp_args,
        call_cfg.as_ref(),
        &fasta,
        lengths.mean(),
        &mut out,
    )?;
    let stats = out.finish_local(&args)?;
    if let Some(mut r) = report {
        r.stage("pileup_and_call", t);
        r.model(model);
        r.finish(
            &args,
            &args.output,
            snapshot(&mp_args).unwrap(),
            stats.unwrap(),
        )?;
    }
    eprintln!(
        "[KIRA_SOLID] mpileup{} -> {} in {:.1}s",
        if call_cfg.is_some() { "+call" } else { "" },
        args.output.display(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}

pub(super) fn alignment_report(
    args: &SolidArgs,
    aligner: &kira_ls_aligner::aligner_core::Aligner,
    index: &Index,
    prepared: Option<(&str, Option<&str>, Option<&str>)>,
) -> Result<Option<Report>> {
    use super::solid_jobs::hex_digest;
    use serde_json::json;
    use sha2::{Digest, Sha256};
    let Some(path) = &args.aligner_report else {
        return Ok(None);
    };
    anyhow::ensure!(
        path != &args.output && !path.try_exists()?,
        "alignment report needs a new, separate output file"
    );
    if let Some(ext) = &args.write_index {
        anyhow::ensure!(
            path != std::path::Path::new(&format!("{}.{}", args.output.display(), ext)),
            "pipeline report must be separate from the output index"
        );
    }
    let contigs: Vec<_> = index.reference.sequences.iter().enumerate().map(|(id, seq)| {
        let bases = index.ref_bases(id);
        Ok(json!({"name":seq.name, "length":bases.len(), "sha256":hex_digest(&Sha256::digest(bases))?}))
    }).collect::<Result<_>>()?;
    let cfg = aligner.config();
    let knobs: std::collections::BTreeMap<_, _> = kira_ls_aligner::knobs::KNOBS
        .iter()
        .filter(|k| k.name != "KIRA_INDEX_TMPDIR")
        .map(|k| {
            (
                k.name,
                kira_ls_aligner::knobs::value(k.name).unwrap_or_else(|_| k.default.to_owned()),
            )
        })
        .collect();
    let mut alt: Vec<_> = cfg.alt_contigs.iter().flat_map(|a| a.iter()).collect();
    alt.sort();
    let mut inputs = serde_json::Map::new();
    if let Some((reference, fai, index)) = prepared {
        inputs.insert("reference".into(), json!(reference));
        if let Some(fai) = fai {
            inputs.insert("fai".into(), json!(fai));
        }
        if let Some(index) = index {
            inputs.insert("index".into(), json!(index));
        }
    } else if let Some(fai) = super::solid_jobs::fingerprint_fai(&args.aligner_ref)? {
        inputs.insert("fai".into(), json!(fai));
    }
    for (name, path) in [
        ("reference", prepared.is_none().then_some(&args.aligner_ref)),
        ("r1", Some(&args.aligner_r1)),
        ("r2", args.aligner_r2.as_ref()),
        (
            "index",
            args.aligner_index.as_ref().filter(|_| prepared.is_none()),
        ),
        (
            "ploidy",
            args.call_ploidy_file.as_ref().filter(|_| args.call),
        ),
    ] {
        if let Some(path) = path {
            anyhow::ensure!(
                path.is_file(),
                "pipeline checksums require regular input files: {}",
                path.display()
            );
            let file = File::open(path).with_context(|| format!("hash {}", path.display()))?;
            inputs.insert(
                name.to_owned(),
                json!(super::solid_jobs::fingerprint_file(file)?),
            );
        }
    }
    let settings = json!({
        "input_sha256":inputs,
        "mark_duplicates":args.bam_markdup, "sample":sample_name(args), "read_group":read_group(args),
        "pileup":{"min_mq":args.mpileup_min_mq, "min_bq":args.mpileup_min_bq,
            "max_depth":args.mpileup_max_depth,"nm_weight":args.mpileup_nm_weight,
            "indel_realign":args.mpileup_indel_realign,"annotate":args.mpileup_annotate},
        "caller":{"enabled":args.call,"legacy":args.legacy_call,"consensus":args.call_consensus,
            "prior":args.call_prior,"ploidy":args.call_ploidy,"sex":args.call_sex,
            "annotate":args.call_annotate},
        "output":{"format":args.output_type.as_deref().unwrap_or("v"),"index":args.write_index,"gvcf":args.gvcf},
        "window_mb":args.window_mb,
        "contigs":contigs, "alt_contigs":alt,
        "short":[index.short.k,index.short.w,index.short.max_occ],
        "long":index.has_long_table().then_some([index.long.k,index.long.w,index.long.max_occ]),
        "knobs":knobs, "insert_prior":args.aligner_insert_size,
        "paired":args.aligner_r2.is_some(),"mixed_lengths":args.aligner_mixed_lengths,"batch_bases":args.aligner_batch,
        "mapq_profile_sha256":args.aligner_mapq_calibration.as_ref().map(|text| hex_digest(&Sha256::digest(text.as_bytes()))).transpose()?,
        "pipeline":kira_ls_aligner::aligner_core::config_fingerprint(&cfg.pipeline, cfg.threads, cfg.batch_bases),
        "backend":format!("{:?}", kira_ls_aligner::simd::detect_cached()),
        "kira_bt":env!("CARGO_PKG_VERSION"),"algorithm":kira_ls_aligner::VERSION
    });
    let mp = configured_pileup(args, build_call_config(args)?.as_ref())?;
    let mut data = json!({"settings":settings,"execution":{"threads":args.threads,"windows":0,"jobs":0,"stage_ms":{}}});
    let pileup = &mut data["settings"]["pileup"];
    pileup["variants_only"] = mp.variants_only.into();
    pileup["emit_reference"] = mp.emit_reference.into();
    pileup["min_alt_reads"] = mp.min_alt_reads.into();
    pileup["min_af"] = mp.min_af.into();
    pileup["min_qual"] = mp.min_qual.into();
    pileup["annotate"] = mp.annotate.join(",").into();
    Ok(Some(Report {
        path: std::path::absolute(path)?,
        data,
        reads: Default::default(),
    }))
}

impl Report {
    fn model(&mut self, model: kira_ls_aligner::pipeline::pairing::PairedConfig) {
        if model.is_paired() {
            self.data["insert_model"] = serde_json::json!({"min":model.insert_min,"max":model.insert_max,"mean":model.insert_mean,"sd":model.insert_sd,"fitted":model.estimator_locked});
        }
    }
}

fn read_group(args: &SolidArgs) -> Option<String> {
    args.aligner_rg.as_ref().map(|s| s.replace("\\t", "\t"))
}

pub(super) fn sample_name(args: &SolidArgs) -> String {
    read_group(args)
        .as_deref()
        .and_then(|rg| rg.split('\t').find_map(|f| f.strip_prefix("SM:")))
        .map(|s| s.to_string())
        .unwrap_or_else(|| "sample".to_string())
}

pub(super) fn make_aligner(
    args: &SolidArgs,
) -> Result<(
    kira_ls_aligner::aligner_core::Aligner,
    Option<std::path::PathBuf>,
)> {
    let paired = args.aligner_r2.is_some();
    let n_files = if paired { 2 } else { 1 };
    let params = FusedAlignerParams {
        reference: args.aligner_ref.clone(),
        index: args.aligner_index.clone(),
        threads: args.threads,
        num_p_threads: None,
        num_e_threads: None,
        batch_bases: args.aligner_batch,
        read_group: read_group(args),
        paired,
        interleaved: false,
        insert_size: None,
        insert_window: args.aligner_insert_size.clone(),
        n_read_files: n_files,
    };
    let (mut aligner, index) = build_short_pe_aligner(&params)?;
    aligner = aligner.with_downstream_program("kira-bt", env!("CARGO_PKG_VERSION"))?;
    if let Some(profile) = &args.aligner_mapq_calibration {
        aligner = aligner
            .with_mapq_calibration(profile.as_bytes())
            .context("load MAPQ calibration")?;
    }
    Ok((aligner, index))
}

pub(super) fn load_index(args: &SolidArgs, path: Option<&std::path::Path>) -> Result<Index> {
    let index = match path {
        Some(p) => {
            eprintln!("[KIRA_SOLID] loading index {}", p.display());
            let index = Index::load(p).context("load index")?;
            index
                .verify_reference(&args.aligner_ref)
                .context("verify indexed reference")?;
            index
        }
        None => {
            eprintln!(
                "[KIRA_SOLID] building index in memory from {}",
                args.aligner_ref.display()
            );
            let reference = read_reference(&args.aligner_ref).context("load reference")?;
            let config = if args.aligner_mixed_lengths {
                IndexConfig::default()
            } else {
                IndexConfig::short_reads()
            };
            Index::try_build(reference, config).context("build alignment index")?
        }
    };
    Ok(index)
}

pub(super) fn prepare_batch(
    batch: &mut kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch,
    has_long: bool,
    mapq: Option<&kira_ls_aligner::mapq::MapqConfig>,
) -> Result<()> {
    anyhow::ensure!(
        has_long || batch.reads.iter().all(|r| r.seq.len() < 500),
        "reads of 500 bases or longer require --aligner-mixed-lengths or an index with a long-read table"
    );
    if let Some(config) = mapq {
        super::solid_alignment::resolve_pair_mapq(batch, config);
    }
    Ok(())
}

/// Run the pileup, piping each site through the caller when one is configured.
fn run_pileup<W: PileupWriter>(
    bams: Vec<BamReader>,
    mp_args: &MpileupArgs,
    call_cfg: Option<&CallConfig>,
    fasta: &Fasta,
    mean_read_len: Option<usize>,
    out: &mut W,
) -> Result<()> {
    let Some(cfg) = call_cfg.filter(|_| matches!(mp_args.stage, PileupOutput::Standard)) else {
        return run_mpileup_from_bams_with_writer(
            bams,
            mp_args,
            Some(fasta),
            mean_read_len,
            None,
            out,
        )
        .context("mpileup");
    };
    let mut sink = CallSink::new(out, cfg.clone()).context("call stage")?;
    run_mpileup_from_bams_with_writer(
        bams,
        mp_args,
        Some(fasta),
        mean_read_len,
        None,
        &mut TextOutput(&mut sink),
    )
    .context("mpileup")?;
    sink.finish().context("call stage")?;
    Ok(())
}

pub(super) fn nm_weight_enabled(args: &SolidArgs) -> bool {
    args.mpileup_nm_weight != crate::bam::baq::NmWeight::OFF
}

#[derive(Default)]
struct ReadLengths {
    bases: u64,
    reads: u64,
}

impl ReadLengths {
    fn observe(&mut self, records: &[RecordBuf]) {
        for record in records {
            let flags = record.flags();
            if !flags.is_unmapped() && !flags.is_secondary() && !flags.is_supplementary() {
                self.bases += record.sequence().len() as u64;
                self.reads += 1;
            }
        }
    }

    fn mean(&self) -> Option<usize> {
        self.bases.checked_div(self.reads).map(|mean| mean as usize)
    }
}

/// Assemble the call-stage config, or `None` when `--call` is off.
pub(super) fn build_call_config(args: &SolidArgs) -> Result<Option<CallConfig>> {
    args.validate()?;
    let tags = crate::bam::AnnotateSpec::parse_strict(&args.mpileup_annotate)
        .context("--mpileup-annotate")?;
    if !args.call {
        return Ok(None);
    }
    let mut emit_gq = tags.fmt_gq;
    let mut emit_gp = false;
    if let Some(spec) = &args.call_annotate {
        for tag in spec.split(',').map(str::trim) {
            match tag.to_ascii_uppercase().as_str() {
                "GQ" | "FORMAT/GQ" | "FMT/GQ" => emit_gq = true,
                "GP" | "FORMAT/GP" | "FMT/GP" => emit_gp = true,
                _ => anyhow::bail!("unsupported --call-annotate tag {tag:?}; expected GQ or GP"),
            }
        }
    }
    let mut ploidy_regions = match &args.call_ploidy_file {
        Some(p) => {
            parse_ploidy_file(p).with_context(|| format!("--call-ploidy-file {}", p.display()))?
        }
        None => Vec::new(),
    };
    for region in &ploidy_regions {
        anyhow::ensure!(
            region.beg <= region.end && region.ploidy <= 2,
            "invalid --call-ploidy-file interval or ploidy for {}:{}-{}",
            region.chrom,
            region.beg,
            region.end
        );
    }
    if let Some(sex) = &args.call_sex {
        anyhow::ensure!(
            sex != "*" && ploidy_regions.iter().any(|region| region.sex == *sex),
            "--call-sex label {sex:?} has no matching rows in --call-ploidy-file"
        );
        ploidy_regions.reverse();
        ploidy_regions.sort_by_key(|region| {
            (
                region.chrom == "*",
                region.sex == "*",
                std::cmp::Reverse(region.beg),
                region.end,
            )
        });
    }
    ploidy_regions.retain(|region| {
        region.sex == "*" || args.call_sex.as_deref() == Some(region.sex.as_str())
    });
    for region in &mut ploidy_regions {
        "*".clone_into(&mut region.sex);
    }
    let cfg = CallConfig {
        mode: if args.call_consensus {
            CallMode::Consensus
        } else {
            CallMode::Multiallelic
        },
        variants_only: args.mpileup_variants_only && args.gvcf.is_none(),
        emit_gq,
        emit_gp,
        hide_pl: !tags.fmt_pl,
        theta: args.call_prior,
        ploidy: args.call_ploidy,
        ploidy_regions,
        sex_map: Default::default(),
        samples: None,
        samples_file: None,
        ..CallConfig::default()
    };
    cfg.validate()?;
    Ok(Some(cfg))
}

/// The fused aligner is configured for primary-only output.
pub(super) const MAX_ALIGNMENTS: usize = 1;

pub(super) fn parse_header(bytes: &[u8]) -> Result<sam::Header> {
    sam::io::Reader::new(std::io::Cursor::new(bytes))
        .read_header()
        .context("parse SAM header")
}

/// Assemble the mpileup arguments shared by both execution paths.
pub(super) fn build_mpileup_args(args: &SolidArgs) -> Result<MpileupArgs> {
    let mut argv: Vec<String> = vec![
        "solid-mpileup".to_string(),
        "--native-layout".to_string(),
        "--output".to_string(),
        args.output.display().to_string(),
        "--fasta-ref".to_string(),
        args.aligner_ref.display().to_string(),
        "--annotate".to_string(),
        args.mpileup_annotate.clone(),
        "--threads".to_string(),
        args.threads.to_string(),
        "--max-depth".to_string(),
        args.mpileup_max_depth.to_string(),
    ];
    if args.mpileup_variants_only {
        argv.push("--variants-only".to_string());
    }
    if args.mpileup_min_mq > 0 {
        argv.push("--min-MQ".to_string());
        argv.push(args.mpileup_min_mq.to_string());
    }
    argv.push("--min-BQ".to_string());
    argv.push(args.mpileup_min_bq.to_string());
    argv.push("--nm-weight".to_string());
    argv.push(args.mpileup_nm_weight.to_string());
    argv.push("--indel-realign".to_string());
    argv.push(args.mpileup_indel_realign.as_str().to_string());
    // run_mpileup_from_bams ignores `inputs`; satisfy the required positional.
    argv.push("<mem>".to_string());
    MpileupArgs::try_parse_from(&argv).context("assemble mpileup args")
}

fn configured_pileup(args: &SolidArgs, config: Option<&CallConfig>) -> Result<MpileupArgs> {
    let mut mp = build_mpileup_args(args)?;
    if args.gvcf.is_some() {
        mp.emit_reference = true;
        mp.annotate.push("DP".to_owned());
    }
    if args.aligner_report.is_some() || args.collect_metrics {
        mp.observations = Some(Default::default());
    }
    if args.call && args.legacy_call {
        mp.annotate.push("PL".to_string());
    }
    if args.call && !args.legacy_call {
        mp.min_alt_reads = 1;
        mp.min_af = 0.0;
        mp.min_qual = 0;
        mp.min_ireads = 1;
        mp.gap_frac = 0.0;
        mp.stage = PileupOutput::Call(Box::new(
            config.context("missing SOLID caller settings")?.clone(),
        ));
    }
    Ok(mp)
}

fn run_windowed(
    args: &SolidArgs,
    aligner: kira_ls_aligner::aligner_core::Aligner,
    index: Index,
    reads: &[std::path::PathBuf],
    mp_args: &MpileupArgs,
    sample: &str,
    call_cfg: Option<&CallConfig>,
    mut out: SolidOutput,
) -> Result<()> {
    use super::solid_windows::resolve_tmpdir;

    let window_len = args.window_mb.saturating_mul(1_000_000).max(1_000_000);
    let tmp_root = match &args.export_jobs {
        Some(dir) => resolve_tmpdir(None, dir),
        None => resolve_tmpdir(args.window_tmpdir.as_deref(), &args.output),
    };
    std::fs::create_dir_all(&tmp_root).context("create window scratch root")?;
    let scratch_guard = tempfile::Builder::new()
        .prefix("kira-solid-win-")
        .tempdir_in(&tmp_root)?;
    let scratch = scratch_guard.path().to_path_buf();
    eprintln!(
        "[KIRA_SOLID] windowed mode: {} Mb windows, scratch {}",
        window_len / 1_000_000,
        scratch.display()
    );

    // ── Phase 1: align and spill ────────────────────────────────────────────
    let t = std::time::Instant::now();
    let mut report = alignment_report(args, &aligner, &index, None)?;
    let has_long = index.has_long_table();
    let mapq = args
        .aligner_mapq_calibration
        .is_none()
        .then(|| aligner.config().pipeline.mapq.clone());
    let header_bytes = aligner.sam_header_bytes(&index).context("SAM header")?;
    let header = parse_header(&header_bytes)?;
    let measure_lengths = nm_weight_enabled(args);
    let mut lengths = ReadLengths::default();
    let mut spiller = if args.bam_markdup {
        WindowSpiller::with_duplicate_anchors(scratch.clone(), window_len)
    } else if args.mpileup_max_depth > 0 {
        WindowSpiller::with_start_positions(scratch.clone(), window_len)
    } else {
        WindowSpiller::with_mate_context(scratch.clone(), window_len, false)
    };
    let mut batch_records: Vec<RecordBuf> = Vec::new();
    let mut total: u64 = 0;
    let model = {
        let hdr = &header;
        let spiller_ref = &mut spiller;
        let batch_buf = &mut batch_records;
        let total_ref = &mut total;
        let report_ref = &mut report;
        let lengths_ref = &mut lengths;
        aligner
            .align_streaming_with_model(index, reads, move |mut batch| {
                // Spilled as produced; only one batch is ever resident.
                batch_buf.clear();
                prepare_batch(&mut batch, has_long, mapq.as_ref())?;
                super::solid_records::append_batch_with_tags(
                    batch,
                    MAX_ALIGNMENTS,
                    args.bam_markdup,
                    Some(hdr),
                    false,
                    batch_buf,
                )?;
                if measure_lengths {
                    lengths_ref.observe(batch_buf);
                }
                for rec in batch_buf.iter_mut() {
                    if let Some(r) = report_ref {
                        r.reads.observe(rec);
                    }
                    if args.bam_markdup {
                        let order = *total_ref;
                        rec.data_mut()
                            .insert(SPILL_ORDER_LOW, Value::from(order as u32));
                        rec.data_mut()
                            .insert(SPILL_ORDER_HIGH, Value::from((order >> 32) as u32));
                    }
                    spiller_ref.push(hdr, rec)?;
                    *total_ref += 1;
                }
                Ok(())
            })
            .context("alignment")?
    };
    drop(batch_records);
    let unplaced = spiller.unplaced_records();
    let mean_read_len = lengths.mean();
    let windows = spiller.finish_covered().context("finish window spill")?;
    let windows = if args.bam_markdup {
        let ordered = scratch.join("coordinate");
        std::fs::create_dir(&ordered).context("create coordinate spill directory")?;
        mark_duplicates_and_rebucket(
            &header,
            &windows,
            ordered,
            window_len,
            report.as_mut().map(|r| &mut r.reads),
        )?
    } else {
        windows
    };
    eprintln!(
        "[KIRA_SOLID] aligned {total} records into {} window(s) ({unplaced} unplaced) in {:.1}s",
        windows.len(),
        t.elapsed().as_secs_f64()
    );

    if let Some(r) = &mut report {
        r.model(model);
        r.stage("alignment_and_spill", t);
        r.data["execution"]["windows"] = windows.len().into();
    }
    if let Some(dir) = &args.export_jobs {
        if let Some(r) = &report {
            r.save(&scratch)?;
        }
        super::solid_jobs::export_jobs(
            &scratch,
            args,
            &header_bytes,
            sample,
            &windows,
            mean_read_len,
            None,
        )?;
        std::fs::create_dir(dir)
            .with_context(|| format!("reserve job directory {}", dir.display()))?;
        for entry in std::fs::read_dir(&scratch)? {
            let entry = entry?;
            if entry.file_name() == "manifest.json" {
                continue;
            }
            std::fs::rename(entry.path(), dir.join(entry.file_name()))?;
        }
        std::fs::rename(scratch.join("manifest.json"), dir.join("manifest.json"))?;
        eprintln!("[KIRA_SOLID] exported jobs to {}", dir.display());
        return Ok(());
    }

    let t = std::time::Instant::now();
    write_windowed_vcf(
        args,
        (mp_args, call_cfg),
        &header,
        sample,
        &windows,
        mean_read_len,
        None,
        &mut out,
    )?;
    let stats = out.finish_local(args)?;
    if let Some(mut r) = report {
        r.stage("pileup_and_call", t);
        r.finish(
            args,
            &args.output,
            snapshot(mp_args).unwrap(),
            stats.unwrap(),
        )?;
    }
    eprintln!(
        "[KIRA_SOLID] called {} window(s) -> {} in {:.1}s",
        windows.len(),
        args.output.display(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}

#[derive(Clone, Copy)]
pub(super) struct PileupRange {
    pub(super) emit: (u64, u64),
    pub(super) starts: (u64, u64),
}

pub(super) fn run_exported_contig<W: Write>(
    args: &SolidArgs,
    header: &sam::Header,
    sample: &str,
    windows: &[SpilledWindow],
    mean_read_len: Option<usize>,
    range: Option<PileupRange>,
    out: &mut W,
) -> Result<Option<crate::cli::args::SiteCounts>> {
    let call_cfg = build_call_config(args)?;
    let mp_args = configured_pileup(args, call_cfg.as_ref())?;
    write_windowed_vcf(
        args,
        (&mp_args, call_cfg.as_ref()),
        header,
        sample,
        windows,
        mean_read_len,
        range,
        &mut TextOutput(out),
    )?;
    Ok(snapshot(&mp_args))
}

fn write_windowed_vcf<W: PileupWriter>(
    args: &SolidArgs,
    (mp_args, call_cfg): (&MpileupArgs, Option<&CallConfig>),
    header: &sam::Header,
    sample: &str,
    windows: &[SpilledWindow],
    mean_read_len: Option<usize>,
    range: Option<PileupRange>,
    out: &mut W,
) -> Result<()> {
    if let Some(cfg) = call_cfg.filter(|_| args.legacy_call) {
        let mut sink = CallSink::new(out, cfg.clone()).context("call stage")?;
        run_windowed_pileup(
            args,
            mp_args,
            header,
            sample,
            windows,
            mean_read_len,
            range,
            &mut TextOutput(&mut sink),
        )?;
        sink.finish().context("call stage")?;
    } else {
        run_windowed_pileup(
            args,
            mp_args,
            header,
            sample,
            windows,
            mean_read_len,
            range,
            out,
        )?;
    }
    Ok(())
}

pub(super) fn write_exported_pileup<W: Write>(
    (args, cfg): (&SolidArgs, &CallConfig),
    header: &sam::Header,
    sample: &str,
    windows: &[SpilledWindow],
    mean_read_len: Option<usize>,
    range: PileupRange,
    out: &mut W,
) -> Result<Option<crate::cli::args::SiteCounts>> {
    let mut mp_args = configured_pileup(args, Some(cfg))?;
    if let PileupOutput::Call(cfg) = mp_args.stage {
        mp_args.stage = PileupOutput::Evidence(cfg);
    }
    run_windowed_pileup(
        args,
        &mp_args,
        header,
        sample,
        windows,
        mean_read_len,
        Some(range),
        &mut TextOutput(out),
    )?;
    Ok(snapshot(&mp_args))
}

pub(super) const SPILL_ORDER_LOW: Tag = Tag::new(b'z', b'l');
pub(super) const SPILL_ORDER_HIGH: Tag = Tag::new(b'z', b'h');

pub(super) fn mark_duplicates_and_rebucket(
    header: &sam::Header,
    windows: &[SpilledWindow],
    directory: std::path::PathBuf,
    window_len: u32,
    mut stats: Option<&mut super::solid_read_stats::ReadStats>,
) -> Result<Vec<SpilledWindow>> {
    let mut spiller = WindowSpiller::with_start_positions(directory, window_len);
    for window in windows {
        let (_, records) = window.load().context("load duplicate window")?;
        let records =
            super::solid_sort::sort_and_markdup(records, true).context("mark duplicates")?;
        for record in &records {
            if record.flags().is_duplicate()
                && let Some(s) = &mut stats
            {
                s.observe_duplicate(record);
            }
            spiller.push(header, record)?;
        }
        window.remove();
    }
    spiller.finish_covered().context("finish coordinate spill")
}

pub(super) fn spill_order(record: &RecordBuf) -> u64 {
    let data = record.data();
    let part = |tag| data.get(&tag).and_then(Value::as_int).unwrap_or_default() as u64;
    (part(SPILL_ORDER_HIGH) << 32) | part(SPILL_ORDER_LOW)
}

fn run_windowed_pileup<W: PileupWriter>(
    args: &SolidArgs,
    mp_args: &MpileupArgs,
    header: &sam::Header,
    sample: &str,
    windows: &[SpilledWindow],
    mean_read_len: Option<usize>,
    range: Option<PileupRange>,
    out: &mut W,
) -> Result<()> {
    let ref_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|k| k.to_string())
        .collect();
    let make_bam = |records| {
        BamReader::from_parts(
            records,
            header.clone(),
            vec![sample.to_string()],
            ref_names.clone(),
        )
    };
    let mut fasta = load_fasta(&args.aligner_ref)?;
    if windows.is_empty() {
        return run_mpileup_from_bams_with_writer(
            vec![make_bam(Vec::new())],
            mp_args,
            Some(&fasta),
            mean_read_len,
            None,
            out,
        )
        .context("mpileup");
    }

    if args.bam_markdup || args.mpileup_max_depth > 0 {
        let report_progress = std::env::var_os("KIRA_SOLID_PROGRESS").is_some();
        let report_timing = std::env::var_os("KIRA_BT_TIMING").is_some();
        let mut loaded_windows = 0;
        for (i, contig_windows) in windows.chunk_by(|a, b| a.id.0 == b.id.0).enumerate() {
            let ref_id = contig_windows[0].id.0;
            let name = ref_names
                .get(ref_id)
                .with_context(|| format!("unknown reference sequence ID {ref_id}"))?;
            fasta.evict_except(name);
            let region = range
                .map(|r| {
                    let mut set = RegionSet::default();
                    set.add(name, u32::try_from(r.emit.0)?, u32::try_from(r.emit.1)?);
                    Ok::<_, anyhow::Error>(set)
                })
                .transpose()?;
            let mut reads = contig_windows.iter().map(|window| {
                if report_progress {
                    eprintln!("[KIRA_SOLID_PROGRESS] {loaded_windows} {}", windows.len());
                }
                let starts = range
                    .filter(|_| mean_read_len.is_some() || !nm_weight_enabled(args))
                    .map(|r| r.starts);
                let (window_header, reads) = window
                    .load_pileup(starts, args.bam_markdup, report_timing)
                    .context("load pileup window")?;
                anyhow::ensure!(
                    window_header.reference_sequences() == header.reference_sequences(),
                    "reference dictionary differs in spill {}",
                    window.path.display()
                );
                window.remove();
                loaded_windows += 1;
                Ok(reads)
            });
            run_mpileup_from_bams_with_writer(
                vec![make_bam(Vec::new())],
                mp_args,
                Some(&fasta),
                mean_read_len,
                Some(WindowOutput::Batches {
                    reads: &mut reads,
                    region: region.as_ref(),
                    write_header: i == 0,
                }),
                out,
            )
            .context("mpileup")?;
        }
        if report_progress {
            eprintln!("[KIRA_SOLID_PROGRESS] {loaded_windows} {}", windows.len());
        }
        return Ok(());
    }

    let mut previous_ref_id = None;
    for (i, window) in windows.iter().enumerate() {
        let (ref_id, window_id) = window.id;
        let name = ref_names
            .get(ref_id)
            .with_context(|| format!("unknown reference sequence ID {ref_id}"))?;
        if previous_ref_id != Some(ref_id) {
            fasta.evict_except(name);
            previous_ref_id = Some(ref_id);
        }

        let seq = header
            .reference_sequences()
            .get_index(ref_id)
            .with_context(|| format!("unknown reference sequence ID {ref_id}"))?
            .1;
        let width = window.window_len() as u64;
        let lo = u64::from(window_id) * width + 1;
        let hi = ((u64::from(window_id) + 1) * width)
            .min(usize::from(seq.length()) as u64)
            .min(u64::from(u32::MAX));
        anyhow::ensure!(lo <= hi, "window starts beyond the end of {name}");
        let mut region = RegionSet::default();
        region.add(name, lo as u32, hi as u32);

        let (_, records) = window.load().context("load window")?;
        let sorted = super::solid_sort::sort_and_markdup(records, false).context("sort window")?;
        let live = sorted
            .into_iter()
            .filter_map(|rb| build_live_from_cram(&rb, 0))
            .collect();

        run_mpileup_from_bams_with_writer(
            vec![make_bam(live)],
            mp_args,
            Some(&fasta),
            mean_read_len,
            Some(WindowOutput::Region {
                region: &region,
                write_header: i == 0,
            }),
            out,
        )
        .context("mpileup")?;
        window.remove();
    }
    Ok(())
}
