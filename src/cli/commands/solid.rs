use std::fs::File;
use std::io::{BufWriter, Write as _};

use anyhow::{Context, Result};
use clap::Parser;
use noodles_sam::{self as sam, alignment::RecordBuf};

use crate::bam::BamReader;
use crate::bam::pileup::{LiveRead, build_live_from_cram};
use crate::call::pedigree::parse_ploidy_file;
use crate::call::stream::{CallConfig, CallMode, CallSink};
use crate::cli::args::{MpileupArgs, SolidArgs};
use crate::cli::commands::mpileup::{Fasta, load_fasta, run_mpileup_from_bams_with_reference};

use kira_ls_aligner::cli::commands::mem::{FusedAlignerParams, build_short_pe_aligner};
use kira_ls_aligner::index::{Index, IndexConfig};
use kira_ls_aligner::io::read_reference;

/// Fused align → sort/markdup → mpileup → call pipeline in a single process.
/// Records flow in memory between stages; only the output VCF touches disk.
pub fn cmd_solid(args: SolidArgs) -> Result<()> {
    let call_cfg = build_call_config(&args)?;
    eprintln!(
        "[KIRA_SOLID] fused pipeline (in-memory): align -> sort/markdup -> mpileup{}",
        if call_cfg.is_some() { " -> call" } else { "" }
    );

    // ── 1. Build the aligner + resolve/load the index ───────────────────────
    // Accept literal `\t` in --aligner-rg (shells don't expand it).
    let read_group = args.aligner_rg.as_ref().map(|s| s.replace("\\t", "\t"));
    let paired = args.aligner_r2.is_some();
    let n_files = if paired { 2 } else { 1 };
    let params = FusedAlignerParams {
        reference: args.aligner_ref.clone(),
        index: args.aligner_index.clone(),
        threads: args.threads,
        num_p_threads: None,
        num_e_threads: None,
        batch_bases: args.aligner_batch,
        read_group: read_group.clone(),
        paired,
        interleaved: false,
        insert_size: None,
        insert_window: args.aligner_insert_size.clone(),
        n_read_files: n_files,
    };
    let (aligner, idx_path) = build_short_pe_aligner(&params)?;
    let index = match idx_path {
        Some(p) => {
            eprintln!("[KIRA_SOLID] loading index {}", p.display());
            Index::load(&p).context("load index")?
        }
        None => {
            eprintln!(
                "[KIRA_SOLID] building index in memory from {}",
                args.aligner_ref.display()
            );
            let reference = read_reference(&args.aligner_ref).context("load reference")?;
            Index::build(reference, IndexConfig::default())
        }
    };
    let mut reads = vec![args.aligner_r1.clone()];
    if let Some(r2) = &args.aligner_r2 {
        reads.push(r2.clone());
    }

    let mp_args = build_mpileup_args(&args)?;
    let sample = read_group
        .as_deref()
        .and_then(|rg| rg.split('\t').find_map(|f| f.strip_prefix("SM:")))
        .map(|s| s.to_string())
        .unwrap_or_else(|| "sample".to_string());

    if args.window_mb > 0 {
        return run_windowed(
            &args,
            aligner,
            index,
            &reads,
            &mp_args,
            &sample,
            call_cfg.as_ref(),
        );
    }

    // ── 2. Align → records, batch by batch, no SAM text ─────────────────────
    let t = std::time::Instant::now();
    let header = parse_header(&aligner.sam_header_bytes(&index).context("SAM header")?)?;
    let measure_lengths = nm_weight_enabled(&args);
    let mut records: Vec<RecordBuf> = Vec::new();
    aligner
        .align_streaming(index, &reads, |batch| {
            super::solid_records::append_batch_with_markdup(
                batch,
                MAX_ALIGNMENTS,
                args.bam_markdup,
                &mut records,
            );
            Ok(())
        })
        .context("alignment")?;
    let mut lengths = ReadLengths::default();
    if measure_lengths {
        lengths.observe(&records);
    }
    eprintln!(
        "[KIRA_SOLID] aligned {} records in {:.1}s (no SAM text)",
        records.len(),
        t.elapsed().as_secs_f64()
    );

    // ── 4. Coordinate sort (+markdup) in RAM ────────────────────────────────
    let t = std::time::Instant::now();
    let sorted =
        super::solid_sort::sort_and_markdup(records, args.bam_markdup).context("sort/markdup")?;
    eprintln!(
        "[KIRA_SOLID] sorted{} {} records in {:.1}s",
        if args.bam_markdup { "+markdup" } else { "" },
        sorted.len(),
        t.elapsed().as_secs_f64()
    );

    // KIRA_SOLID_DUMP_BAM=path — dump the post-markdup BAM for offline caller iteration.
    if let Ok(dump) = std::env::var("KIRA_SOLID_DUMP_BAM") {
        use noodles_bam as bam;
        use noodles_sam::alignment::io::Write as _;
        let f = File::create(&dump).context("create dump BAM")?;
        let mut w = bam::io::Writer::new(f);
        w.write_header(&header).context("write dump BAM header")?;
        for rb in &sorted {
            w.write_alignment_record(&header, rb as &dyn sam::alignment::Record)
                .context("write dump BAM record")?;
        }
        w.try_finish().context("finish dump BAM")?;
        eprintln!("[KIRA_SOLID] dumped post-markdup BAM -> {}", dump);
    }

    // ── 5. RecordBuf → LiveRead (mpileup's record form) ─────────────────────
    // Consume `sorted` as we go: each `RecordBuf` is dropped right after its
    // `LiveRead` is built, so the two representations never both exist in full.
    // Iterating by reference instead keeps a complete second copy of every
    // alignment resident for the rest of the run.
    let live: Vec<LiveRead> = sorted
        .into_iter()
        .filter_map(|rb| build_live_from_cram(&rb, 0))
        .collect();

    // ── 6. In-memory BamReader ──────────────────────────────────────────────
    let ref_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|k| k.to_string())
        .collect();
    let bam = BamReader::from_parts(live, header, vec![sample], ref_names);

    // ── 7. mpileup (→ call) → VCF (the only disk write) ─────────────────────
    let mut out =
        BufWriter::with_capacity(1 << 20, File::create(&args.output).context("create VCF")?);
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
    out.flush().context("flush VCF")?;
    eprintln!(
        "[KIRA_SOLID] mpileup{} -> {} in {:.1}s",
        if call_cfg.is_some() { "+call" } else { "" },
        args.output.display(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Run the pileup, piping each site through the caller when one is configured.
fn run_pileup<W: std::io::Write>(
    bams: Vec<BamReader>,
    mp_args: &MpileupArgs,
    call_cfg: Option<&CallConfig>,
    fasta: &Fasta,
    mean_read_len: Option<usize>,
    out: &mut W,
) -> Result<()> {
    let Some(cfg) = call_cfg else {
        return run_mpileup_from_bams_with_reference(
            bams,
            mp_args,
            Some(fasta),
            mean_read_len,
            out,
        )
        .context("mpileup");
    };
    let mut sink = CallSink::new(out, cfg.clone()).context("call stage")?;
    run_mpileup_from_bams_with_reference(bams, mp_args, Some(fasta), mean_read_len, &mut sink)
        .context("mpileup")?;
    sink.finish().context("call stage")?;
    Ok(())
}

fn nm_weight_enabled(args: &SolidArgs) -> bool {
    !matches!(args.mpileup_nm_weight.trim(), "" | "off" | "0")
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
fn build_call_config(args: &SolidArgs) -> Result<Option<CallConfig>> {
    if !args.call {
        return Ok(None);
    }
    let mut emit_gq = false;
    let mut emit_gp = false;
    if let Some(spec) = &args.call_annotate {
        for t in spec.split(',').map(str::trim) {
            if t.eq_ignore_ascii_case("GQ") {
                emit_gq = true;
            }
            if t.eq_ignore_ascii_case("GP") {
                emit_gp = true;
            }
        }
    }
    let ploidy_regions = match &args.call_ploidy_file {
        Some(p) => {
            parse_ploidy_file(p).with_context(|| format!("--call-ploidy-file {}", p.display()))?
        }
        None => Vec::new(),
    };
    let cfg = CallConfig {
        mode: if args.call_consensus {
            CallMode::Consensus
        } else {
            CallMode::Multiallelic
        },
        variants_only: args.mpileup_variants_only,
        emit_gq,
        emit_gp,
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
const MAX_ALIGNMENTS: usize = 1;

fn parse_header(bytes: &[u8]) -> Result<sam::Header> {
    sam::io::Reader::new(std::io::Cursor::new(bytes))
        .read_header()
        .context("parse SAM header")
}

/// Assemble the mpileup arguments shared by both execution paths.
fn build_mpileup_args(args: &SolidArgs) -> Result<MpileupArgs> {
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
    argv.push(args.mpileup_nm_weight.clone());
    argv.push("--indel-realign".to_string());
    argv.push(args.mpileup_indel_realign.clone());
    // run_mpileup_from_bams ignores `inputs`; satisfy the required positional.
    argv.push("<mem>".to_string());
    MpileupArgs::try_parse_from(&argv).context("assemble mpileup args")
}

/// Windowed execution: spill alignments to per-window temporary BAMs, then sort,
/// deduplicate and call one window at a time.
///
/// Peak memory becomes one window's depth rather than the whole run, at the cost
/// of writing the alignments to scratch once. See `solid_windows` for the
/// boundary handling — reads that straddle a window are written to both sides.
fn run_windowed(
    args: &SolidArgs,
    aligner: kira_ls_aligner::aligner_core::Aligner,
    index: Index,
    reads: &[std::path::PathBuf],
    mp_args: &MpileupArgs,
    sample: &str,
    call_cfg: Option<&CallConfig>,
) -> Result<()> {
    use super::solid_windows::{WindowSpiller, resolve_tmpdir};

    let window_len = if args.mpileup_max_depth > 0 {
        eprintln!("[KIRA_SOLID] finite depth limit: keeping each contig in one window");
        u32::MAX
    } else {
        args.window_mb.saturating_mul(1_000_000).max(1_000_000)
    };
    let tmp_root = resolve_tmpdir(args.window_tmpdir.as_deref(), &args.output);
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
    let header = parse_header(&aligner.sam_header_bytes(&index).context("SAM header")?)?;
    let keep_mate_context = args.bam_markdup || args.mpileup_max_depth > 0;
    let measure_lengths = nm_weight_enabled(args);
    let mut lengths = ReadLengths::default();
    let mut spiller =
        WindowSpiller::with_mate_context(scratch.clone(), window_len, keep_mate_context);
    let mut batch_records: Vec<RecordBuf> = Vec::new();
    let mut total: u64 = 0;
    {
        let hdr = &header;
        let spiller_ref = &mut spiller;
        let batch_buf = &mut batch_records;
        let total_ref = &mut total;
        let lengths_ref = &mut lengths;
        aligner
            .align_streaming(index, reads, move |batch| {
                // Spilled as produced; only one batch is ever resident.
                batch_buf.clear();
                super::solid_records::append_batch_with_markdup(
                    batch,
                    MAX_ALIGNMENTS,
                    args.bam_markdup,
                    batch_buf,
                );
                if measure_lengths {
                    lengths_ref.observe(batch_buf);
                }
                for rec in batch_buf.iter() {
                    spiller_ref.push(hdr, rec)?;
                }
                *total_ref += batch_buf.len() as u64;
                Ok(())
            })
            .context("alignment")?;
    }
    let unplaced = spiller.unplaced_records();
    let mean_read_len = lengths.mean();
    let windows = spiller.finish_covered().context("finish window spill")?;
    eprintln!(
        "[KIRA_SOLID] aligned {total} records into {} window(s) ({unplaced} unplaced) in {:.1}s",
        windows.len(),
        t.elapsed().as_secs_f64()
    );

    // ── Phase 2: one window at a time ───────────────────────────────────────
    let ref_names: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|k| k.to_string())
        .collect();
    let mut out =
        BufWriter::with_capacity(1 << 20, File::create(&args.output).context("create VCF")?);
    let mut header_written = false;
    let t = std::time::Instant::now();
    let mut fasta = load_fasta(&args.aligner_ref)?;

    if windows.is_empty() {
        let bam = BamReader::from_parts(
            Vec::new(),
            header.clone(),
            vec![sample.to_string()],
            ref_names.clone(),
        );
        run_pileup(
            vec![bam],
            mp_args,
            call_cfg,
            &fasta,
            mean_read_len,
            &mut out,
        )?;
    }

    let mut previous_ref_id = None;
    for w in &windows {
        let ref_id = w.id.0;
        if previous_ref_id != Some(ref_id) {
            let name = ref_names
                .get(ref_id)
                .with_context(|| format!("unknown reference sequence ID {ref_id}"))?;
            fasta.evict_except(name);
            previous_ref_id = Some(ref_id);
        }
        let (_, records) = w.load().context("load window")?;
        let sorted = super::solid_sort::sort_and_markdup(records, args.bam_markdup)
            .context("sort/markdup")?;
        let live: Vec<LiveRead> = sorted
            .into_iter()
            .filter_map(|rb| build_live_from_cram(&rb, 0))
            .collect();
        let bam = BamReader::from_parts(
            live,
            header.clone(),
            vec![sample.to_string()],
            ref_names.clone(),
        );

        // Sites are called independently, so calling per window changes nothing.
        let mut vcf: Vec<u8> = Vec::new();
        run_pileup(
            vec![bam],
            mp_args,
            call_cfg,
            &fasta,
            mean_read_len,
            &mut vcf,
        )?;
        append_window_vcf(&mut out, &vcf, w, &header, &mut header_written)?;
        w.remove();
    }
    out.flush().context("flush VCF")?;
    eprintln!(
        "[KIRA_SOLID] called {} window(s) -> {} in {:.1}s",
        windows.len(),
        args.output.display(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Append one window's VCF to the output, writing the header once and keeping
/// only the calls that belong to this window.
///
/// A window's spill deliberately contains reads starting before it, so its pileup
/// also produces calls in the preceding window's territory. Those are dropped
/// here; the window that owns them emits them from its own complete pileup.
fn append_window_vcf<W: std::io::Write>(
    out: &mut W,
    vcf: &[u8],
    window: &super::solid_windows::SpilledWindow,
    header: &sam::Header,
    header_written: &mut bool,
) -> Result<()> {
    let (ref_id, widx) = window.id;
    let Some((name, seq)) = header.reference_sequences().get_index(ref_id) else {
        return Ok(());
    };
    let contig = String::from_utf8_lossy(name.as_ref()).into_owned();
    let len = usize::from(seq.length());
    let win_len = window.window_len();
    let lo = widx as usize * win_len + 1; // 1-based inclusive
    let hi = ((widx as usize + 1) * win_len).min(len); // 1-based inclusive

    for line in vcf.split(|&b| b == b'\n') {
        if line.is_empty() {
            continue;
        }
        if line[0] == b'#' {
            if !*header_written {
                out.write_all(line)?;
                out.write_all(b"\n")?;
            }
            continue;
        }
        let mut fields = line.splitn(3, |&b| b == b'\t');
        let (Some(chrom), Some(pos)) = (fields.next(), fields.next()) else {
            continue;
        };
        if chrom != contig.as_bytes() {
            continue;
        }
        let Ok(pos) = std::str::from_utf8(pos).unwrap_or("").parse::<usize>() else {
            continue;
        };
        if pos < lo || pos > hi {
            continue;
        }
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    *header_written = true;
    Ok(())
}
