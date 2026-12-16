use crate::annotate;
#[cfg(feature = "gpu")]
use crate::annotate::cpu_v2::{
    ColumnSpec, build_sample_map, extract_samples_from_headers, iter_ani_header_lines,
    merge_annotation_headers,
};
use crate::cli::args::{AnnotateArgs, AnnotateIndexArgs, AnnotateServeArgs, DbBuildArgs};
use anyhow::{Context, Result};
use sha2::{Digest, Sha256};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
#[cfg(feature = "gpu")]
use std::time::Instant;

#[path = "annotate_intervals.rs"]
mod intervals;

pub fn cmd_annotate(args: AnnotateArgs) -> Result<()> {
    let input_cache = resolve_cached_input(&args.input, args.cache_plain)?;
    let mut input_path = input_cache
        .as_ref()
        .map_or_else(|| args.input.clone(), |cache| cache.path.clone());
    let mut extra_header_lines = read_header_lines(args.header_lines.as_deref())?;
    for h in &args.header_line {
        let trimmed = h.trim();
        if trimmed.is_empty() {
            continue;
        }
        if !trimmed.starts_with("##") {
            anyhow::bail!("--header-line must start with ##: {}", trimmed);
        }
        extra_header_lines.push(trimmed.to_string());
    }

    let region_filter = build_region_filter(args.regions.as_deref(), args.regions_file.as_deref())?;
    if let Some(rf) = &region_filter {
        let filtered = pre_filter_regions(&input_path, rf).context("pre-filtering by --regions")?;
        input_path = filtered;
    }

    let mut postproc = build_postproc(&args, &extra_header_lines)?;

    let out = args.output.clone().unwrap_or_else(|| PathBuf::from("-"));
    let output_kind = match args.output_type.as_deref() {
        Some(s) => annotate::postproc::parse_output_type(s)?,
        None if args.bgzf_after => {
            annotate::postproc::OutputKind::VcfGz(args.bgzf_level.unwrap_or(1))
        }
        None => annotate::postproc::OutputKind::Vcf,
    };
    if args.write_index.is_some() && out == Path::new("-") {
        anyhow::bail!("--write-index requires an output file");
    }
    let file_columns = args
        .columns_file
        .as_deref()
        .map(annotate::postproc::read_columns_file)
        .transpose()?;
    if args.sorted_annotations
        || !args.merge_logic.is_empty()
        || file_columns
            .as_ref()
            .is_some_and(|(_, methods)| methods.iter().any(Option::is_some))
    {
        return intervals::annotate_intervals(
            &args,
            &input_path,
            &out,
            output_kind,
            postproc,
            file_columns,
        );
    }
    let needs_postproc = !postproc_is_noop(&postproc)
        || args.include.is_some()
        || args.exclude.is_some()
        || args.samples.is_some()
        || args.samples_file.is_some();

    // ---- B2 phase 2 auto-detect / auto-build of .ktile sidecar ----
    //
    // Default behaviour: look for `<input>.ktile` next to the input VCF.
    // If fresh → use it (mmap, no BGZF decode). If missing or stale →
    // smart auto-build with a size guard.
    //
    // **Size guard**: the ktile reader uses mmap, which only beats BGZF
    // decode when the decompressed file fits in the OS page cache. For
    // multi-sample 1000 G-style inputs (1.3 GB compressed → 62 GB ktile
    // on chr1) the sidecar exceeds RAM and degrades to page-cache
    // thrashing — the build is pure overhead. The auto-skip heuristic
    // turns off auto-build when the source is larger than the threshold
    // (compressed > 500 MB by default, override with
    // `KIRA_BT_KTILE_MAX_INPUT_MB`).
    //
    // Opt-outs / overrides:
    //   --no-ktile           — disable ktile entirely (always BGZF+parse)
    //   --no-build-ktile     — use sidecar if present, don't build
    //   --force-build-ktile  — override the size guard, always build
    let (input_path, tile) = resolve_ktile_or_fallback(
        &input_path,
        args.no_ktile,
        !args.no_build_ktile,
        args.force_build_ktile,
    );

    let resolved_ani = resolve_ani(
        args.annotations.as_deref(),
        args.ani.as_deref(),
        args.columns.as_deref(),
    )?;
    let ani_path = resolved_ani.path;
    eprintln!("[annotate] Input = {:?}", input_path);
    eprintln!("[annotate] Output = {:?}", out);

    let mut columns: Vec<String> = if let Some(cols_str) = &args.columns {
        cols_str.split(',').map(|s| s.to_string()).collect()
    } else {
        Vec::new()
    };
    if let Some((file_cols, _)) = file_columns {
        columns.extend(file_cols);
    }
    postproc.match_tags = columns
        .iter()
        .filter_map(|c| {
            let s = c.trim().trim_start_matches(['+', '-', '=']);
            let key = s.strip_prefix("INFO/").unwrap_or(s);
            if key.is_empty()
                || key == "CHROM"
                || key == "POS"
                || key == "ID"
                || key == "REF"
                || key == "ALT"
                || key == "QUAL"
                || key == "FILTER"
                || key == "~ID"
            {
                None
            } else {
                Some(key.to_string())
            }
        })
        .collect();
    let bgzf_level = None;
    let mmap_output = args.mmap_output;
    let mmap_no_flush = args.mmap_no_flush;
    let ram_output = args.ram_output;
    let ram_max_mb = args.ram_max_mb;

    if !args.gpu && !mmap_output && !ram_output {
        let index_format = args.write_index.clone();
        let destination = out.clone();
        let writer = Box::new(
            move |rx: crossbeam_channel::Receiver<annotate::cpu_v2::AnnotatedBatch>,
                  headers: Vec<String>|
                  -> Result<()> {
                let headers = if needs_postproc {
                    prepare_postproc_headers(headers, &args, &mut postproc)?
                } else {
                    headers
                };
                let mut sink =
                    crate::vcf::VcfSink::open(Some(&destination), output_kind, &headers)?;
                sink.write_header(&headers)?;
                let mut canon = crate::vcf::RecordCanon::from_headers(&headers);
                while let Ok(batch) = rx.recv() {
                    for i in 0..batch.input.len() {
                        let line = batch.output[i]
                            .as_deref()
                            .unwrap_or_else(|| batch.input.line(i));
                        if needs_postproc {
                            write_processed_line(&mut sink, line, &postproc, &mut canon)?;
                        } else {
                            sink.write_line(line)?;
                        }
                    }
                }
                sink.finish()
            },
        );
        annotate::cpu_v2::annotate_vcf_ani_v2_output(
            &ani_path,
            &input_path,
            Path::new("-"),
            &columns,
            None,
            false,
            false,
            false,
            0,
            &extra_header_lines,
            Some(writer),
            tile,
        )?;
        if let Some(format) = index_format {
            crate::vcf::sink::write_output_index(Some(&out), &format)?;
        }
        return Ok(());
    }

    let scratch = tempfile::tempdir().context("create annotation scratch")?;
    let out_for_annotate = scratch.path().join("annotated.vcf");
    let annotate_cpu = |tile| {
        annotate::cpu_v2::annotate_vcf_ani_v2_output(
            &ani_path,
            &input_path,
            &out_for_annotate,
            &columns,
            bgzf_level,
            mmap_output,
            mmap_no_flush,
            ram_output,
            ram_max_mb,
            &extra_header_lines,
            None,
            tile,
        )
    };
    if cfg!(feature = "gpu") && args.gpu && extra_header_lines.is_empty() {
        #[cfg(feature = "gpu")]
        {
            eprintln!("[annotate] Using CUDA GPU backend...");
            let ani = annotate::AniIndex::open(&ani_path)?;
            annotate::cuda::annotate_vcf_ani_gpu_with_ktile(
                &ani,
                &input_path,
                &out_for_annotate,
                &columns,
                bgzf_level,
                mmap_output,
                mmap_no_flush,
                ram_output,
                ram_max_mb,
                tile,
            )?;
        }
    } else {
        annotate_cpu(tile)?;
    }

    if ram_output {
        return Ok(());
    }
    if needs_postproc {
        apply_postproc_stream_with_args(&out_for_annotate, &out, &args, postproc)?;
    } else {
        let mut reader = BufReader::new(File::open(&out_for_annotate)?);
        let mut sink = crate::vcf::sink::StreamingVcfSink::new(Some(&out), output_kind);
        std::io::copy(&mut reader, &mut sink)?;
        sink.finish()?;
    }
    if let Some(format) = &args.write_index {
        crate::vcf::sink::write_output_index(Some(&out), format)?;
    }
    Ok(())
}

fn postproc_is_noop(pp: &annotate::postproc::PostProcessor) -> bool {
    pp.remove.is_none()
        && pp.set_id.is_none()
        && pp.mark_sites.is_none()
        && pp.include.is_none()
        && pp.exclude.is_none()
        && !pp.keep_sites
        && pp.rename_chrs.is_none()
        && pp.rename_annots.is_none()
        && pp.samples_keep.is_none()
        && pp.extra_header_lines.is_empty()
        && !pp.no_version
}

fn build_postproc(
    args: &AnnotateArgs,
    extra_header_lines: &[String],
) -> Result<annotate::postproc::PostProcessor> {
    use annotate::postproc::PostProcessor;
    let mut pp = PostProcessor::default();
    pp.no_version = args.no_version;
    pp.extra_header_lines = extra_header_lines.to_vec();
    pp.keep_sites = args.keep_sites;

    if let Some(spec) = &args.remove {
        pp.remove = Some(PostProcessor::parse_remove(spec)?);
    }
    if let Some(spec) = &args.set_id {
        pp.set_id = Some(PostProcessor::parse_set_id(spec)?);
    }
    if let Some(spec) = &args.mark_sites {
        pp.mark_sites = Some(PostProcessor::parse_mark_sites(spec)?);
    }
    if let Some(p) = &args.rename_chrs {
        pp.rename_chrs = Some(PostProcessor::read_rename_chrs(p)?);
    }
    if let Some(p) = &args.rename_annots {
        pp.rename_annots = Some(PostProcessor::read_rename_annots(p)?);
    }
    if args.include.is_some() && args.exclude.is_some() {
        anyhow::bail!("-i/--include and -e/--exclude are mutually exclusive");
    }
    Ok(pp)
}

fn build_predicates_from_headers(
    args: &AnnotateArgs,
    headers: &[String],
    pp: &mut annotate::postproc::PostProcessor,
) -> Result<()> {
    use crate::filter::FilterEngine;
    if let Some(expr) = &args.include {
        let engine = FilterEngine::new(headers, Some(expr.as_str()), false)
            .context("-i/--include expression")?;
        pp.include = Some(annotate::postproc::Predicate { engine });
    }
    if let Some(expr) = &args.exclude {
        let engine = FilterEngine::new(headers, Some(expr.as_str()), false)
            .context("-e/--exclude expression")?;
        pp.exclude = Some(annotate::postproc::Predicate { engine });
    }
    Ok(())
}

fn build_region_filter(
    regions: Option<&str>,
    regions_file: Option<&Path>,
) -> Result<Option<annotate::postproc::RegionFilter>> {
    use annotate::postproc::RegionFilter;
    if let Some(s) = regions {
        return Ok(Some(RegionFilter::from_cli(s)?));
    }
    if let Some(p) = regions_file {
        return Ok(Some(RegionFilter::from_file(p)?));
    }
    Ok(None)
}

fn pre_filter_regions(input: &Path, rf: &annotate::postproc::RegionFilter) -> Result<PathBuf> {
    use crate::vcf::UnifiedVcfReader;
    let mut tmp = std::env::temp_dir();
    tmp.push(format!(
        "kira-bt-regions-{}-{}.vcf",
        std::process::id(),
        input
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("input")
    ));
    let mut reader = UnifiedVcfReader::open(input).context("open input for region pre-filter")?;
    let headers = reader.header()?;
    let mut out = std::io::BufWriter::with_capacity(8 * 1024 * 1024, File::create(&tmp)?);
    for h in &headers {
        out.write_all(h.as_bytes())?;
        out.write_all(b"\n")?;
    }
    while let Some(line) = reader.read_line()? {
        if rf.line_passes(&line) {
            out.write_all(line.as_bytes())?;
            out.write_all(b"\n")?;
        }
    }
    out.flush()?;
    Ok(tmp)
}

fn apply_postproc_stream_with_args(
    input: &Path,
    output: &Path,
    args: &AnnotateArgs,
    mut pp: annotate::postproc::PostProcessor,
) -> Result<()> {
    let reader = BufReader::with_capacity(8 * 1024 * 1024, File::open(input)?);
    let kind = match args.output_type.as_deref() {
        Some(s) => annotate::postproc::parse_output_type(s)?,
        None if args.bgzf_after => {
            annotate::postproc::OutputKind::VcfGz(args.bgzf_level.unwrap_or(1))
        }
        None => annotate::postproc::OutputKind::Vcf,
    };
    let mut writer = crate::vcf::sink::StreamingVcfSink::new(Some(output), kind);

    let mut headers: Vec<String> = Vec::new();
    let mut iter = reader.lines();
    let mut first_record: Option<String> = None;
    for line in iter.by_ref() {
        let line = line?;
        if line.starts_with('#') {
            headers.push(line);
        } else {
            first_record = Some(line);
            break;
        }
    }

    let out_headers = prepare_postproc_headers(headers, args, &mut pp)?;
    for h in &out_headers {
        writer.write_all(h.as_bytes())?;
        writer.write_all(b"\n")?;
    }
    let mut canon = crate::vcf::RecordCanon::from_headers(&out_headers);

    if let Some(line) = first_record {
        write_processed_line(&mut writer, &line, &pp, &mut canon)?;
    }
    for line in iter {
        let line = line?;
        write_processed_line(&mut writer, &line, &pp, &mut canon)?;
    }
    writer.finish()?;
    Ok(())
}

fn prepare_postproc_headers(
    headers: Vec<String>,
    args: &AnnotateArgs,
    pp: &mut annotate::postproc::PostProcessor,
) -> Result<Vec<String>> {
    use annotate::postproc::{HeaderOptions, apply_to_header, version_header_line};
    build_predicates_from_headers(args, &headers, pp)?;
    let input_samples = extract_samples_from_chrom_line(&headers);
    if !input_samples.is_empty() {
        if let Some(spec) = &args.samples {
            let (names, inverse) = annotate::postproc::parse_samples_cli(spec);
            pp.samples_keep = Some(annotate::postproc::resolve_samples_keep(
                &input_samples,
                &names,
                inverse,
            ));
        } else if let Some(path) = &args.samples_file {
            let (names, inverse) = annotate::postproc::read_samples_file(path)?;
            pp.samples_keep = Some(annotate::postproc::resolve_samples_keep(
                &input_samples,
                &names,
                inverse,
            ));
        }
    }

    let version = version_header_line();
    let opts = HeaderOptions {
        no_version: pp.no_version,
        extra_header_lines: &pp.extra_header_lines,
        remove: pp.remove.as_ref(),
        rename_chrs: pp.rename_chrs.as_ref(),
        rename_annots: pp.rename_annots.as_ref(),
        mark_sites: pp.mark_sites.as_ref(),
        set_id: pp.set_id.is_some(),
        samples_keep: pp.samples_keep.as_deref(),
        version_line: Some(&version),
    };
    Ok(apply_to_header(headers, &opts))
}

fn write_processed_line<W: Write>(
    writer: &mut W,
    line: &str,
    pp: &annotate::postproc::PostProcessor,
    canon: &mut crate::vcf::RecordCanon,
) -> Result<()> {
    use annotate::postproc::{LineAction, process_record_line};
    let out = match process_record_line(line, pp, false) {
        LineAction::Keep => canon
            .canon_line(line)
            .map_or(std::borrow::Cow::Borrowed(line), std::borrow::Cow::Owned),
        LineAction::Replace(s) => std::borrow::Cow::Owned(canon.canon_line(&s).unwrap_or(s)),
        LineAction::Drop => return Ok(()),
    };
    writer.write_all(out.as_bytes())?;
    writer.write_all(b"\n")?;
    Ok(())
}

fn extract_samples_from_chrom_line(headers: &[String]) -> Vec<String> {
    crate::vcf::header::extract_samples(headers)
}

const KTILE_AUTOBUILD_MAX_INPUT_MB_DEFAULT: u64 = 2 * 1024;

/// Returns the auto-build size threshold in bytes. Reads
/// `KIRA_BT_KTILE_MAX_INPUT_MB` env var (parsed as MB) or falls back to
/// the default 500 MB. Used by [`resolve_ktile_or_fallback`] to decide
/// whether a compressed input is small enough that an auto-built
/// `.ktile` sidecar would actually fit in OS page cache.
fn ktile_autobuild_threshold_bytes() -> u64 {
    let mb = std::env::var("KIRA_BT_KTILE_MAX_INPUT_MB")
        .ok()
        .and_then(|s| s.parse::<u64>().ok())
        .unwrap_or(KTILE_AUTOBUILD_MAX_INPUT_MB_DEFAULT);
    mb.saturating_mul(1024 * 1024)
}

/// B2 phase 2 helper: decide whether to feed the annotate pipeline from
/// the original VCF or from a `<input>.ktile` sidecar.
///
/// Returns the path that `UnifiedVcfReader::open` should be called with
/// (which dispatches on the `.ktile` extension internally). Behaviour:
///   - `no_ktile = true`: always returns original `input_path`.
///   - sidecar absent + `build_if_missing` + small input: builds + uses it.
///   - sidecar absent + `build_if_missing` + huge input (above size
///     guard) + !force_build: skip auto-build with informative message.
///   - sidecar absent + `force_build`: always build regardless of size.
///   - sidecar absent + `!build_if_missing`: original `input_path`.
///   - sidecar present + fresh: ktile path.
///   - sidecar present + stale + `build_if_missing` + small: rebuild.
///   - sidecar present + stale + `build_if_missing` + huge + !force: VCF.
///   - sidecar present + stale + `!build_if_missing`: original `input_path`.
///   - sidecar present + freshness-check Err: original `input_path`.
fn resolve_ktile_or_fallback(
    input_path: &std::path::Path,
    no_ktile: bool,
    build_if_missing: bool,
    force_build: bool,
) -> (PathBuf, Option<annotate::ktile::KtileReader>) {
    use crate::annotate::ktile::freshness::freshness_for_reader;
    use crate::annotate::ktile::{
        KtileFreshness, KtileReader, ktile_path_for, write_ktile_from_vcf,
    };

    let vcf = || (input_path.to_path_buf(), None);
    if no_ktile || input_path == Path::new("-") {
        return vcf();
    }

    let ktile_path = ktile_path_for(input_path);

    // Pre-build size guard (relaxed). The ktile reader now adapts —
    // small ktiles get whole-file mmap (fastest), big ktiles use a
    // sliding-window pool reader that bounds RAM at the chunk size
    // (default 2 GB). So even multi-GB ktiles process cleanly without
    // page-cache thrashing.
    //
    // The size guard remains as a *disk-space* guard: if the user's
    // input is, say, 1.3 GB compressed → 60 GB ktile, building it
    // eats 60 GB of disk for a sidecar that may save 30 % per run.
    // Default ceiling 2 GB compressed (≈ 80 GB decompressed); above
    // this the auto-build is skipped to protect disk space. Force
    // with `--force-build-ktile` or raise `KIRA_BT_KTILE_MAX_INPUT_MB`.
    let should_autobuild = |reason: &str| -> bool {
        if force_build {
            eprintln!(
                "[annotate] --force-build-ktile: building .ktile despite size guard ({reason})"
            );
            return true;
        }
        let threshold = ktile_autobuild_threshold_bytes();
        let input_size = std::fs::metadata(input_path).map(|m| m.len()).unwrap_or(0);
        if input_size > threshold {
            let mb = input_size / (1024 * 1024);
            let limit_mb = threshold / (1024 * 1024);
            eprintln!(
                "[annotate] Skipping .ktile auto-build: input is {} MB compressed (> {} MB guard); \
                 sidecar would consume substantial disk space (~30-50× compressed size). \
                 Reader-side memory is fine — the sliding-window pool keeps RAM bounded. \
                 To build anyway: --force-build-ktile, or raise KIRA_BT_KTILE_MAX_INPUT_MB to {}. \
                 Using VCF path for this run.",
                mb,
                limit_mb,
                mb + 1
            );
            return false;
        }
        true
    };

    // Helper: actually build the sidecar, log progress + outcome, and
    // return the ktile_path on success or the VCF path on failure.
    let do_build = |reason: &str| {
        eprintln!(
            "[annotate] Building .ktile sidecar at {:?} ({}) ...",
            ktile_path, reason
        );
        match write_ktile_from_vcf(input_path, &ktile_path) {
            Ok(stats) => {
                let mb = stats.bytes_written as f64 / (1024.0 * 1024.0);
                eprintln!(
                    "[annotate] Built .ktile with {} records ({:.1} MB) — \
                     subsequent annotate runs against this input will skip BGZF decode.",
                    stats.n_records, mb
                );
                (ktile_path.clone(), None)
            }
            Err(e) => {
                eprintln!(
                    "[annotate] Warning: .ktile build failed ({}), falling back to VCF",
                    e
                );
                vcf()
            }
        }
    };

    if !ktile_path.exists() {
        if build_if_missing && should_autobuild("missing") {
            return do_build("missing, auto-building");
        }
        if !build_if_missing {
            eprintln!("[annotate] No .ktile sidecar (auto-build disabled); using VCF.");
        }
        return vcf();
    }

    let checked_tile = KtileReader::open(&ktile_path).and_then(|tile| {
        let freshness = freshness_for_reader(&tile, input_path)?;
        Ok((freshness, tile))
    });
    match checked_tile {
        Ok((KtileFreshness::Fresh, tile)) => {
            eprintln!("[annotate] Using .ktile sidecar (fresh): {:?}", ktile_path);
            (ktile_path, Some(tile))
        }
        Ok((KtileFreshness::StaleSize { ktile, source }, old)) => {
            drop(old);
            if build_if_missing && should_autobuild("stale: size mismatch") {
                do_build(&format!(
                    "stale: size changed {} → {}, auto-rebuilding",
                    ktile, source
                ))
            } else {
                eprintln!(
                    "[annotate] .ktile is stale (size {} → {}); using VCF. \
                     Drop --no-build-ktile to auto-rebuild.",
                    ktile, source
                );
                vcf()
            }
        }
        Ok((KtileFreshness::StaleMtime { ktile, source }, old)) => {
            drop(old);
            if build_if_missing && should_autobuild("stale: mtime mismatch") {
                do_build(&format!(
                    "stale: mtime changed {} → {}, auto-rebuilding",
                    ktile, source
                ))
            } else {
                eprintln!(
                    "[annotate] .ktile is stale (mtime {} → {}); using VCF. \
                     Drop --no-build-ktile to auto-rebuild.",
                    ktile, source
                );
                vcf()
            }
        }
        Ok((KtileFreshness::Unknown, old)) => {
            drop(old);
            if build_if_missing && should_autobuild("source metadata missing") {
                do_build("source metadata missing, auto-rebuilding")
            } else {
                eprintln!(
                    "[annotate] .ktile lacks source metadata; using VCF (drop --no-build-ktile to rebuild)."
                );
                vcf()
            }
        }
        Err(e) => {
            eprintln!(
                "[annotate] .ktile freshness check failed ({}); using VCF.",
                e
            );
            vcf()
        }
    }
}

pub fn cmd_annotate_serve(args: AnnotateServeArgs) -> Result<()> {
    let use_gpu = args.gpu;
    let use_cpu = !use_gpu;

    #[cfg(not(feature = "gpu"))]
    if use_gpu {
        anyhow::bail!("GPU feature not enabled");
    }

    let resolved_ani = resolve_ani(
        args.annotations.as_deref(),
        args.ani.as_deref(),
        args.columns.as_deref(),
    )?;
    let ani_path = resolved_ani.path;

    #[cfg(feature = "gpu")]
    let ani = annotate::AniIndex::open(&ani_path)?;

    #[cfg(feature = "gpu")]
    let mut cuda_state: Option<annotate::cuda::GpuAnnotator> = if use_gpu {
        let start = Instant::now();
        let state = annotate::cuda::GpuAnnotator::new(&ani)?;
        eprintln!("[gpu] warmup: {:.3}s", start.elapsed().as_secs_f64());
        Some(state)
    } else {
        None
    };

    let default_columns = parse_columns(args.columns.as_deref());
    let mut stdout = std::io::stdout();
    let stdin = std::io::stdin();

    for line in stdin.lock().lines() {
        let line = line?;
        let line = line.trim_end();
        if line.is_empty() {
            continue;
        }
        let cmd = line.trim();
        if cmd.eq_ignore_ascii_case("quit") || cmd.eq_ignore_ascii_case("exit") {
            break;
        }

        let tokens = if line.contains('\t') {
            line.split('\t').collect::<Vec<_>>()
        } else {
            line.split_whitespace().collect::<Vec<_>>()
        };
        if tokens.len() < 2 {
            writeln!(stdout, "ERR\tmissing input/output")?;
            stdout.flush()?;
            continue;
        }

        let mut kv_start = tokens.len();
        for (i, t) in tokens.iter().enumerate() {
            if t.contains('=') {
                kv_start = i;
                break;
            }
        }
        let (path_tokens, kv_tokens) = tokens.split_at(kv_start);
        if path_tokens.len() < 2 || path_tokens.len() % 2 != 0 {
            writeln!(stdout, "ERR\tneed input/output pairs")?;
            stdout.flush()?;
            continue;
        }

        let mut columns = default_columns.clone();
        let mut bgzf_level = args.bgzf_level;
        let mut cache_plain = args.cache_plain;
        let mut bgzf_after = args.bgzf_after;
        let mut mmap_output = args.mmap_output;
        let mut mmap_no_flush = args.mmap_no_flush;
        let mut ram_output = args.ram_output;
        let mut ram_max_mb = args.ram_max_mb;

        for kv in kv_tokens {
            if let Some((k, v)) = kv.split_once('=') {
                let key = k.trim();
                let val = v.trim();
                match key {
                    "c" => {
                        columns = parse_columns(Some(val));
                    }
                    "columns" => {
                        columns = parse_columns(Some(val));
                    }
                    "bgzf_level" => {
                        if let Ok(n) = val.parse::<u32>() {
                            bgzf_level = Some(n);
                        }
                    }
                    "cache_plain" => {
                        if let Some(b) = parse_bool(val) {
                            cache_plain = b;
                        }
                    }
                    "bgzf_after" => {
                        if let Some(b) = parse_bool(val) {
                            bgzf_after = b;
                        }
                    }
                    "mmap_output" => {
                        if let Some(b) = parse_bool(val) {
                            mmap_output = b;
                        }
                    }
                    "mmap_no_flush" => {
                        if let Some(b) = parse_bool(val) {
                            mmap_no_flush = b;
                        }
                    }
                    "ram_output" => {
                        if let Some(b) = parse_bool(val) {
                            ram_output = b;
                        }
                    }
                    "ram_max_mb" => {
                        if let Ok(n) = val.parse::<u32>() {
                            ram_max_mb = n;
                        }
                    }
                    _ => {}
                }
            }
        }

        let mut input_outputs = Vec::with_capacity(path_tokens.len() / 2);
        let mut it = path_tokens.iter();
        while let (Some(input), Some(output)) = (it.next(), it.next()) {
            input_outputs.push((PathBuf::from(*input), PathBuf::from(*output)));
        }

        if use_gpu && input_outputs.len() > 1 {
            #[cfg(feature = "gpu")]
            {
                let mut snapshots = Vec::with_capacity(input_outputs.len());
                let mut jobs = Vec::with_capacity(input_outputs.len());
                let mut bgzf_after_jobs = Vec::with_capacity(input_outputs.len());

                for (input, output) in &input_outputs {
                    let (input_path, _snapshot) = match resolve_input_path(input, cache_plain) {
                        Ok(v) => v,
                        Err(e) => {
                            writeln!(stdout, "ERR\t{}", e)?;
                            stdout.flush()?;
                            jobs.clear();
                            break;
                        }
                    };
                    let (out_for_annotate, bgzf_after_tmp) = match resolve_output_path(output, true)
                    {
                        Ok(v) => v,
                        Err(e) => {
                            writeln!(stdout, "ERR\t{}", e)?;
                            stdout.flush()?;
                            jobs.clear();
                            break;
                        }
                    };

                    let use_bgzf = false;

                    let input_reader = annotate::VcfAnnotationReader::open(&input_path)?;
                    let streaming_reader = annotate::StreamingVcfReader::new(input_reader);
                    let (headers, _reader) = streaming_reader.into_headers_and_self()?;
                    let ani_headers = iter_ani_header_lines(&ani);
                    let merged_headers = merge_annotation_headers(
                        &headers,
                        &ani_headers,
                        &ColumnSpec::parse_all(&columns),
                    )?;
                    let input_samples = extract_samples_from_headers(&headers);
                    let db_samples = extract_samples_from_headers(&ani_headers);
                    let sample_map = build_sample_map(&input_samples, &db_samples);

                    snapshots.push(_snapshot);
                    jobs.push(annotate::cuda::GpuJob {
                        input: input_path,
                        output: out_for_annotate,
                        use_bgzf,
                        headers: merged_headers,
                        sample_map: std::sync::Arc::new(sample_map),
                    });
                    bgzf_after_jobs.push((bgzf_after_tmp, output.clone()));
                }

                if !jobs.is_empty() {
                    let result = annotate::cuda::annotate_vcf_ani_gpu_multi_with_state(
                        cuda_state.as_mut().unwrap(),
                        &ani,
                        jobs,
                        &columns,
                        bgzf_level,
                        mmap_output,
                        mmap_no_flush,
                        ram_output,
                        ram_max_mb,
                        2,
                    );

                    let result = match result {
                        Ok(()) => {
                            for (tmp, output) in bgzf_after_jobs {
                                if let Some(tmp) = tmp {
                                    compress_plain_to_bgzf(&tmp, &output, bgzf_level)?;
                                    let _ = std::fs::remove_file(tmp);
                                }
                            }
                            Ok(())
                        }
                        Err(e) => Err(e),
                    };

                    match result {
                        Ok(()) => {
                            writeln!(stdout, "OK\tmulti")?;
                        }
                        Err(e) => {
                            writeln!(stdout, "ERR\t{}", e)?;
                        }
                    }
                    stdout.flush()?;
                }
            }
            #[cfg(not(feature = "gpu"))]
            {
                writeln!(stdout, "ERR\tGPU feature not enabled")?;
                stdout.flush()?;
            }
            continue;
        }

        let (input, output) = (&input_outputs[0].0, &input_outputs[0].1);
        let (input_path, _snapshot) = match resolve_input_path(input, cache_plain) {
            Ok(v) => v,
            Err(e) => {
                writeln!(stdout, "ERR\t{}", e)?;
                stdout.flush()?;
                continue;
            }
        };
        let (out_for_annotate, bgzf_after_tmp) = match resolve_output_path(output, bgzf_after) {
            Ok(v) => v,
            Err(e) => {
                writeln!(stdout, "ERR\t{}", e)?;
                stdout.flush()?;
                continue;
            }
        };

        let result = if use_gpu {
            #[cfg(feature = "gpu")]
            {
                annotate::cuda::annotate_vcf_ani_gpu_with_state(
                    cuda_state.as_mut().unwrap(),
                    &ani,
                    &input_path,
                    &out_for_annotate,
                    &columns,
                    bgzf_level,
                    mmap_output,
                    mmap_no_flush,
                    ram_output,
                    ram_max_mb,
                )
            }
            #[cfg(not(feature = "gpu"))]
            {
                anyhow::bail!("GPU feature not enabled")
            }
        } else if use_cpu {
            annotate::cpu_v2::annotate_vcf_ani_v2(
                &ani_path,
                &input_path,
                &out_for_annotate,
                &columns,
                bgzf_level,
                mmap_output,
                mmap_no_flush,
                ram_output,
                ram_max_mb,
            )
        } else {
            anyhow::bail!("No backend selected")
        };

        let result = match result {
            Ok(()) => {
                if let Some(tmp) = bgzf_after_tmp {
                    if let Err(e) = compress_plain_to_bgzf(&tmp, output, bgzf_level) {
                        Err(e)
                    } else {
                        let _ = std::fs::remove_file(tmp);
                        Ok(())
                    }
                } else {
                    Ok(())
                }
            }
            Err(e) => Err(e),
        };

        match result {
            Ok(()) => {
                writeln!(stdout, "OK\t{}", output.display())?;
            }
            Err(e) => {
                writeln!(stdout, "ERR\t{}", e)?;
            }
        }
        stdout.flush()?;
    }
    Ok(())
}

fn resolve_input_path(
    input: &Path,
    cache_plain: bool,
) -> Result<(PathBuf, Option<tempfile::TempDir>)> {
    if let Some(cache) = resolve_cached_input(input, cache_plain)? {
        let (path, snapshot) = cache.snapshot("input.vcf")?;
        Ok((path, Some(snapshot)))
    } else {
        Ok((input.to_owned(), None))
    }
}

fn resolve_cached_input(input: &Path, cache_plain: bool) -> Result<Option<SourceCache>> {
    let extension = input
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or("");
    if !cache_plain || !matches!(extension, "gz" | "bgz" | "bgzf") {
        return Ok(None);
    }

    let identity = input
        .canonicalize()
        .with_context(|| format!("Identify {}", input.display()))?;
    let key = hex_digest(&Sha256::digest(identity.as_os_str().as_encoded_bytes()));
    let cached = std::env::current_dir()?.join(format!(".kira-bt-plain-{key}.vcf"));
    let cache = SourceCache::lock(cached)?;
    let digest = file_digest(input)?;
    let fingerprint = format!("plain-v1 {digest}");
    if !cache.matches(&fingerprint)? {
        let mut temporary = cache.temporary()?;
        let mut decoder = flate2::read::MultiGzDecoder::new(BufReader::new(File::open(input)?));
        io::copy(&mut decoder, &mut temporary)
            .with_context(|| format!("Decompress {}", input.display()))?;
        anyhow::ensure!(
            file_digest(input)? == digest,
            "Input changed while building its cache: {}",
            input.display()
        );
        invalidate_cache_file(&annotate::ktile::ktile_path_for(&cache.path))?;
        cache.publish(temporary, &fingerprint)?;
    }
    Ok(Some(cache))
}

fn parse_columns(s: Option<&str>) -> Vec<String> {
    if let Some(cols_str) = s {
        if cols_str.trim().is_empty() {
            Vec::new()
        } else {
            cols_str.split(',').map(|v| v.to_string()).collect()
        }
    } else {
        Vec::new()
    }
}

fn read_header_lines(path: Option<&Path>) -> Result<Vec<String>> {
    let Some(path) = path else {
        return Ok(Vec::new());
    };
    let file = File::open(path).with_context(|| format!("Failed to open {:?}", path))?;
    let reader = BufReader::new(file);
    let mut lines = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if !trimmed.starts_with("##") {
            anyhow::bail!("Header line must start with ##: {}", trimmed);
        }
        lines.push(trimmed.to_string());
    }
    Ok(lines)
}

struct SourceCache {
    path: PathBuf,
    metadata: PathBuf,
    _lock: File,
}

impl SourceCache {
    fn lock(path: PathBuf) -> Result<Self> {
        let metadata = cache_sidecar(&path, ".meta");
        let lock_path = cache_sidecar(&path, ".lock");
        let lock = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(&lock_path)
            .with_context(|| format!("Open cache lock {}", lock_path.display()))?;
        lock.lock()
            .with_context(|| format!("Lock {}", lock_path.display()))?;
        Ok(Self {
            path,
            metadata,
            _lock: lock,
        })
    }

    fn matches(&self, fingerprint: &str) -> Result<bool> {
        let contents = match fs::read_to_string(&self.metadata) {
            Ok(contents) => contents,
            Err(error)
                if matches!(
                    error.kind(),
                    io::ErrorKind::NotFound | io::ErrorKind::InvalidData
                ) =>
            {
                return Ok(false);
            }
            Err(error) => {
                return Err(error).with_context(|| format!("Read {}", self.metadata.display()));
            }
        };
        let metadata = match fs::metadata(&self.path) {
            Ok(metadata) if metadata.is_file() => metadata,
            Ok(_) => return Ok(false),
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(false),
            Err(error) => {
                return Err(error).with_context(|| format!("Stat {}", self.path.display()));
            }
        };
        Ok(contents == format!("{fingerprint}\n{}\n", metadata.len()))
    }

    fn directory(&self) -> &Path {
        self.path
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."))
    }

    fn snapshot(&self, name: &str) -> Result<(PathBuf, tempfile::TempDir)> {
        let snapshot = tempfile::tempdir_in(self.directory())?;
        let path = snapshot.path().join(name);
        if fs::hard_link(&self.path, &path).is_err() {
            fs::copy(&self.path, &path)
                .with_context(|| format!("Snapshot cache {}", self.path.display()))?;
        }
        Ok((path, snapshot))
    }

    fn temporary(&self) -> Result<tempfile::NamedTempFile> {
        tempfile::NamedTempFile::new_in(self.directory())
            .with_context(|| format!("Create temporary cache near {}", self.path.display()))
    }

    fn publish(&self, mut temporary: tempfile::NamedTempFile, fingerprint: &str) -> Result<()> {
        temporary.flush()?;
        temporary.as_file().sync_all()?;
        let mut metadata = self.temporary()?;
        writeln!(
            metadata,
            "{fingerprint}\n{}",
            temporary.as_file().metadata()?.len()
        )?;
        metadata.flush()?;
        metadata.as_file().sync_all()?;
        invalidate_cache_file(&self.metadata)?;
        temporary
            .persist(&self.path)
            .with_context(|| format!("Publish {}", self.path.display()))?;
        metadata
            .persist(&self.metadata)
            .with_context(|| format!("Publish {}", self.metadata.display()))?;
        Ok(())
    }
}

fn invalidate_cache_file(path: &Path) -> Result<()> {
    match fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error).with_context(|| format!("Invalidate {}", path.display())),
    }
}

fn cache_sidecar(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(suffix);
    name.into()
}

fn hex_digest(bytes: &[u8]) -> String {
    let mut output = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        use std::fmt::Write as _;
        write!(output, "{byte:02x}").expect("write to String");
    }
    output
}

fn file_digest(path: &Path) -> Result<String> {
    let mut file = File::open(path).with_context(|| format!("Open {}", path.display()))?;
    let mut buffer = [0; 64 * 1024];
    let mut hash = Sha256::new();
    loop {
        let size = file
            .read(&mut buffer)
            .with_context(|| format!("Read {}", path.display()))?;
        if size == 0 {
            return Ok(hex_digest(&hash.finalize()));
        }
        hash.update(&buffer[..size]);
    }
}

struct ResolvedAni {
    path: PathBuf,
    _snapshot: Option<tempfile::TempDir>,
}

fn resolve_ani(
    annotations: Option<&Path>,
    explicit: Option<&Path>,
    columns: Option<&str>,
) -> Result<ResolvedAni> {
    let source = explicit
        .or(annotations)
        .context("Either --annotations or --ani must be provided")?;
    if explicit.is_some() || source.extension().is_some_and(|ext| ext == "ani") {
        anyhow::ensure!(source.is_file(), "ANI file not found: {:?}", source);
        return Ok(ResolvedAni {
            path: source.to_path_buf(),
            _snapshot: None,
        });
    }

    let cache = SourceCache::lock(source.with_extension("ani"))?;
    let fingerprint = ani_fingerprint(source, columns)?;
    if cache.matches(&fingerprint)? && current_ani_header(&cache.path)? {
        eprintln!("[annotate] Using existing ANI index.");
    } else {
        eprintln!("[annotate] Building ANI index from source...");
        rebuild_ani(source, &cache, columns, &fingerprint)?;
    }

    let (path, snapshot) = cache.snapshot("annotations.ani")?;
    eprintln!("[annotate] ANI = {:?}", cache.path);
    Ok(ResolvedAni {
        path,
        _snapshot: Some(snapshot),
    })
}

fn current_ani_header(path: &Path) -> Result<bool> {
    use crate::annotate::structs::ani::{ANI_MAGIC, ANI_VERSION};
    let mut header = [0; 16];
    match File::open(path)?.read_exact(&mut header) {
        Ok(()) => {
            Ok(header[..8] == ANI_MAGIC.to_le_bytes() && header[8..] == ANI_VERSION.to_le_bytes())
        }
        Err(error) if error.kind() == io::ErrorKind::UnexpectedEof => Ok(false),
        Err(error) => Err(error.into()),
    }
}

fn ani_fingerprint(source: &Path, columns: Option<&str>) -> Result<String> {
    use crate::annotate::structs::ani::ANI_VERSION;
    let identity = source
        .canonicalize()
        .with_context(|| format!("Identify {}", source.display()))?;
    let identity_digest = hex_digest(&Sha256::digest(identity.as_os_str().as_encoded_bytes()));
    let source_digest = file_digest(source)?;
    let is_tab = source.extension().is_some_and(|ext| ext == "tab");
    let columns = if is_tab { columns } else { None };
    let columns_digest = columns
        .map(|value| hex_digest(&Sha256::digest(value.as_bytes())))
        .unwrap_or_default();
    let header_digest = if is_tab {
        let header = source.with_extension("hdr");
        if header.try_exists()? {
            file_digest(&header)?
        } else {
            String::new()
        }
    } else {
        String::new()
    };
    Ok(format!(
        "ani-v1 {ANI_VERSION} {identity_digest} {source_digest} {is_tab} {columns_digest} {header_digest}"
    ))
}

fn rebuild_ani(
    source: &Path,
    cache: &SourceCache,
    columns: Option<&str>,
    fingerprint: &str,
) -> Result<()> {
    let temporary = cache.temporary()?;
    if source
        .extension()
        .is_some_and(|extension| extension == "tab")
    {
        annotate::build_ani_index_from_tab(source, temporary.path(), columns)?;
    } else {
        annotate::build_ani_index_auto_v2(source, temporary.path())?;
    }
    anyhow::ensure!(
        ani_fingerprint(source, columns)? == fingerprint,
        "Annotation source changed while building its index: {}",
        source.display()
    );
    cache.publish(temporary, fingerprint)
}

fn parse_bool(s: &str) -> Option<bool> {
    match s.trim().to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "y" => Some(true),
        "0" | "false" | "no" | "n" => Some(false),
        _ => None,
    }
}

fn resolve_output_path(output: &Path, bgzf_after: bool) -> Result<(PathBuf, Option<PathBuf>)> {
    if !bgzf_after {
        return Ok((output.to_path_buf(), None));
    }
    let ext = output.extension().and_then(|e| e.to_str()).unwrap_or("");
    if !matches!(ext, "gz" | "bgz" | "bgzf") {
        return Ok((output.to_path_buf(), None));
    }
    let stem = output
        .file_stem()
        .and_then(|s| s.to_str())
        .context("Output file has no stem")?;
    let mut tmp = output
        .parent()
        .map(|p| p.to_path_buf())
        .unwrap_or_else(|| PathBuf::from("."));
    tmp.push(format!("{}.tmp.vcf", stem));
    let tmp_clone = tmp.clone();
    Ok((tmp, Some(tmp_clone)))
}

pub fn cmd_annotate_index(args: AnnotateIndexArgs) -> Result<()> {
    let out = args.output.clone().unwrap_or_else(|| {
        let mut p = args.input.clone();
        p.set_extension("ani");
        p
    });

    eprintln!("[annotate-index] Input  = {:?}", args.input);
    eprintln!("[annotate-index] Output = {:?}", out);

    let cache = SourceCache::lock(out)?;
    let fingerprint = ani_fingerprint(&args.input, None)?;
    rebuild_ani(&args.input, &cache, None, &fingerprint)?;

    Ok(())
}

fn compress_plain_to_bgzf(input: &Path, output: &Path, level: Option<u32>) -> Result<()> {
    let mut reader = BufReader::new(File::open(input)?);
    let mut writer = crate::bgzf::BgzfWriter::with_compression(
        output,
        flate2::Compression::new(level.unwrap_or(1).min(9)),
    )?;
    std::io::copy(&mut reader, &mut writer)?;
    writer.finish()?;
    Ok(())
}

pub fn cmd_db_build(args: DbBuildArgs) -> Result<()> {
    let out = args.output.clone().unwrap_or_else(|| {
        let mut p = args.input.clone();
        p.set_extension("ani");
        p
    });

    eprintln!("[db-build] Input: {:?}", args.input);
    eprintln!("[db-build] Output: {:?}", out);

    let cache = SourceCache::lock(out)?;
    let fingerprint = ani_fingerprint(&args.input, None)?;
    rebuild_ani(&args.input, &cache, None, &fingerprint)?;

    eprintln!("[db-build] Done");
    Ok(())
}
