use crate::bam::baq::NmWeight;
use crate::bam::bcf_layout::{self, LayoutCtx};
use crate::bam::errmod::{Drand48, pack_base};
use crate::bam::pileup::{
    EngineOpts, IndelEvent, ReadSource, SiteHook, run_engine, strand_bias_phred,
};
use crate::bam::pos_filter::InterestingMap;
use crate::bam::reader::BaqSession;
use crate::bam::samples::{SampleMap, SampleOpts};
use crate::bam::{
    AnnotateSpec, BamReader, ErrorModel, FlagFilters, LiveRead, PileupSite, PresetConfig,
    mpileup_engine_from_records_opts,
};
use crate::call::GvcfBlocker;
use crate::call::haplotype::haplotype_pls;
use crate::call::mcall::{CallResult, CallSite, Caller, CallerOpts, PL_MISSING};
use crate::call::{CallMode, CallStream};
use crate::cli::args::{IndelRealignment, MpileupArgs, PileupOutput};
use crate::fx::FxHashMap;
use crate::regions::RegionSet;
use anyhow::{Context, Result, bail};
use core::fmt::NumBuffer;
use noodles_sam::alignment::record::cigar::op::Kind;
use std::io::Write;
use std::path::{Path, PathBuf};

#[path = "mpileup_assembly_order.rs"]
mod assembly_order;
use assembly_order::AssemblyOrder;

/// Reference contigs are loaded on demand through the `.fai` index.
pub(crate) type Fasta = crate::fasta::IndexedFasta;

pub(crate) fn load_fasta(p: &Path) -> Result<Fasta> {
    Fasta::open(p)
}

/// Format a site/genotype QUAL float the way bcftools prints it: `.` for 0,
/// an integer when whole, otherwise up to two decimals.
fn fmt_qual(q: f64) -> String {
    if q <= 0.0 {
        ".".to_string()
    } else if (q - q.round()).abs() < 1e-3 {
        format!("{:.0}", q)
    } else {
        format!("{:.2}", q)
    }
}

/// Per-BAM preparation shared by both entry points: flag filters, the
/// reference pre-scan (skip-list + BAQ mask), BAQ, and the BAQ-less capping
/// fallback. Returns the union skip-list across samples.
fn prepare_bams(
    bams: &mut [BamReader],
    args: &MpileupArgs,
    flag_filters: &FlagFilters,
    baq_off: bool,
    fasta: Option<&Fasta>,
    timing: bool,
    mean_read_len: Option<usize>,
) -> Option<InterestingMap> {
    let mut combined: Option<InterestingMap> = None;
    // Same threshold the emitter uses, so the sequential and parallel paths
    // visit exactly the sites that can produce output.
    let min_alt = if args.variants_only {
        args.min_alt_reads.max(1)
    } else {
        1
    };
    for r in bams.iter_mut() {
        if flag_filters.is_active() {
            r.records_buf.retain(|lr| flag_filters.passes(lr.flags));
        }
        // The bcftools layout realigns lazily per site (`mplp_realn`).
        if !baq_off && !args.bcftools_layout() {
            match fasta {
                Some(fa) => {
                    let ref_names = r.ref_names.clone();
                    let t_pre = std::time::Instant::now();
                    let pre_arc = std::sync::Arc::new(std::mem::take(&mut r.records_buf));
                    let pre = crate::bam::pos_filter::pre_scan(
                        std::slice::from_ref(&pre_arc),
                        fa,
                        &ref_names,
                        min_alt,
                    );
                    r.records_buf =
                        std::sync::Arc::try_unwrap(pre_arc).unwrap_or_else(|arc| (*arc).clone());
                    if timing {
                        eprintln!(
                            "[KIRA_BT] pre-scan: {:.1}s, skip-list={}, baq-skip={}/{}",
                            t_pre.elapsed().as_secs_f64(),
                            pre.pos_filter.total(),
                            pre.skipped_baq,
                            pre.needs_baq.len(),
                        );
                    }
                    if args.recal {
                        // Empirical qualities learned at non-candidate sites, before BAQ.
                        let t_rc = std::time::Instant::now();
                        let known = args.recal_known.as_ref().map(|p| {
                            crate::bam::pos_filter::KnownSites::load(p, &ref_names).unwrap_or_else(
                                |e| {
                                    eprintln!("mpileup: --recal-known: {e:#}");
                                    std::process::exit(2)
                                },
                            )
                        });
                        if let (Some(k), true) = (&known, timing) {
                            eprintln!("[KIRA_BT] recal: {} known sites masked", k.len());
                        }
                        let arc = std::sync::Arc::new(std::mem::take(&mut r.records_buf));
                        let table = crate::bam::pos_filter::RecalTable::build(
                            std::slice::from_ref(&arc),
                            fa,
                            &ref_names,
                            &pre.pos_filter,
                            known.as_ref(),
                        );
                        r.records_buf =
                            std::sync::Arc::try_unwrap(arc).unwrap_or_else(|a| (*a).clone());
                        table.apply(&mut r.records_buf, fa, &ref_names);
                        if timing {
                            eprintln!(
                                "[KIRA_BT] recal: {} cells calibrated in {:.1}s",
                                table.n_calibrated(),
                                t_rc.elapsed().as_secs_f64()
                            );
                        }
                    }
                    let t1 = std::time::Instant::now();
                    let len = mean_read_len
                        .unwrap_or_else(|| crate::bam::reader::baq_mean_read_len(&r.records_buf));
                    crate::bam::reader::apply_hmm_baq_with_profile(
                        &mut r.records_buf,
                        &ref_names,
                        fa,
                        Some(&pre.needs_baq),
                        args.nm_weight.profile(len),
                        args.redo_baq,
                    );
                    if timing {
                        eprintln!("[KIRA_BT] BAQ: {:.1}s", t1.elapsed().as_secs_f64());
                    }
                    combined = Some(match combined.take() {
                        None => pre.pos_filter,
                        Some(mut m) => {
                            m.merge(pre.pos_filter);
                            m
                        }
                    });
                }
                // No reference: no BAQ, as in bcftools.
                None => {}
            }
        }
    }
    if let Some(filter) = &mut combined {
        filter.freeze();
    }
    combined
}

pub fn cmd_mpileup(args: MpileupArgs) -> Result<()> {
    if !args.prior.is_finite() || args.prior < 0.0 {
        bail!("mpileup: prior must be finite and non-negative");
    }
    if args.inputs.is_empty() {
        bail!("mpileup: need at least one BAM input");
    }

    let preset = args
        .config
        .as_deref()
        .map(PresetConfig::parse)
        .transpose()?;
    let min_mq = preset
        .as_ref()
        .and_then(|p| p.min_mq)
        .unwrap_or(args.min_mq) as u8;
    let min_bq = resolve_min_bq(&args, preset.as_ref());
    let _indel_size = preset
        .as_ref()
        .and_then(|p| p.indel_size)
        .unwrap_or(args.indel_size);
    let baq_off = preset
        .as_ref()
        .and_then(|p| p.no_baq)
        .unwrap_or(args.no_baq);
    let skip_indels = args.skip_indels;
    let annotate_spec = if args.annotate.is_empty() {
        None
    } else {
        Some(args.annotate.join(","))
    };
    let annotate = parse_annotate(&args, annotate_spec.as_deref())?;
    if args.bcftools_layout() {
        if args.variants_only {
            bail!(
                "mpileup: --bcftools-layout writes genotype likelihoods only; -v/--variants-only needs the kira layout"
            );
        }
        if args.assemble {
            bail!("mpileup: --assemble is not available with --bcftools-layout");
        }
    }
    let flag_filters = flag_filters(&args)?;
    let gap_frac = preset
        .as_ref()
        .and_then(|p| p.gap_frac)
        .unwrap_or(args.gap_frac);
    let min_ireads = args.min_ireads;
    let sopts = SampleOpts::parse(
        args.samples.as_deref(),
        args.samples_file.as_deref(),
        args.read_groups.as_deref(),
        args.ignore_rg,
    )?;
    let (smap, bam_ids) = build_sample_map(&args.inputs, args.fasta_ref.as_deref(), &sopts)?;
    if args.recal && args.stream {
        bail!(
            "mpileup: --recal needs two passes over the reads and cannot be combined with --stream"
        );
    }
    if args.recal && args.fasta_ref.is_none() {
        bail!("mpileup: --recal needs the reference (-f)");
    }
    let regions = collect_regions(&args)?;

    let fasta = args.fasta_ref.as_ref().map(|p| load_fasta(p)).transpose()?;
    if args.write_index.is_some() && args.output.as_deref().is_none_or(|p| p == Path::new("-")) {
        bail!("--write-index requires an output file");
    }
    let kind = args
        .output_type
        .as_deref()
        .map(crate::vcf::sink::parse_output_type)
        .transpose()?
        .unwrap_or(crate::vcf::sink::OutputKind::Vcf);
    let mut out = crate::vcf::sink::StreamingVcfSink::new(args.output.as_deref(), kind);

    let timing = std::env::var("KIRA_BT_TIMING").is_ok();
    if args.stream {
        run_streaming(
            &args,
            &flag_filters,
            baq_off,
            fasta,
            &annotate,
            min_mq,
            min_bq,
            skip_indels,
            min_ireads,
            gap_frac,
            &smap,
            &bam_ids,
            regions.as_ref(),
            timing,
            &mut out,
        )?;
        return finish_output(out, &args);
    }
    if args.bcftools_layout() && (args.regions.is_some() || args.regions_file.is_some()) {
        let targets = collect_targets(&args)?;
        let mut header_written = false;
        for (c, b, e) in ordered_regions(&args)? {
            let mut bams: Vec<BamReader> = Vec::with_capacity(args.inputs.len());
            for (p, id) in args.inputs.iter().zip(&bam_ids) {
                let Some(id) = id else { continue };
                bams.push(open_input(
                    p,
                    Some(&[(c.clone(), b, e)]),
                    args.fasta_ref.as_deref(),
                    &smap,
                    *id,
                )?);
            }
            let combined_filter = prepare_bams(
                &mut bams,
                &args,
                &flag_filters,
                baq_off,
                fasta.as_ref(),
                timing,
                None,
            );
            let mut one = RegionSet::default();
            one.add(&c, b, e);
            one.finalize();
            run_prepared(
                bams,
                &args,
                combined_filter,
                fasta.as_ref(),
                &annotate,
                min_mq,
                min_bq,
                skip_indels,
                min_ireads,
                gap_frac,
                &smap.names,
                Some(&one),
                targets.as_ref(),
                !header_written,
                None,
                timing,
                &mut TextOutput(&mut out),
            )?;
            header_written = true;
        }
        return finish_output(out, &args);
    }
    let region_list: Option<Vec<(String, u32, u32)>> = regions
        .as_ref()
        .map(|rs| rs.iter().map(|(c, b, e)| (c.to_string(), b, e)).collect());
    let mut bams: Vec<BamReader> = Vec::with_capacity(args.inputs.len());
    for (p, id) in args.inputs.iter().zip(&bam_ids) {
        let Some(id) = id else { continue };
        let t0 = std::time::Instant::now();
        let r = open_input(
            p,
            region_list.as_deref(),
            args.fasta_ref.as_deref(),
            &smap,
            *id,
        )?;
        if timing {
            eprintln!(
                "[KIRA_BT] BAM load: {:.1}s, {} records",
                t0.elapsed().as_secs_f64(),
                r.records_buf.len()
            );
        }
        bams.push(r);
    }
    let combined_filter = prepare_bams(
        &mut bams,
        &args,
        &flag_filters,
        baq_off,
        fasta.as_ref(),
        timing,
        None,
    );

    run_prepared(
        bams,
        &args,
        combined_filter,
        fasta.as_ref(),
        &annotate,
        min_mq,
        min_bq,
        skip_indels,
        min_ireads,
        gap_frac,
        &smap.names,
        regions.as_ref(),
        None,
        true,
        None,
        timing,
        &mut TextOutput(&mut out),
    )?;
    finish_output(out, &args)
}

fn finish_output(out: crate::vcf::sink::StreamingVcfSink, args: &MpileupArgs) -> Result<()> {
    out.finish()?;
    if let Some(format) = &args.write_index {
        crate::vcf::sink::write_output_index(args.output.as_deref(), format)?;
    }
    Ok(())
}

/// `-Q`: the preset, the flag, then the layout's default (bcftools 1.19
/// skips only quality 0; kira keeps its historical 13).
fn resolve_min_bq(args: &MpileupArgs, preset: Option<&PresetConfig>) -> u8 {
    preset
        .and_then(|p| p.min_bq)
        .or(args.min_bq)
        .unwrap_or(if args.bcftools_layout() { 1 } else { 13 })
        .min(255) as u8
}

/// Read-level flag filters. The bcftools layout uses bcftools' rules alone:
/// `--ff` is the only exclusion (its default drops unmapped, secondary,
/// QC-fail and duplicate reads, not supplementary ones) and `--rf` skips
/// reads with every listed bit unset.
fn flag_filters(args: &MpileupArgs) -> Result<FlagFilters> {
    if args.bcftools_layout() {
        let mut f = FlagFilters::from_full(
            args.ef,
            args.df,
            args.if_,
            args.nf,
            None,
            args.ff.as_deref(),
        )?
        .with_skip_all(args.skip_all_set.as_deref(), args.skip_all_unset.as_deref())?;
        if let Some(rf) = &args.rf {
            f.skip_all_unset |= crate::bam::mpileup_opts::parse_sam_flags(rf)?;
        }
        return Ok(f);
    }
    FlagFilters::from_full(
        args.ef,
        args.df,
        args.if_,
        args.nf,
        args.rf.as_deref(),
        args.ff.as_deref(),
    )?
    .with_skip_all(args.skip_all_set.as_deref(), args.skip_all_unset.as_deref())
}

/// Samples from the input headers under `-s/-S/-G` (bcftools' `bam_smpl`);
/// per input, its id in the map or `None` when bcftools would drop the file.
fn build_sample_map(
    inputs: &[PathBuf],
    reference: Option<&Path>,
    sopts: &SampleOpts,
) -> Result<(SampleMap, Vec<Option<usize>>)> {
    let mut smap = SampleMap::default();
    let mut ids = Vec::with_capacity(inputs.len());
    let mut dictionary = None;
    for p in inputs {
        let h = BamReader::read_header_only(p, reference)
            .with_context(|| format!("open {}", p.display()))?;
        if let Some(expected) = &dictionary {
            validate_reference_dictionary(expected, &h)?;
        } else {
            dictionary = Some(h.clone());
        }
        let id = smap.add_bam(&h, &p.to_string_lossy(), sopts);
        if id.is_none() {
            eprintln!(
                "[mpileup] warning: no selected read group in {}, skipping the file",
                p.display()
            );
        }
        ids.push(id);
    }
    if smap.names.is_empty() {
        bail!("mpileup: failed to find a file header with usable read groups");
    }
    Ok((smap, ids))
}

fn validate_reference_dictionary(
    expected: &noodles_sam::Header,
    actual: &noodles_sam::Header,
) -> Result<()> {
    let a = expected.reference_sequences();
    let b = actual.reference_sequences();
    if a.len() != b.len()
        || !a
            .iter()
            .zip(b.iter())
            .all(|((an, av), (bn, bv))| an == bn && av.length() == bv.length())
    {
        bail!(
            "mpileup: incompatible reference dictionaries: @SQ names, order and lengths must match"
        );
    }
    Ok(())
}

#[cfg(test)]
mod dictionary_tests {
    use super::*;

    fn header(entries: &[(&str, usize)]) -> noodles_sam::Header {
        let mut builder = noodles_sam::Header::builder();
        for (name, len) in entries {
            builder = builder.add_reference_sequence(
                *name,
                noodles_sam::header::record::value::Map::<
                    noodles_sam::header::record::value::map::ReferenceSequence,
                >::new(std::num::NonZeroUsize::new(*len).unwrap()),
            );
        }
        builder.build()
    }

    #[test]
    fn regression_reference_names_order_and_lengths_must_agree() {
        let a = header(&[("chr1", 1000), ("chr2", 2000)]);
        assert!(validate_reference_dictionary(&a, &a).is_ok());
        for b in [
            header(&[("chr2", 2000), ("chr1", 1000)]),
            header(&[("chr1", 1001), ("chr2", 2000)]),
            header(&[("chr1", 1000)]),
        ] {
            assert!(validate_reference_dictionary(&a, &b).is_err());
        }
    }
}

/// Load one input with every read tagged by its sample.
fn open_input(
    p: &Path,
    regions: Option<&[(String, u32, u32)]>,
    reference: Option<&Path>,
    smap: &SampleMap,
    bam_id: usize,
) -> Result<BamReader> {
    let resolve = |rg: Option<&[u8]>| smap.sample_id(bam_id, rg);
    match regions {
        Some(r) => BamReader::open_with_regions_resolved(p, r, reference, Some(&resolve)),
        None => BamReader::open_with_reference_resolved(p, reference, Some(&resolve)),
    }
}

/// One `BamReader` per sample, reads merged across inputs in position order.
fn regroup_by_sample(bams: Vec<BamReader>, n: usize) -> Vec<BamReader> {
    let header = bams[0].header.clone();
    let ref_names = bams[0].ref_names.clone();
    let mut per: Vec<Vec<LiveRead>> = (0..n).map(|_| Vec::new()).collect();
    let single_source = bams.len() == 1;
    for b in bams {
        for lr in b.records_buf {
            if lr.sample_idx < n {
                per[lr.sample_idx].push(lr);
            }
        }
    }
    per.into_iter()
        .map(|mut v| {
            if !single_source {
                v.sort_by_key(|lr| (lr.ref_id, lr.ref_start));
            }
            BamReader::from_parts(v, header.clone(), Vec::new(), ref_names.clone())
        })
        .collect()
}

/// `-a` under the requested layout: kira's tag set, or bcftools' defaults
/// and tag names with `--bcftools-layout`.
fn parse_annotate(args: &MpileupArgs, spec: Option<&str>) -> Result<AnnotateSpec> {
    let mut annotate = if args.bcftools_layout() {
        AnnotateSpec::parse_bcftools(spec)
    } else {
        AnnotateSpec::parse(spec)
    }?;
    if args.gvcf.is_some() {
        annotate.fmt_dp = true;
    }
    Ok(annotate)
}

/// Read and base filters of the pileup pass. The bcftools layout applies
/// bcftools' defaults (`--delta-BQ 30`, `--max-BQ 60`, orphan pairs dropped
/// unless `-A`); the kira layout applies the two quality knobs only when
/// given explicitly.
fn engine_opts(args: &MpileupArgs, min_mq: u8, min_bq: u8, skip_indels: bool) -> EngineOpts {
    let mut o = EngineOpts::new(min_mq, min_bq, skip_indels, !args.ignore_overlaps);
    let clamp = |v: u32| v.min(255) as u8;
    if args.bcftools_layout() {
        o.native_indel_counts = false;
        o.max_bq = Some(clamp(args.max_bq.unwrap_or(60)));
        o.delta_bq = Some(clamp(args.delta_bq.unwrap_or(30)));
        o.skip_orphans = !args.count_orphans;
        o.keep_n = true;
        o.emit_covered = true;
        o.max_depth = Some(args.max_depth.unwrap_or(250));
        o.builtin_flag_skip = false;
    } else {
        o.max_bq = args.max_bq.map(clamp);
        o.delta_bq = args.delta_bq.map(clamp);
        o.max_depth = args.max_depth.filter(|&depth| depth > 0);
    }
    o.emit_covered |= args.observations.is_some();
    o
}

fn ordered_regions(args: &MpileupArgs) -> Result<Vec<(String, u32, u32)>> {
    let Some(regions) =
        RegionSet::from_args(args.regions.as_deref(), args.regions_file.as_deref())?
    else {
        return Ok(Vec::new());
    };
    Ok(regions
        .iter()
        .map(|(contig, begin, end)| (contig.to_string(), begin, end))
        .collect())
}

/// bcftools' `mplp_realn` (1.19, `MPLP_REALN_PARTIAL`): at a site where some
/// pileup read carries an indel, BAQ is applied once to the reads that have
/// not been realigned yet, skipping reads whose indel sits far from both
/// ends when the pileup is deep enough. Positions before the first
/// qualifying site keep the reads' original qualities.
fn bcftools_realn_hook<'a>(
    fasta: &'a Fasta,
    ref_names: &'a [String],
    kept: Vec<bool>,
    max_read_len: usize,
    redo: bool,
    nm_weight: NmWeight,
    regions: Option<&'a RegionSet>,
    targets: Option<&'a RegionSet>,
) -> Box<SiteHook<'a>> {
    let mut baq = None;
    Box::new(move |live: &mut [LiveRead], ref_id: usize, pos: u32| {
        let Some(chromosome) = ref_names.get(ref_id) else {
            return;
        };
        if [regions, targets]
            .iter()
            .flatten()
            .any(|filter| !filter.contains(chromosome, pos + 1))
        {
            return;
        }
        let (mut nt, mut has_indel, mut has_clip) = (0i64, 0i64, 0i64);
        let (mut min_indel, mut max_indel) = (i64::MAX, i64::MIN);
        for lr in live.iter_mut() {
            if !kept.get(lr.sample_idx).copied().unwrap_or(false) {
                continue;
            }
            nt += 1;
            lr.seek(pos);
            let indel = match lr.indel_after(pos) {
                Some(IndelEvent::Ins(s)) => s.len() as i64,
                Some(IndelEvent::Del(l)) => -(l as i64),
                None => 0,
            };
            let cigar_indel = lr
                .cigar_pairs
                .iter()
                .any(|(k, _)| matches!(k, Kind::Insertion | Kind::Deletion | Kind::Skip));
            if cigar_indel || indel != 0 {
                has_indel += 1;
            }
            if lr.has_softclip {
                has_clip += 1;
            }
            max_indel = max_indel.max(indel);
            min_indel = min_indel.min(indel);
        }
        if has_indel == 0
            || ((has_clip as f64) < 0.2 * nt as f64
                && max_indel == min_indel
                && ((has_indel as f64) < 0.1 * nt as f64 || has_indel == 1))
        {
            return;
        }
        let realn_dist = 40 + 10 * i64::from(nt < 40) + 10 * i64::from(nt < 20);
        for lr in live.iter_mut() {
            if !kept.get(lr.sample_idx).copied().unwrap_or(false) || lr.realigned {
                continue;
            }
            lr.realigned = true;
            let l_qseq = lr.seq().len();
            if l_qseq > max_read_len {
                continue;
            }
            let cig = &lr.cigar_pairs;
            if nt > 15 && cig.len() > 1 {
                let long = l_qseq > 500;
                let is_match = |k: Kind| {
                    matches!(
                        k,
                        Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
                    )
                };
                let (mut lm, mut rm, mut nm) = (0i64, 0i64, 0usize);
                for &(k, l) in cig.iter() {
                    if long && matches!(k, Kind::HardClip | Kind::SoftClip) {
                        continue;
                    }
                    if is_match(k) {
                        lm += l as i64;
                        nm += 1;
                    } else {
                        break;
                    }
                }
                if nm != cig.len() {
                    for &(k, l) in cig.iter().rev() {
                        if long && matches!(k, Kind::HardClip | Kind::SoftClip) {
                            continue;
                        }
                        if is_match(k) {
                            rm += l as i64;
                        } else {
                            break;
                        }
                    }
                    if lm >= realn_dist * 4 && rm >= realn_dist * 4 {
                        continue;
                    }
                    if lm >= realn_dist
                        && rm >= realn_dist
                        && (has_clip as f64) < (0.15 + 0.05 * f64::from(nt > 20)) * nt as f64
                    {
                        continue;
                    }
                }
            }
            if l_qseq > 500 {
                let rl: i64 = cig
                    .iter()
                    .filter(|(k, _)| {
                        matches!(
                            k,
                            Kind::Match
                                | Kind::SequenceMatch
                                | Kind::SequenceMismatch
                                | Kind::Deletion
                                | Kind::Skip
                        )
                    })
                    .map(|(_, l)| *l as i64)
                    .sum();
                if (rl - l_qseq as i64).abs() * l_qseq as i64 >= 500_000 {
                    continue;
                }
            }
            baq.get_or_insert_with(|| {
                let profile = nm_weight.profile(lr.seq().len());
                BaqSession::new(fasta, profile, redo)
            })
            .apply(lr, ref_names);
        }
    })
}

/// `-t/-T` targets, applied as a position filter (never as an iterator).
fn collect_targets(args: &MpileupArgs) -> Result<Option<RegionSet>> {
    let mut set = RegionSet::default();
    let mut any = false;
    if let Some(s) = &args.targets {
        for (c, b, e) in RegionSet::from_cli(s)?.iter() {
            set.add(c, b, e);
        }
        any = true;
    }
    if let Some(f) = &args.targets_file {
        for (c, b, e) in RegionSet::from_file(f)?.iter() {
            set.add(c, b, e);
        }
        any = true;
    }
    if !any {
        return Ok(None);
    }
    set.finalize();
    Ok(Some(set))
}

/// `-r/-R/-t/-T`: comma lists and region files (BED or `chr:beg-end`),
/// merged per contig so overlapping regions fetch every read once.
fn collect_regions(args: &MpileupArgs) -> Result<Option<RegionSet>> {
    let mut set = RegionSet::default();
    let mut any = false;
    for s in [&args.regions, &args.targets].into_iter().flatten() {
        for (c, b, e) in RegionSet::from_cli(s)?.iter() {
            set.add(c, b, e);
        }
        any = true;
    }
    for f in [&args.regions_file, &args.targets_file]
        .into_iter()
        .flatten()
    {
        for (c, b, e) in RegionSet::from_file(f)?.iter() {
            set.add(c, b, e);
        }
        any = true;
    }
    if !any {
        return Ok(None);
    }
    set.finalize();
    Ok(Some(set))
}

/// `--stream`: decode each BAM on its own thread and pile up straight from
/// the channels, so no BAM is held in memory. Flag filters and BAQ run per
/// read on the decoder threads; without the reference pre-scan every
/// covered site is visited.
#[allow(clippy::too_many_arguments)]
fn run_streaming<W: Write>(
    args: &MpileupArgs,
    flag_filters: &FlagFilters,
    baq_off: bool,
    fasta: Option<Fasta>,
    annotate: &AnnotateSpec,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    min_ireads: u32,
    gap_frac: f64,
    smap: &SampleMap,
    bam_ids: &[Option<usize>],
    regions: Option<&RegionSet>,
    timing: bool,
    out: &mut W,
) -> Result<()> {
    use crate::bam::{ReadHook, StreamingBam};
    let fasta = fasta.map(std::sync::Arc::new);
    let workers = (crate::threads::bam_workers() / args.inputs.len().max(1)).max(1);
    let bcftools_layout = args.bcftools_layout();
    let redo_baq = args.redo_baq;
    // One decoder per input feeds one engine source, so each input must map
    // to exactly its own sample, in input order.
    let smap_arc = std::sync::Arc::new(smap.clone());
    let mut stream_inputs: Vec<(&PathBuf, usize)> = Vec::new();
    for (p, id) in args.inputs.iter().zip(bam_ids) {
        let Some(id) = id else { continue };
        let ss = smap.file_samples(*id);
        if ss.len() != 1 || ss[0] != stream_inputs.len() {
            bail!(
                "mpileup --stream: each input must carry exactly one sample of its own; {} does not (use the default mode)",
                p.display()
            );
        }
        stream_inputs.push((p, *id));
    }
    let mut streams = Vec::with_capacity(stream_inputs.len());
    for (i, (p, bam_id)) in stream_inputs.iter().enumerate() {
        let bam_id = *bam_id;
        let flags = flag_filters.clone();
        let fa = fasta.clone();
        let nm_weight = args.nm_weight;
        let mut baq = None;
        let hook: ReadHook = Box::new(move |lr: &mut LiveRead, ref_names: &[String]| -> bool {
            if flags.is_active() && !flags.passes(lr.flags) {
                return false;
            }
            if baq_off || bcftools_layout {
                return true;
            }
            // Without a reference there is no BAQ, as in bcftools.
            if let Some(fa) = &fa {
                baq.get_or_insert_with(|| {
                    let profile = nm_weight.profile(lr.seq().len());
                    BaqSession::new(fa.clone(), profile, redo_baq)
                })
                .apply(lr, ref_names);
            }
            true
        });
        let sm = std::sync::Arc::clone(&smap_arc);
        let resolver: std::sync::Arc<dyn Fn(Option<&[u8]>) -> Option<usize> + Send + Sync> =
            std::sync::Arc::new(move |rg| sm.sample_id(bam_id, rg));
        let _ = i;
        let s = StreamingBam::open_with_resolver(p, resolver, workers, Some(hook))
            .with_context(|| format!("open {}", p.display()))?;
        streams.push(s);
    }

    let samples: Vec<String> = smap.names.clone();
    let sample_keep: Vec<bool> = vec![true; samples.len()];
    let any_filter = false;
    let ref_names = streams[0].ref_names.clone();
    let ref_lengths = streams[0].ref_lengths.clone();
    if args.bcftools_layout() {
        write_bcftools_header(
            out,
            annotate,
            &ref_names,
            &ref_lengths,
            &samples,
            &sample_keep,
            any_filter,
            args.fasta_ref.as_deref(),
            args.gvcf.is_some(),
        )?;
    } else {
        write_vcf_header(
            out,
            annotate,
            &ref_names,
            &ref_lengths,
            &samples,
            &sample_keep,
            any_filter,
            args.assemble,
        )?;
    }

    let em = ErrorModel::new();
    let mut gvcf_blocker: Option<GvcfBlocker> = args
        .gvcf
        .as_ref()
        .map(|s| GvcfBlocker::from_spec(s))
        .transpose()?;
    let caller = site_caller(args, &sample_keep, any_filter);
    let eo = engine_opts(args, min_mq, min_bq, skip_indels);
    let ctx = EmitCtx {
        args,
        em: &em,
        seed: args.seed,
        rng: std::sync::Mutex::new(Drand48::new(args.seed as u32)),
        snp_bias: std::sync::Mutex::new((Some(0.0), Some(0.0))),
        caller: &caller,
        fused: None,
        typed_blocks: None,
        annotate,
        fmt_keys: format_keys(annotate).join(":"),
        fasta: fasta.as_deref(),
        ref_names: &ref_names,
        sample_keep: &sample_keep,
        any_filter,
        skip_indels,
        min_ireads,
        gap_frac,
        hp_indel: args.hp_indel,
        realign: args.indel_realign,
        assemble: args.assemble,
        regions,
        targets: None,
        engine: eo,
    };

    if timing {
        eprintln!(
            "[KIRA_BT] engine: streaming, {} decoder thread(s)",
            streams.len()
        );
    }
    let mut err: Option<anyhow::Error> = None;
    let mut buf = SiteBuffer::default();
    let mut hook: Option<Box<SiteHook<'_>>> =
        match (args.bcftools_layout() && !baq_off, fasta.as_deref()) {
            (true, Some(fa)) => Some(bcftools_realn_hook(
                fa,
                &ref_names,
                sample_keep.clone(),
                args.max_read_len,
                args.redo_baq,
                args.nm_weight,
                ctx.regions,
                ctx.targets,
            )),
            _ => None,
        };
    let mut ordering = ctx.assemble.then(|| AssemblyOrder::new(ctx.ref_names));
    crate::bam::mpileup_engine_streaming_opts(
        streams,
        &eo,
        hook.as_deref_mut(),
        &mut |site, reads| {
            if err.is_none()
                && let Err(e) = write_ordered_site(
                    site,
                    reads,
                    &ctx,
                    &mut gvcf_blocker,
                    &mut buf,
                    &mut ordering,
                    &mut TextOutput(&mut *out),
                )
            {
                err = Some(e);
            }
        },
    )?;
    if let Some(e) = err {
        return Err(e);
    }
    finish_ordered_sites(gvcf_blocker.as_mut(), ordering, out)?;
    Ok(())
}

/// Render one site (or fold it into the open gVCF block) and write it.
#[derive(Default)]
struct SiteBuffer {
    bytes: Vec<u8>,
    records: Vec<CallRow>,
}

impl SiteBuffer {
    fn clear(&mut self) {
        self.bytes.clear();
        self.records.clear();
    }
}

#[derive(Clone, Copy)]
pub(super) struct CallRow {
    pub(super) start: usize,
    pub(super) end: usize,
    pub(super) info_end: usize,
    pub(super) ref_id: usize,
    pub(super) pos: u32,
    pub(super) ref_len: usize,
    pub(super) base: u8,
    pub(super) is_reference: bool,
    pub(super) reference_ploidy: Option<u8>,
    pub(super) depth: u32,
}

pub(super) trait PileupWriter: Write {
    fn typed_blocks(&self) -> Option<u32> {
        None
    }

    fn write_sites(&mut self, data: &[u8], _: &[CallRow], _: &[String]) -> Result<()> {
        self.write_all(data)?;
        Ok(())
    }
}

pub(super) struct TextOutput<W>(pub(super) W);

impl<W: Write> Write for TextOutput<W> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.0.write(data)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush()
    }
}

impl<W: Write> PileupWriter for TextOutput<W> {}

fn write_site<W: PileupWriter>(
    site: &PileupSite,
    reads: &[LiveRead],
    ctx: &EmitCtx,
    gvcf: &mut Option<GvcfBlocker>,
    buf: &mut SiteBuffer,
    out: &mut W,
) -> Result<()> {
    buf.clear();
    if let Some(g) = gvcf.as_mut() {
        if ctx.args.bcftools_layout() {
            emit_site(site, reads, ctx, buf)?;
            g.write_likelihoods(std::str::from_utf8(&buf.bytes)?, out)?;
            return Ok(());
        }
        if !emit_site_or_gvcf(site, reads, ctx, buf, Some(g), out)? {
            return Ok(());
        }
    } else {
        emit_site(site, reads, ctx, buf)?;
    }
    out.write_sites(&buf.bytes, &buf.records, ctx.ref_names)
        .context("write mpileup output")
}

fn write_ordered_site<W: PileupWriter>(
    site: &PileupSite,
    reads: &[LiveRead],
    ctx: &EmitCtx,
    gvcf: &mut Option<GvcfBlocker>,
    buf: &mut SiteBuffer,
    ordering: &mut Option<AssemblyOrder<'_>>,
    out: &mut W,
) -> Result<()> {
    if let Some(ordering) = ordering {
        write_site(
            site,
            reads,
            ctx,
            gvcf,
            buf,
            &mut TextOutput(&mut ordering.output),
        )?;
        ordering.advance(site.ref_id, site.pos.saturating_add(1), gvcf.as_ref(), out)
    } else {
        write_site(site, reads, ctx, gvcf, buf, out)
    }
}

fn finish_ordered_sites(
    gvcf: Option<&mut GvcfBlocker>,
    ordering: Option<AssemblyOrder<'_>>,
    out: &mut impl Write,
) -> Result<()> {
    if let Some(mut ordering) = ordering {
        if let Some(blocker) = gvcf {
            blocker.flush(&mut TextOutput(&mut ordering.output))?;
        }
        ordering.finish(out)?;
    } else if let Some(blocker) = gvcf {
        blocker.flush(out)?;
    }
    Ok(())
}

/// Run mpileup over already-built [`BamReader`]s (records in memory) and write
/// VCF to `out`. Same logic as [`cmd_mpileup`] minus the file-opening — for the
/// fused `solid` pipeline that hands sorted in-memory records straight here.
pub fn run_mpileup_from_bams<W: Write>(
    bams: Vec<BamReader>,
    args: &MpileupArgs,
    out: &mut W,
) -> Result<()> {
    let fasta = args.fasta_ref.as_ref().map(|p| load_fasta(p)).transpose()?;
    run_mpileup_from_bams_with_reference(bams, args, fasta.as_ref(), None, None, out)?;
    out.flush()?;
    Ok(())
}

pub(super) enum WindowOutput<'a> {
    Region {
        region: &'a RegionSet,
        write_header: bool,
    },
    Batches {
        reads: &'a mut dyn Iterator<Item = Result<Vec<LiveRead>>>,
        region: Option<&'a RegionSet>,
        write_header: bool,
    },
}

struct BatchedReads<F> {
    load: F,
    current: std::vec::IntoIter<LiveRead>,
    error: Option<anyhow::Error>,
}

impl<F: FnMut() -> Option<Result<Vec<LiveRead>>>> ReadSource for BatchedReads<F> {
    fn next_read(&mut self, opts: &EngineOpts, sample_idx: usize) -> Option<LiveRead> {
        while self.error.is_none() {
            if let Some(read) = self.current.next_read(opts, sample_idx) {
                return Some(read);
            }
            self.current = Vec::new().into_iter();
            match (self.load)()? {
                Ok(reads) => self.current = reads.into_iter(),
                Err(error) => self.error = Some(error),
            }
        }
        None
    }
}

pub(super) fn run_mpileup_from_bams_with_reference<W: Write>(
    bams: Vec<BamReader>,
    args: &MpileupArgs,
    fasta: Option<&Fasta>,
    mean_read_len: Option<usize>,
    window: Option<WindowOutput<'_>>,
    out: &mut W,
) -> Result<()> {
    run_mpileup_from_bams_with_writer(
        bams,
        args,
        fasta,
        mean_read_len,
        window,
        &mut TextOutput(out),
    )
}

pub(super) fn run_mpileup_from_bams_with_writer<W: PileupWriter>(
    mut bams: Vec<BamReader>,
    args: &MpileupArgs,
    fasta: Option<&Fasta>,
    mean_read_len: Option<usize>,
    window: Option<WindowOutput<'_>>,
    out: &mut W,
) -> Result<()> {
    if bams.is_empty() {
        bail!("mpileup: no records");
    }
    let preset = args
        .config
        .as_deref()
        .map(PresetConfig::parse)
        .transpose()?;
    let min_mq = preset
        .as_ref()
        .and_then(|p| p.min_mq)
        .unwrap_or(args.min_mq) as u8;
    let min_bq = resolve_min_bq(args, preset.as_ref());
    let baq_off = preset
        .as_ref()
        .and_then(|p| p.no_baq)
        .unwrap_or(args.no_baq);
    let skip_indels = args.skip_indels;
    let annotate_spec = if args.annotate.is_empty() {
        None
    } else {
        Some(args.annotate.join(","))
    };
    let annotate = parse_annotate(args, annotate_spec.as_deref())?;
    let flag_filters = flag_filters(args)?;
    let gap_frac = preset
        .as_ref()
        .and_then(|p| p.gap_frac)
        .unwrap_or(args.gap_frac);
    let min_ireads = args.min_ireads;
    let timing = std::env::var("KIRA_BT_TIMING").is_ok();

    // In-memory inputs: one sample per reader, named from its read groups.
    let mut samples: Vec<String> = Vec::with_capacity(bams.len());
    for (i, b) in bams.iter_mut().enumerate() {
        for lr in b.records_buf.iter_mut() {
            lr.sample_idx = i;
        }
        samples.push(
            b.samples
                .first()
                .cloned()
                .unwrap_or_else(|| format!("sample{i}")),
        );
    }
    for bam in bams.iter().skip(1) {
        validate_reference_dictionary(&bams[0].header, &bam.header)?;
    }
    if let Some(fasta) = fasta {
        for bam in &bams {
            let mut last_ref_id = None;
            for read in &bam.records_buf {
                if last_ref_id == Some(read.ref_id) {
                    continue;
                }
                let contig = bam
                    .ref_names
                    .get(read.ref_id)
                    .with_context(|| format!("unknown reference sequence ID {}", read.ref_id))?;
                if fasta.try_contig(contig)?.is_none() {
                    bail!("reference contig {contig} is missing");
                }
                last_ref_id = Some(read.ref_id);
            }
        }
    }
    let combined_filter = prepare_bams(
        &mut bams,
        args,
        &flag_filters,
        baq_off,
        fasta,
        timing,
        mean_read_len,
    );
    let (region, write_header, batches) = match window {
        Some(WindowOutput::Region {
            region,
            write_header,
        }) => (Some(region), write_header, None),
        Some(WindowOutput::Batches {
            reads,
            region,
            write_header,
        }) => (region, write_header, Some(reads)),
        None => (None, true, None),
    };
    let mut batch_source = batches.map(|reads| {
        let mut bam = BamReader::from_parts(
            Vec::new(),
            bams[0].header.clone(),
            Vec::new(),
            bams[0].ref_names.clone(),
        );
        BatchedReads {
            load: move || {
                reads.next().map(|batch| {
                    bam.records_buf = batch?;
                    if let (Some(fasta), Some(first)) = (fasta, bam.records_buf.first()) {
                        let contig = &bam.ref_names[first.ref_id];
                        if fasta.try_contig(contig)?.is_none() {
                            bail!("reference contig {contig} is missing");
                        }
                    }
                    prepare_bams(
                        std::slice::from_mut(&mut bam),
                        args,
                        &flag_filters,
                        baq_off,
                        fasta,
                        timing,
                        mean_read_len,
                    );
                    Ok(std::mem::take(&mut bam.records_buf))
                })
            },
            current: Vec::new().into_iter(),
            error: None,
        }
    });
    let result = run_prepared(
        bams,
        args,
        combined_filter,
        fasta,
        &annotate,
        min_mq,
        min_bq,
        skip_indels,
        min_ireads,
        gap_frac,
        &samples,
        region,
        None,
        write_header,
        batch_source
            .as_mut()
            .map(|source| source as &mut dyn ReadSource),
        timing,
        out,
    );
    if let Some(error) = batch_source.and_then(|source| source.error) {
        return Err(error);
    }
    result
}

#[allow(clippy::too_many_arguments)]
fn run_prepared<W: PileupWriter>(
    bams: Vec<BamReader>,
    args: &MpileupArgs,
    combined_filter: Option<InterestingMap>,
    fasta: Option<&Fasta>,
    annotate: &AnnotateSpec,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    min_ireads: u32,
    gap_frac: f64,
    sample_names: &[String],
    regions: Option<&RegionSet>,
    targets: Option<&RegionSet>,
    write_header: bool,
    read_source: Option<&mut dyn ReadSource>,
    timing: bool,
    out: &mut W,
) -> Result<()> {
    if bams.is_empty() {
        bail!("mpileup: no input left after sample selection");
    }
    let samples: Vec<String> = sample_names.to_vec();
    let sample_keep: Vec<bool> = vec![true; samples.len()];
    let any_filter = false;
    let bams = regroup_by_sample(bams, samples.len());

    let ref_names: Vec<String> = bams[0].ref_names.clone();
    let ref_lengths: Vec<u64> = bams[0].ref_lengths.clone();

    let mut tags = annotate.clone();
    let mut fused = None;
    if !matches!(args.stage, PileupOutput::Standard) {
        anyhow::ensure!(samples.len() == 1, "SOLID requires one sample");
        let mut header = Vec::new();
        tags.fmt_gq = false;
        tags.fmt_pl = true;
        tags.info_qs = matches!(args.stage, PileupOutput::Evidence(_));
        write_vcf_header(
            &mut header,
            &tags,
            &ref_names,
            &ref_lengths,
            &samples,
            &sample_keep,
            any_filter,
            args.assemble,
        )?;
        if let PileupOutput::Call(cfg) = &args.stage {
            let mut caller = CallStream::new(Vec::new(), cfg.as_ref().clone())?;
            let lines = std::str::from_utf8(&header)?
                .lines()
                .map(str::to_owned)
                .collect::<Vec<_>>();
            caller.write_header(&lines)?;
            if write_header {
                out.write_all(&caller.take_header())?;
            }
            fused = Some(caller);
        } else if write_header {
            out.write_all(&header)?;
        }
    } else if write_header {
        if args.bcftools_layout() {
            write_bcftools_header(
                out,
                annotate,
                &ref_names,
                &ref_lengths,
                &samples,
                &sample_keep,
                any_filter,
                args.fasta_ref.as_deref(),
                args.gvcf.is_some(),
            )?;
        } else {
            write_vcf_header(
                out,
                annotate,
                &ref_names,
                &ref_lengths,
                &samples,
                &sample_keep,
                any_filter,
                args.assemble,
            )?;
        }
    }

    let annotate = &tags;
    let em = ErrorModel::new();
    let mut gvcf_blocker = args
        .gvcf
        .as_deref()
        .map(GvcfBlocker::from_spec)
        .transpose()?;

    let n_chunks = args.threads.max(1);
    // Lazy per-site BAQ makes the bcftools layout order-dependent, so it
    // always runs sequentially.
    let engine = engine_opts(args, min_mq, min_bq, skip_indels);
    let parallel_eligible = read_source.is_none()
        && n_chunks > 1
        && gvcf_blocker.is_none()
        && !args.bcftools_layout()
        && engine.max_depth.is_none();
    // The skip-list drops reference-only sites; that is only valid when such
    // sites are never emitted. It is then applied on every path so the output
    // does not depend on the thread count.
    let pos_filter = if read_source.is_none()
        && args.variants_only
        && !args.emit_reference
        && args.observations.is_none()
        && gvcf_blocker.is_none()
        && engine.max_depth.is_none()
    {
        combined_filter
    } else {
        None
    };

    let caller = site_caller(args, &sample_keep, any_filter);
    let ctx = EmitCtx {
        args,
        em: &em,
        seed: args.seed,
        rng: std::sync::Mutex::new(Drand48::new(args.seed as u32)),
        snp_bias: std::sync::Mutex::new((Some(0.0), Some(0.0))),
        caller: &caller,
        fused: fused.as_ref(),
        typed_blocks: out.typed_blocks().filter(|_| !args.assemble),
        annotate,
        fmt_keys: format_keys(annotate).join(":"),
        fasta,
        ref_names: &ref_names,
        sample_keep: &sample_keep,
        any_filter,
        skip_indels,
        min_ireads,
        gap_frac,
        hp_indel: args.hp_indel,
        realign: args.indel_realign,
        assemble: args.assemble,
        regions,
        targets,
        engine,
    };

    let t_engine = std::time::Instant::now();
    if parallel_eligible {
        if timing {
            eprintln!("[KIRA_BT] engine: parallel, {} chunks", n_chunks);
        }
        run_parallel(
            bams,
            n_chunks,
            &ctx,
            min_mq,
            min_bq,
            skip_indels,
            pos_filter,
            out,
        )?;
    } else {
        if timing {
            eprintln!("[KIRA_BT] engine: sequential");
        }
        let baq_off = args
            .config
            .as_deref()
            .map(PresetConfig::parse)
            .transpose()?
            .and_then(|p| p.no_baq)
            .unwrap_or(args.no_baq);
        let mut hook: Option<Box<SiteHook<'_>>> = match (args.bcftools_layout() && !baq_off, fasta)
        {
            (true, Some(fa)) => Some(bcftools_realn_hook(
                fa,
                &ref_names,
                sample_keep.clone(),
                args.max_read_len,
                args.redo_baq,
                args.nm_weight,
                ctx.regions,
                ctx.targets,
            )),
            _ => None,
        };
        run_sequential(
            bams,
            read_source,
            &ctx,
            min_mq,
            min_bq,
            skip_indels,
            pos_filter.as_ref(),
            hook.as_deref_mut(),
            &mut gvcf_blocker,
            out,
        )?;
    }
    if timing {
        let (calls, hits) = crate::bam::reader::baq_cache_stats();
        eprintln!(
            "[KIRA_BT] BAQ: {} reads evaluated, {} served from the cache",
            calls, hits
        );
        eprintln!(
            "[KIRA_BT] engine done in {:.1}s",
            t_engine.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_vcf_header<W: Write>(
    out: &mut W,
    annotate: &AnnotateSpec,
    ref_names: &[String],
    ref_lengths: &[u64],
    samples: &[String],
    sample_keep: &[bool],
    any_filter: bool,
    assemble: bool,
) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    writeln!(out, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(out, "##source=kira_bt_mpileup")?;
    writeln!(
        out,
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Raw read depth\">"
    )?;
    writeln!(
        out,
        "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mean MAPQ at site\">"
    )?;
    writeln!(
        out,
        "##INFO=<ID=INDEL,Number=0,Type=Flag,Description=\"Indicates that the variant is an INDEL.\">"
    )?;
    if assemble {
        writeln!(
            out,
            "##INFO=<ID=ASSEMBLED,Number=0,Type=Flag,Description=\"Indel recovered by local assembly\">"
        )?;
    }
    if annotate.info_qs {
        writeln!(
            out,
            "##INFO=<ID=QS,Number=R,Type=Float,Description=\"Normalized allele quality sums\">"
        )?;
    }
    if annotate.info_ad {
        writeln!(
            out,
            "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Total allelic depths (high-quality bases)\">"
        )?;
    }
    if annotate.info_adf {
        writeln!(
            out,
            "##INFO=<ID=ADF,Number=R,Type=Integer,Description=\"Total allelic depths on the forward strand (high-quality bases)\">"
        )?;
    }
    if annotate.info_adr {
        writeln!(
            out,
            "##INFO=<ID=ADR,Number=R,Type=Integer,Description=\"Total allelic depths on the reverse strand (high-quality bases)\">"
        )?;
    }
    if annotate.info_scr {
        writeln!(
            out,
            "##INFO=<ID=SCR,Number=1,Type=Integer,Description=\"Number of soft-clipped reads (at high-quality bases)\">"
        )?;
    }
    if annotate.info_dp4 {
        writeln!(
            out,
            "##INFO=<ID=DP4,Number=4,Type=Integer,Description=\"Number of high-quality ref-forward, ref-reverse, alt-forward and alt-reverse bases\">"
        )?;
    }
    writeln!(
        out,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )?;
    if annotate.fmt_pl {
        writeln!(
            out,
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"List of Phred-scaled genotype likelihoods\">"
        )?;
    }
    if annotate.fmt_dp {
        writeln!(
            out,
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Number of high-quality bases\">"
        )?;
    }
    if annotate.fmt_ad {
        writeln!(
            out,
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (high-quality bases)\">"
        )?;
    }
    if annotate.fmt_adf {
        writeln!(
            out,
            "##FORMAT=<ID=ADF,Number=R,Type=Integer,Description=\"Allelic depths on the forward strand (high-quality bases)\">"
        )?;
    }
    if annotate.fmt_adr {
        writeln!(
            out,
            "##FORMAT=<ID=ADR,Number=R,Type=Integer,Description=\"Allelic depths on the reverse strand (high-quality bases)\">"
        )?;
    }
    if annotate.fmt_dv {
        writeln!(
            out,
            "##FORMAT=<ID=DV,Number=1,Type=Integer,Description=\"Number of high-quality non-reference bases\">"
        )?;
    }
    if annotate.fmt_dp4 {
        writeln!(
            out,
            "##FORMAT=<ID=DP4,Number=4,Type=Integer,Description=\"Number of high-quality ref-forward, ref-reverse, alt-forward and alt-reverse bases\">"
        )?;
    }
    if annotate.fmt_qs {
        writeln!(
            out,
            "##FORMAT=<ID=QS,Number=R,Type=Integer,Description=\"Quality sum per allele\">"
        )?;
    }
    if annotate.fmt_sp {
        writeln!(
            out,
            "##FORMAT=<ID=SP,Number=1,Type=Integer,Description=\"Phred-scaled strand bias P-value\">"
        )?;
    }
    if annotate.fmt_scr {
        writeln!(
            out,
            "##FORMAT=<ID=SCR,Number=1,Type=Integer,Description=\"Number of soft-clipped reads (at high-quality bases)\">"
        )?;
    }
    if annotate.fmt_gq {
        writeln!(
            out,
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">"
        )?;
    }
    for (i, rn) in ref_names.iter().enumerate() {
        match ref_lengths.get(i) {
            Some(len) if *len > 0 => writeln!(out, "##contig=<ID={},length={}>", rn, len)?,
            _ => writeln!(out, "##contig=<ID={}>", rn)?,
        }
    }
    write!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")?;
    for (i, s) in samples.iter().enumerate() {
        if !any_filter || sample_keep[i] {
            write!(out, "\t{}", s)?;
        }
    }
    writeln!(out)?;
    Ok(())
}

/// bcftools `mpileup` header: reference, contigs, then the tag lines in
/// bcftools' order.
#[allow(clippy::too_many_arguments)]
fn write_bcftools_header<W: Write>(
    out: &mut W,
    annotate: &AnnotateSpec,
    ref_names: &[String],
    ref_lengths: &[u64],
    samples: &[String],
    sample_keep: &[bool],
    any_filter: bool,
    fasta: Option<&Path>,
    gvcf: bool,
) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    writeln!(out, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    if let Some(f) = fasta {
        writeln!(out, "##reference=file://{}", f.display())?;
    }
    for (i, rn) in ref_names.iter().enumerate() {
        writeln!(
            out,
            "##contig=<ID={},length={}>",
            rn,
            ref_lengths.get(i).copied().unwrap_or(0)
        )?;
    }
    for l in bcf_layout::header_lines(annotate) {
        writeln!(out, "{l}")?;
    }
    if gvcf {
        writeln!(
            out,
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">"
        )?;
        writeln!(
            out,
            "##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum per-sample depth in this gVCF block\">"
        )?;
    }
    write!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")?;
    for (i, s) in samples.iter().enumerate() {
        if !any_filter || sample_keep[i] {
            write!(out, "\t{}", s)?;
        }
    }
    writeln!(out)?;
    Ok(())
}

struct EmitCtx<'a> {
    args: &'a MpileupArgs,
    /// Dependent-error genotype likelihoods (htslib errmod).
    em: &'a ErrorModel,
    /// `--seed`: the bcftools layout draws from one `hts_drand48` stream,
    /// the kira layout seeds one per site (see [`Drand48::for_site`]).
    seed: u64,
    rng: std::sync::Mutex<Drand48>,
    snp_bias: std::sync::Mutex<(Option<f64>, Option<f64>)>,
    /// Multiallelic caller (bcftools `call -m`) applied to every site.
    caller: &'a Caller,
    fused: Option<&'a CallStream<Vec<u8>>>,
    typed_blocks: Option<u32>,
    annotate: &'a AnnotateSpec,
    /// FORMAT column of the kira layout, built once.
    fmt_keys: String,
    fasta: Option<&'a Fasta>,
    ref_names: &'a [String],
    sample_keep: &'a [bool],
    any_filter: bool,
    skip_indels: bool,
    min_ireads: u32,
    gap_frac: f64,
    /// `--hp-indel`: homopolymer/STR-aware stringency and quality for short indels.
    hp_indel: bool,
    realign: IndelRealignment,
    /// `--assemble`: local indel recovery in active regions.
    assemble: bool,
    /// Requested regions: only sites inside them are emitted.
    regions: Option<&'a RegionSet>,
    /// `-t/-T` targets (bcftools layout), a second position filter.
    targets: Option<&'a RegionSet>,
    /// The pileup pass' filters, for the bcftools layout's quality rules.
    engine: EngineOpts,
}

/// The caller shared by every site: θ from `--prior`, Watterson-scaled over
/// the samples in the output.
fn site_caller(args: &MpileupArgs, sample_keep: &[bool], any_filter: bool) -> Caller {
    let n = if any_filter {
        sample_keep.iter().filter(|k| **k).count()
    } else {
        sample_keep.len()
    };
    Caller::new(
        CallerOpts {
            theta: args.prior,
            indel_theta: if args.prior == 0.0 {
                0.0
            } else {
                CallerOpts::default().indel_theta
            },
            ploidy: 2,
            ..CallerOpts::default()
        },
        n.max(1),
    )
}

impl EmitCtx<'_> {
    fn in_regions(&self, chr: &str, pos1: u64) -> bool {
        let p = pos1.min(u32::MAX as u64) as u32;
        self.regions.is_none_or(|rs| rs.contains(chr, p))
            && self.targets.is_none_or(|ts| ts.contains(chr, p))
    }

    /// Samples in output order (`-s/-S` applied).
    fn kept_samples(&self, n: usize) -> Vec<usize> {
        (0..n)
            .filter(|&si| !self.any_filter || self.sample_keep.get(si).copied().unwrap_or(false))
            .collect()
    }

    fn layout(&self) -> LayoutCtx<'_> {
        LayoutCtx {
            tags: self.annotate,
            em: self.em,
            rng: &self.rng,
            delta_bq: self.engine.delta_bq,
            max_bq: self.engine.max_bq,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_sequential<W: PileupWriter>(
    bams: Vec<BamReader>,
    read_source: Option<&mut dyn ReadSource>,
    ctx: &EmitCtx,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    pos_filter: Option<&InterestingMap>,
    hook: Option<&mut SiteHook<'_>>,
    gvcf_blocker: &mut Option<GvcfBlocker>,
    out: &mut W,
) -> Result<()> {
    let mut err: Option<anyhow::Error> = None;
    let mut buf = SiteBuffer::default();
    let eo = engine_opts(ctx.args, min_mq, min_bq, skip_indels);
    let mut ordering = ctx.assemble.then(|| AssemblyOrder::new(ctx.ref_names));
    let mut emit = |site: &PileupSite, overlapping: &[LiveRead]| {
        if err.is_none()
            && let Err(e) = write_ordered_site(
                site,
                overlapping,
                ctx,
                gvcf_blocker,
                &mut buf,
                &mut ordering,
                out,
            )
        {
            err = Some(e);
        }
    };
    if let Some(source) = read_source {
        run_engine(vec![source], &eo, pos_filter, hook, &mut emit)?;
    } else {
        let records = bams.into_iter().map(|b| b.records_buf).collect();
        mpileup_engine_from_records_opts(records, &eo, pos_filter, hook, &mut emit)?;
    }
    match err {
        Some(e) => Err(e),
        None => finish_ordered_sites(gvcf_blocker.as_mut(), ordering, out),
    }
}

#[allow(clippy::too_many_arguments)]
fn run_parallel<W: PileupWriter>(
    mut bams: Vec<BamReader>,
    n_chunks: usize,
    ctx: &EmitCtx,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    pos_filter: Option<InterestingMap>,
    out: &mut W,
) -> Result<()> {
    use rayon::prelude::*;

    let records_per_sample: Vec<std::sync::Arc<Vec<LiveRead>>> = bams
        .iter_mut()
        .enumerate()
        .map(|(i, b)| {
            let mut v = std::mem::take(&mut b.records_buf);
            for lr in v.iter_mut() {
                lr.sample_idx = i;
            }
            std::sync::Arc::new(v)
        })
        .collect();

    let chunks = compute_chunks(&records_per_sample, n_chunks);
    if chunks.is_empty() {
        return Ok(());
    }

    // The skip-list normally comes from the pre-scan; build it here only when
    // BAQ was off and reference-only sites are dropped anyway.
    let pos_filter = pos_filter.or_else(|| {
        if !ctx.args.variants_only || ctx.args.emit_reference || ctx.args.observations.is_some() {
            return None;
        }
        ctx.fasta.map(|fa| {
            let t = std::time::Instant::now();
            let mut m = crate::bam::pos_filter::pre_scan(
                &records_per_sample,
                fa,
                ctx.ref_names,
                ctx.args.min_alt_reads.max(1),
            )
            .pos_filter;
            if std::env::var("KIRA_BT_TIMING").is_ok() {
                eprintln!(
                    "[KIRA_BT] late skip-list: {} in {:.1}s",
                    m.total(),
                    t.elapsed().as_secs_f64()
                );
            }
            m.freeze();
            m
        })
    });

    let mut inputs: Vec<_> = records_per_sample
        .into_iter()
        .map(|records| {
            (
                std::sync::Arc::unwrap_or_clone(records).into_iter(),
                Vec::<LiveRead>::new(),
            )
        })
        .collect();

    use indicatif::{ProgressBar, ProgressStyle};
    let pb = ProgressBar::new(chunks.len() as u64);
    pb.set_style(
        ProgressStyle::with_template(
            "[ENGINE] {bar:40.magenta/blue} {pos}/{len} chunks ({per_sec}, ETA {eta})",
        )
        .unwrap_or_else(|_| ProgressStyle::default_bar()),
    );
    let no_pb = std::env::var("KIRA_BT_NO_PROGRESS").is_ok();
    pb.set_draw_target(if no_pb {
        indicatif::ProgressDrawTarget::hidden()
    } else {
        indicatif::ProgressDrawTarget::stderr_with_hz(2)
    });

    let mut ordering = ctx.assemble.then(|| AssemblyOrder::new(ctx.ref_names));
    for batch in chunks.chunks(rayon::current_num_threads().max(1)) {
        let jobs = batch
            .iter()
            .map(|chunk| {
                let per_sample = inputs
                    .iter_mut()
                    .map(|(input, carry)| {
                        let mut reads = std::mem::take(carry);
                        let count = input.as_slice().partition_point(|lr| {
                            (lr.ref_id, lr.ref_start) < (chunk.ref_id, chunk.end)
                        });
                        reads.extend(input.by_ref().take(count));
                        carry.extend(
                            reads
                                .iter()
                                .filter(|lr| lr.ref_end_cached > chunk.end)
                                .cloned(),
                        );
                        reads
                    })
                    .collect::<Vec<_>>();
                (chunk, per_sample)
            })
            .collect::<Vec<_>>();
        let buffers: Vec<SiteBuffer> = jobs
            .into_par_iter()
            .map(|(chunk, per_sample)| {
                let mut buf = SiteBuffer {
                    bytes: Vec::with_capacity(1 << 20),
                    records: Vec::new(),
                };
                let mut result = Ok(());
                mpileup_engine_from_records_opts(
                    per_sample,
                    &engine_opts(ctx.args, min_mq, min_bq, skip_indels),
                    pos_filter.as_ref(),
                    None,
                    &mut |site, overlapping| {
                        if site.ref_id != chunk.ref_id {
                            return;
                        }
                        if site.pos < chunk.start || site.pos >= chunk.end {
                            return;
                        }
                        if result.is_ok() {
                            result = emit_site(site, overlapping, ctx, &mut buf);
                        }
                    },
                )?;
                result?;
                pb.inc(1);
                Ok(buf)
            })
            .collect::<Result<Vec<_>>>()?;
        for (chunk, buf) in batch.iter().zip(buffers) {
            if let Some(ordering) = ordering.as_mut() {
                ordering.output = buf.bytes;
                ordering.advance(chunk.ref_id, chunk.end, None, out)?;
            } else {
                out.write_sites(&buf.bytes, &buf.records, ctx.ref_names)?;
            }
        }
    }
    finish_ordered_sites(None, ordering, out)?;
    pb.finish_with_message("ENGINE done");
    Ok(())
}

#[derive(Clone, Copy, Debug)]
struct ChunkSpec {
    ref_id: usize,
    start: u32,
    end: u32,
}

fn compute_chunks(
    records_per_sample: &[std::sync::Arc<Vec<LiveRead>>],
    n_chunks: usize,
) -> Vec<ChunkSpec> {
    let mut per_ref: FxHashMap<usize, (u32, u32)> = FxHashMap::default();
    for sample in records_per_sample {
        for lr in sample.iter() {
            let entry = per_ref.entry(lr.ref_id).or_insert((u32::MAX, 0));
            entry.0 = entry.0.min(lr.ref_start);
            entry.1 = entry.1.max(lr.ref_end());
        }
    }
    if per_ref.is_empty() {
        return Vec::new();
    }
    let mut ref_ids: Vec<usize> = per_ref.keys().copied().collect();
    ref_ids.sort_unstable();

    let total_span: u64 = per_ref
        .values()
        .map(|(a, b)| (*b as u64).saturating_sub(*a as u64).max(1))
        .sum();
    let mut chunks: Vec<ChunkSpec> = Vec::new();
    for rid in ref_ids {
        let (lo, hi) = per_ref[&rid];
        let span = (hi as u64).saturating_sub(lo as u64).max(1);
        let share = ((span * n_chunks as u64) / total_span).clamp(1, span) as usize;
        let step = (span / share as u64).max(1);
        for i in 0..share {
            let s = lo as u64 + i as u64 * step;
            let e = if i + 1 == share { hi as u64 } else { s + step };
            chunks.push(ChunkSpec {
                ref_id: rid,
                start: s as u32,
                end: e as u32,
            });
        }
    }
    chunks
}

/// FORMAT keys in output order for the requested annotations.
#[inline]
fn push_u32(out: &mut Vec<u8>, v: u32) {
    out.extend_from_slice(v.format_into(&mut NumBuffer::new()).as_bytes());
}

fn push_u32_list(out: &mut Vec<u8>, v: &[u32]) {
    for (i, &x) in v.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        push_u32(out, x);
    }
}

/// ref-fwd, ref-rev, alt-fwd, alt-rev from per-allele counts and forward counts.
fn push_dp4(out: &mut Vec<u8>, counts: &[u32], fwd: &[u32]) {
    let rf = fwd.first().copied().unwrap_or(0);
    let rr = counts.first().copied().unwrap_or(0).saturating_sub(rf);
    let af: u32 = fwd.iter().skip(1).sum();
    let ar: u32 = counts
        .iter()
        .skip(1)
        .zip(fwd.iter().skip(1))
        .map(|(c, f)| c.saturating_sub(*f))
        .sum();
    push_u32_list(out, &[rf, rr, af, ar]);
}

fn push_gt(out: &mut Vec<u8>, alleles_kept: &[u32], gt: Option<(u32, u32)>) {
    let Some(gt) = gt else {
        out.extend_from_slice(b"./.");
        return;
    };
    let gi = alleles_kept.iter().position(|&x| x == gt.0).unwrap_or(0) as u32;
    let gj = alleles_kept.iter().position(|&x| x == gt.1).unwrap_or(0) as u32;
    push_u32(out, gi.min(gj));
    out.push(b'/');
    push_u32(out, gi.max(gj));
}

fn push_pl(out: &mut Vec<u8>, pl: &[i32]) {
    let mut b = NumBuffer::new();
    for (i, &v) in pl.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        if v == PL_MISSING {
            out.push(b'.');
        } else {
            out.extend_from_slice(v.format_into(&mut b).as_bytes());
        }
    }
}

/// One sample column of the kira layout in [`format_keys`] order, written
/// straight into the record buffer.
#[allow(clippy::too_many_arguments)]
fn push_sample_col(
    out: &mut Vec<u8>,
    annotate: &AnnotateSpec,
    alleles_kept: &[u32],
    gt: Option<(u32, u32)>,
    depth: u32,
    counts: &[u32],
    fwd: &[u32],
    quals: &[u32],
    n_softclip: u32,
    pl: &[i32],
    gq: u32,
) {
    let rev = |i: usize| counts[i].saturating_sub(fwd[i]);
    push_gt(out, alleles_kept, gt);
    if annotate.fmt_dp {
        out.push(b':');
        push_u32(out, depth);
    }
    if annotate.fmt_ad {
        out.push(b':');
        push_u32_list(out, counts);
    }
    if annotate.fmt_adf {
        out.push(b':');
        push_u32_list(out, fwd);
    }
    if annotate.fmt_adr {
        out.push(b':');
        for i in 0..counts.len() {
            if i > 0 {
                out.push(b',');
            }
            push_u32(out, rev(i));
        }
    }
    if annotate.fmt_dv {
        out.push(b':');
        push_u32(out, counts.iter().skip(1).sum());
    }
    if annotate.fmt_dp4 {
        out.push(b':');
        push_dp4(out, counts, fwd);
    }
    if annotate.fmt_qs {
        out.push(b':');
        push_u32_list(out, quals);
    }
    if annotate.fmt_sp {
        out.push(b':');
        let rf = fwd.first().copied().unwrap_or(0);
        let rr = counts.first().copied().unwrap_or(0).saturating_sub(rf);
        let alt_fwd: u32 = fwd.iter().skip(1).sum();
        let alt_rev: u32 = (1..counts.len()).map(rev).sum();
        let _ = write!(out, "{}", strand_bias_phred(rf, rr, alt_fwd, alt_rev));
    }
    if annotate.fmt_scr {
        out.push(b':');
        push_u32(out, n_softclip);
    }
    if annotate.fmt_pl {
        out.push(b':');
        push_pl(out, pl);
    }
    if annotate.fmt_gq {
        out.push(b':');
        let _ = write!(out, "{}", gq);
    }
}

/// The column of a sample without coverage.
fn push_empty_sample_col(out: &mut Vec<u8>, annotate: &AnnotateSpec, n_alleles: usize) {
    let zeros = |out: &mut Vec<u8>| {
        for i in 0..n_alleles {
            if i > 0 {
                out.push(b',');
            }
            out.push(b'0');
        }
    };
    out.extend_from_slice(b"./.");
    if annotate.fmt_dp {
        out.extend_from_slice(b":0");
    }
    if annotate.fmt_ad {
        out.push(b':');
        zeros(out);
    }
    if annotate.fmt_adf {
        out.push(b':');
        zeros(out);
    }
    if annotate.fmt_adr {
        out.push(b':');
        zeros(out);
    }
    if annotate.fmt_dv {
        out.extend_from_slice(b":0");
    }
    if annotate.fmt_dp4 {
        out.extend_from_slice(b":0,0,0,0");
    }
    if annotate.fmt_qs {
        out.push(b':');
        zeros(out);
    }
    if annotate.fmt_sp {
        out.extend_from_slice(b":0");
    }
    if annotate.fmt_scr {
        out.extend_from_slice(b":0");
    }
    if annotate.fmt_pl {
        out.extend_from_slice(b":0");
    }
    if annotate.fmt_gq {
        out.extend_from_slice(b":0");
    }
}

fn format_keys(annotate: &AnnotateSpec) -> Vec<&'static str> {
    let mut keys = vec!["GT"];
    if annotate.fmt_dp {
        keys.push("DP");
    }
    if annotate.fmt_ad {
        keys.push("AD");
    }
    if annotate.fmt_adf {
        keys.push("ADF");
    }
    if annotate.fmt_adr {
        keys.push("ADR");
    }
    if annotate.fmt_dv {
        keys.push("DV");
    }
    if annotate.fmt_dp4 {
        keys.push("DP4");
    }
    if annotate.fmt_qs {
        keys.push("QS");
    }
    if annotate.fmt_sp {
        keys.push("SP");
    }
    if annotate.fmt_scr {
        keys.push("SCR");
    }
    if annotate.fmt_pl {
        keys.push("PL");
    }
    if annotate.fmt_gq {
        keys.push("GQ");
    }
    keys
}

fn join_u32(v: &[u32]) -> String {
    v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}

/// ref-fwd, ref-rev, alt-fwd, alt-rev from per-allele counts and forward counts.
fn dp4_of(counts: &[u32], fwd: &[u32]) -> String {
    let rf = fwd.first().copied().unwrap_or(0);
    let rr = counts.first().copied().unwrap_or(0).saturating_sub(rf);
    let af: u32 = fwd.iter().skip(1).sum();
    let ar: u32 = counts
        .iter()
        .skip(1)
        .zip(fwd.iter().skip(1))
        .map(|(c, f)| c.saturating_sub(*f))
        .sum();
    format!("{rf},{rr},{af},{ar}")
}

fn append_quality_sums(info: &mut String, annotate: &AnnotateSpec, site: &CallSite, kept: &[u32]) {
    if annotate.info_qs
        && let Some(qs) = &site.qs
    {
        info.push_str(";QS=");
        for (i, &allele) in kept.iter().enumerate() {
            if i > 0 {
                info.push(',');
            }
            info.push_str(&(qs[allele as usize] as f32).to_string());
        }
    }
}

/// Site-level INFO: depth, mean MAPQ, optional allelic depths by strand and soft-clip count.
fn site_info(
    total: u32,
    mean_mq: f64,
    ad: &[u32],
    adf: &[u32],
    scr: u32,
    annotate: &AnnotateSpec,
    indel: bool,
) -> String {
    let mut info = format!("DP={};MQ={:.1}", total, mean_mq);
    if indel {
        info.push_str(";INDEL");
    }
    if annotate.info_ad {
        info.push_str(&format!(";AD={}", join_u32(ad)));
    }
    if annotate.info_adf {
        info.push_str(&format!(";ADF={}", join_u32(adf)));
    }
    if annotate.info_adr {
        let adr: Vec<u32> = ad
            .iter()
            .zip(adf.iter())
            .map(|(a, f)| a.saturating_sub(*f))
            .collect();
        info.push_str(&format!(";ADR={}", join_u32(&adr)));
    }
    if annotate.info_dp4 {
        info.push_str(&format!(";DP4={}", dp4_of(ad, adf)));
    }
    if annotate.info_scr {
        info.push_str(&format!(";SCR={}", scr));
    }
    info
}

fn emit_native_call(
    buf: &mut SiteBuffer,
    typed_block: Option<(usize, u32)>,
    caller: &CallStream<Vec<u8>>,
    cfg: &crate::call::stream::CallConfig,
    annotate: &AnnotateSpec,
    chrom: &str,
    pos: u32,
    reference: &str,
    alts: &[&str],
    evidence: CallSite,
    depth: u32,
    mean_mq: f64,
    counts: &[u32],
    forward: &[u32],
    quals: &[u32],
    clips: u32,
) -> Result<()> {
    anyhow::ensure!(
        evidence.n_samples == 1 && evidence.n_alleles == 1 + alts.len(),
        "inconsistent pileup likelihoods"
    );
    let indel = evidence.is_indel;
    let (called, ploidy) = caller.call_evidence(chrom, pos, evidence);
    let CallResult::Called {
        alleles_kept,
        qual,
        gts,
        gqs,
        gps,
        pls,
        ac,
        an,
        ..
    } = called
    else {
        return Ok(());
    };

    let out = &mut buf.bytes;
    let start = out.len();
    let genotype = gts[0];
    let is_reference = alleles_kept.len() == 1;
    let reference_ploidy =
        (is_reference && ploidy > 0 && genotype == Some((0, 0))).then_some(ploidy);
    let row = typed_block.map(|(ref_id, _)| CallRow {
        start,
        end: start,
        info_end: start,
        ref_id,
        pos,
        ref_len: reference.len(),
        base: reference.as_bytes()[0],
        is_reference,
        reference_ploidy,
        depth,
    });
    if let Some((_, threshold)) = typed_block
        && depth >= threshold
        && let Some(row) = row.as_ref().filter(|r| r.reference_ploidy.is_some())
    {
        buf.records.push(*row);
        return Ok(());
    }
    write!(out, "{chrom}\t{pos}\t.\t{reference}\t")?;
    if alleles_kept.len() == 1 {
        out.push(b'.');
    } else {
        for (i, &allele) in alleles_kept.iter().skip(1).enumerate() {
            if i > 0 {
                out.push(b',');
            }
            out.extend_from_slice(alts[allele as usize - 1].as_bytes());
        }
    }
    out.push(b'\t');
    if let Some(q) = qual {
        out.extend_from_slice(crate::util::fmt_g(f64::from(q as f32)).as_bytes());
    } else {
        out.push(b'.');
    }
    write!(out, "\t.\tDP={depth};MQ={mean_mq:.1}")?;
    if indel {
        out.extend_from_slice(b";INDEL");
    }

    let reverse = |i: usize| counts[i].saturating_sub(forward[i]);
    for (enabled, tag) in [
        (annotate.info_ad, "AD"),
        (annotate.info_adf, "ADF"),
        (annotate.info_adr, "ADR"),
    ] {
        if enabled {
            write!(out, ";{tag}=")?;
            push_kept(out, &alleles_kept, |i| match tag {
                "AD" => counts[i],
                "ADF" => forward[i],
                _ => reverse(i),
            });
        }
    }
    if annotate.info_dp4 {
        out.extend_from_slice(b";DP4=");
        push_dp4(out, counts, forward);
    }
    if annotate.info_scr {
        write!(out, ";SCR={clips}")?;
    }
    if ac.len() > 1 {
        out.extend_from_slice(b";AC=");
        push_u32_list(out, &ac[1..]);
    }
    write!(out, ";AN={an}")?;
    let info_end = out.len();
    out.extend_from_slice(b"\tGT");

    let keep_pl = !cfg.hide_pl && !pls[0].is_empty();
    let specs = [
        (annotate.fmt_dp, "DP"),
        (annotate.fmt_ad, "AD"),
        (annotate.fmt_adf, "ADF"),
        (annotate.fmt_adr, "ADR"),
        (annotate.fmt_dv, "DV"),
        (annotate.fmt_dp4, "DP4"),
        (annotate.fmt_qs, "QS"),
        (annotate.fmt_sp, "SP"),
        (annotate.fmt_scr, "SCR"),
        (keep_pl, "PL"),
        (cfg.emit_gp, "GP"),
        (cfg.emit_gq, "GQ"),
    ];
    for (_, tag) in specs.iter().filter(|(emit, _)| *emit) {
        write!(out, ":{tag}")?;
    }

    out.push(b'\t');
    for i in 0..ploidy.max(1) {
        if i > 0 {
            out.push(b'/');
        }
        let allele = genotype
            .filter(|_| ploidy > 0)
            .map(|(a, b)| if i == 0 { a } else { b });
        if let Some(index) = allele.and_then(|id| alleles_kept.iter().position(|&a| a == id)) {
            push_u32(out, index as u32);
        } else {
            out.push(b'.');
        }
    }
    for (_, tag) in specs.into_iter().filter(|(emit, _)| *emit) {
        out.push(b':');
        match tag {
            "DP" => push_u32(out, depth),
            "AD" => push_kept(out, &alleles_kept, |i| counts[i]),
            "ADF" => push_kept(out, &alleles_kept, |i| forward[i]),
            "ADR" => push_kept(out, &alleles_kept, reverse),
            "DV" => push_u32(out, counts.iter().skip(1).sum()),
            "DP4" => push_dp4(out, counts, forward),
            "QS" => push_kept(out, &alleles_kept, |i| quals[i]),
            "SP" => push_u32(
                out,
                strand_bias_phred(
                    forward[0],
                    reverse(0),
                    forward.iter().skip(1).sum(),
                    (1..counts.len()).map(reverse).sum(),
                ),
            ),
            "SCR" => push_u32(out, clips),
            "PL" => push_pl(out, &pls[0]),
            "GP" if !gps[0].is_empty() => {
                for (i, &gp) in gps[0].iter().enumerate() {
                    if i > 0 {
                        out.push(b',');
                    }
                    out.extend_from_slice(crate::util::fmt_g(f64::from(gp as f32)).as_bytes());
                }
            }
            "GQ" if !gps[0].is_empty() => push_u32(out, gqs[0]),
            "GP" | "GQ" => out.push(b'.'),
            _ => unreachable!(),
        }
    }
    out.push(b'\n');
    if let Some(mut row) = row {
        row.end = out.len();
        row.info_end = info_end;
        buf.records.push(row);
    }
    Ok(())
}

fn push_kept(out: &mut Vec<u8>, kept: &[u32], value: impl Fn(usize) -> u32) {
    for (idx, &allele) in kept.iter().enumerate() {
        if idx > 0 {
            out.push(b',');
        }
        push_u32(out, value(allele as usize));
    }
}

fn emit_candidate(
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
    site: &PileupSite,
    mut evidence: CallSite,
    reference: &str,
    alts: &[&str],
    depth: u32,
    mean_mq: f64,
    counts: &[u32],
    forward: &[u32],
    quals: &[u32],
) -> Result<()> {
    if let Some(qs) = &mut evidence.qs {
        for value in qs {
            *value = f64::from(*value as f32);
        }
    }
    let chrom = &ctx.ref_names[site.ref_id];
    let pos = site.pos + 1;
    let clips = site.per_sample[0].n_softclip;
    if let (Some(caller), PileupOutput::Call(cfg)) = (ctx.fused, &ctx.args.stage)
        && cfg.mode == CallMode::Multiallelic
    {
        return emit_native_call(
            buf,
            ctx.typed_blocks.map(|threshold| (site.ref_id, threshold)),
            caller,
            cfg,
            ctx.annotate,
            chrom,
            pos,
            reference,
            alts,
            evidence,
            depth,
            mean_mq,
            counts,
            forward,
            quals,
            clips,
        );
    }
    let out = &mut buf.bytes;
    let alt = alts.join(",");
    let info = site_info(
        depth,
        mean_mq,
        counts,
        forward,
        clips,
        ctx.annotate,
        evidence.is_indel,
    );
    let mut sample = Vec::new();
    push_sample_col(
        &mut sample,
        ctx.annotate,
        &[],
        None,
        depth,
        counts,
        forward,
        quals,
        clips,
        &evidence.pls,
        0,
    );
    if let Some(caller) = ctx.fused {
        let rec = crate::vcf::structs::VcfRecord {
            chrom: chrom.clone(),
            pos,
            id: ".".into(),
            ref_allele: reference.into(),
            alt,
            qual: ".".into(),
            filter: ".".into(),
            info,
            format: Some(ctx.fmt_keys.clone()),
            samples: vec![String::from_utf8(sample)?],
            chr_id: site.ref_id as u32,
            position: pos,
            offset: 0,
        };
        if let Some(line) = caller.call_consensus_evidence(&rec)? {
            writeln!(out, "{line}")?;
        }
    } else {
        let qs = evidence
            .qs
            .context("missing allele quality sums")?
            .iter()
            .map(|q| (*q as f32).to_string())
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            out,
            "{chrom}\t{pos}\t.\t{reference}\t{alt}\t.\t.\t{info};QS={qs}\t{}\t{}",
            ctx.fmt_keys,
            std::str::from_utf8(&sample)?
        )?;
    }
    Ok(())
}

/// Per-site emit, writing the formatted VCF line into `out` (a Vec<u8> buffer
/// in the parallel runner; a BufWriter slice in the sequential one).
fn emit_site(
    site: &PileupSite,
    overlapping_reads: &[LiveRead],
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
) -> Result<()> {
    let args = ctx.args;
    let annotate = ctx.annotate;
    let chr = ctx
        .ref_names
        .get(site.ref_id)
        .map(|s| s.as_str())
        .unwrap_or(".");
    let pos1 = site.pos as u64 + 1;
    if !ctx.in_regions(chr, pos1) {
        return Ok(());
    }
    if let Some(counts) = &args.observations {
        for sample in &site.per_sample {
            counts.observe(sample.raw_depth, sample.depth);
        }
    }
    if args.bcftools_layout() {
        emit_site_bcftools(site, overlapping_reads, ctx, chr, pos1, &mut buf.bytes);
        return Ok(());
    }
    let ref_base = ctx
        .fasta
        .and_then(|fa| fa.base(chr, pos1 as u32))
        .unwrap_or(b'N');
    if ref_base == b'N' || ref_base == b'n' {
        return Ok(());
    }
    let ref_idx = match ref_base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => return Ok(()),
    };
    let agg = site.aggregated();
    let total: u32 = agg.base_counts.iter().sum();
    if total == 0 {
        return Ok(());
    }

    let (alt_min_reads, alt_min_af) = if args.variants_only {
        (args.min_alt_reads, args.min_af)
    } else {
        (1u32, 0.0f64)
    };
    let total_f = total.max(1) as f64;
    // Candidate ALT bases as (ACGT index, count), most frequent first.
    let mut snv_alts: Vec<(usize, u32)> = Vec::new();
    for i in 0..4 {
        if i == ref_idx {
            continue;
        }
        let c = agg.base_counts[i];
        if c >= alt_min_reads && (c as f64) / total_f >= alt_min_af {
            snv_alts.push((i, c));
        }
    }
    snv_alts.sort_by_key(|a| std::cmp::Reverse(a.1));
    // Candidate alleles in REF-first order, as ACGT indices, plus the least
    // supported other base standing in for bcftools' unseen `<*>` allele:
    // it is never emitted, but weighs the reference hypothesis against
    // "anything else" so reference sites get a real QUAL.
    let mut cand: Vec<usize> = std::iter::once(ref_idx)
        .chain(snv_alts.iter().map(|a| a.0))
        .collect();
    let direct = !matches!(args.stage, PileupOutput::Standard);
    let mean_mq = (agg.mq_sum as f64) / (total as f64);
    if direct && args.variants_only && !args.emit_reference && cand.len() == 1 {
        if !ctx.skip_indels {
            emit_indels(site, &agg, chr, pos1, mean_mq, ctx, buf, overlapping_reads)?;
        }
        return Ok(());
    }
    let unseen = (0..4usize)
        .filter(|i| !cand.contains(i))
        .min_by_key(|&i| agg.base_counts[i])
        .map(|i| {
            cand.push(i);
            cand.len() - 1
        });
    if cand.len() - usize::from(unseen.is_some()) > 1
        && let Some(observations) = &args.observations
    {
        observations.candidate();
    }
    let n_cand = cand.len();
    let n_gt = n_cand * (n_cand + 1) / 2;
    let codes: Vec<u8> = cand.iter().map(|&c| c as u8).collect();
    // Per-sample PLs from the dependent-error model, then the multiallelic caller.
    let mut kept_samples: Vec<usize> = Vec::new();
    let mut pls_all: Vec<i32> = Vec::new();
    let mut bases: Vec<u16> = Vec::new();
    // INFO/QS as `bcf_call_combine` builds it: per-sample quality sums per
    // allele, normalised within the sample, summed over samples.
    let mut qs = vec![0.0f64; n_cand];
    for (si, s) in site.per_sample.iter().enumerate() {
        if ctx.any_filter && !ctx.sample_keep.get(si).copied().unwrap_or(false) {
            continue;
        }
        kept_samples.push(si);
        if s.depth == 0 {
            pls_all.extend(std::iter::repeat_n(PL_MISSING, n_gt));
            continue;
        }
        bases.clear();
        let mut qsum = [0u64; 16];
        for &(code, q) in &s.obs {
            qsum[(code & 0xf) as usize] += q as u64;
            bases.push(pack_base(q, code & 0x10 != 0, code & 0xf));
        }
        let qtotal: u64 = qsum.iter().sum();
        if qtotal > 0 {
            for (k, &c) in codes.iter().enumerate() {
                qs[k] += qsum[c as usize] as f64 / qtotal as f64;
            }
        }
        let pl = ctx.em.pls(
            &mut bases,
            &codes,
            &mut Drand48::for_site(ctx.seed, site.ref_id, site.pos, si),
        );
        pls_all.extend(pl.iter().map(|&v| v as i32));
    }
    if let Some(u) = unseen {
        qs[u] = 0.0;
    }
    let mut call_site = CallSite {
        n_samples: kept_samples.len(),
        n_alleles: n_cand,
        pls: pls_all,
        is_indel: false,
        depths: None,
        qs: Some(qs),
        unseen,
        sample_af: None,
        prior_an_ac: None,
    };
    if direct {
        let counts = cand.iter().map(|&i| agg.base_counts[i]).collect::<Vec<_>>();
        let forward = cand.iter().map(|&i| agg.fwd_counts[i]).collect::<Vec<_>>();
        let quals = cand.iter().map(|&i| agg.base_quals[i]).collect::<Vec<_>>();
        let alts = cand[1..]
            .iter()
            .enumerate()
            .map(|(idx, &i)| {
                if Some(idx + 1) == unseen {
                    "<*>"
                } else {
                    ["A", "C", "G", "T"][i]
                }
            })
            .collect::<Vec<_>>();
        emit_candidate(
            ctx,
            buf,
            site,
            call_site,
            &(ref_base as char).to_string(),
            &alts,
            total,
            mean_mq,
            &counts,
            &forward,
            &quals,
        )?;
        if !ctx.skip_indels {
            emit_indels(site, &agg, chr, pos1, mean_mq, ctx, buf, overlapping_reads)?;
        }
        return Ok(());
    }
    let CallResult::Called {
        alleles_kept,
        qual: site_qual,
        gts,
        gqs,
        pls: pls_sub,
        ..
    } = ctx.caller.call_site(&mut call_site)
    else {
        return Ok(());
    };
    let site_qual = site_qual.unwrap_or(0.0);
    let any_variant = alleles_kept.len() > 1;

    let have_indel = !ctx.skip_indels && {
        let m = if args.variants_only {
            args.min_alt_reads.max(ctx.min_ireads)
        } else {
            ctx.min_ireads
        };
        agg.ins_alleles.iter().any(|(_, c, _)| *c >= m)
            || agg.del_alleles.iter().any(|(_, c, _)| *c >= m)
    };
    let snv_emit = if any_variant {
        !args.variants_only || site_qual >= args.min_qual as f64
    } else {
        !args.variants_only || args.emit_reference
    };
    if !snv_emit && !have_indel {
        return Ok(());
    }

    let n_alleles = alleles_kept.len();
    let alt_str = if n_alleles == 1 {
        ".".to_string()
    } else {
        alleles_kept[1..]
            .iter()
            .map(|&a| (b"ACGT"[cand[a as usize]] as char).to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    let ad: Vec<u32> = alleles_kept
        .iter()
        .map(|&a| agg.base_counts[cand[a as usize]])
        .collect();
    let adf: Vec<u32> = alleles_kept
        .iter()
        .map(|&a| agg.fwd_counts[cand[a as usize]])
        .collect();
    let mut info = site_info(total, mean_mq, &ad, &adf, agg.n_softclip, annotate, false);
    append_quality_sums(&mut info, annotate, &call_site, &alleles_kept);

    if snv_emit {
        let out = &mut buf.bytes;
        let qual_str = fmt_qual(site_qual);
        let _ = write!(
            out,
            "{}\t{}\t.\t{}\t{}\t{}\t.\t{}\t{}",
            chr, pos1, ref_base as char, alt_str, qual_str, info, ctx.fmt_keys
        );
        for (k, &si) in kept_samples.iter().enumerate() {
            out.push(b'\t');
            let s = &site.per_sample[si];
            if s.depth == 0 {
                push_empty_sample_col(out, annotate, n_alleles);
                continue;
            }
            let (mut counts, mut fwd, mut quals) = ([0u32; 8], [0u32; 8], [0u32; 8]);
            let n = alleles_kept.len().min(8);
            for (i, &a) in alleles_kept.iter().take(n).enumerate() {
                let c = cand[a as usize];
                counts[i] = s.base_counts[c];
                fwd[i] = s.fwd_counts[c];
                quals[i] = s.base_quals[c];
            }
            // The caller drops PL at reference-only sites; keep the hom-ref value.
            let raw = &call_site.pls[k * n_gt..(k + 1) * n_gt];
            let pl: &[i32] = if pls_sub[k].is_empty() {
                &raw[..1.min(raw.len())]
            } else {
                &pls_sub[k]
            };
            push_sample_col(
                out,
                annotate,
                &alleles_kept,
                gts[k],
                s.depth,
                &counts[..n],
                &fwd[..n],
                &quals[..n],
                s.n_softclip,
                pl,
                gqs[k],
            );
        }
        out.push(b'\n');
    }

    if !ctx.skip_indels {
        emit_indels(site, &agg, chr, pos1, mean_mq, ctx, buf, overlapping_reads)?;
    }

    if ctx.assemble && !ctx.skip_indels && !have_indel {
        let out = &mut buf.bytes;
        let cfg = asm_cfg();
        let nonref = total.saturating_sub(agg.base_counts[ref_idx]);
        if nonref >= cfg.nonref
            && let Some(fa) = ctx.fasta
        {
            let w_lo = site.pos.saturating_sub(cfg.up);
            if let Some(refw) = fa.slice_bytes(chr, w_lo + 1, cfg.len) {
                let calls =
                    crate::call::assembly::assemble_window(overlapping_reads, w_lo, refw, &cfg.asm);
                if calls.is_empty() {
                    if let Some(call) = crate::call::haplotype::assemble_indel(
                        overlapping_reads,
                        w_lo,
                        refw,
                        cfg.min_sup,
                        cfg.max_mm,
                    ) {
                        emit_assembled(call, site, chr, ctx, out, annotate);
                    }
                } else {
                    for call in calls {
                        emit_assembled(call, site, chr, ctx, out, annotate);
                    }
                }
            }
        }
    }
    Ok(())
}

fn emit_site_bcftools(
    site: &PileupSite,
    reads: &[LiveRead],
    ctx: &EmitCtx,
    chr: &str,
    pos1: u64,
    out: &mut Vec<u8>,
) {
    let kept = ctx.kept_samples(site.per_sample.len());
    if !reads.iter().any(|r| kept.contains(&r.sample_idx)) {
        return;
    }
    let ref_base = ctx
        .fasta
        .and_then(|fa| fa.base(chr, pos1 as u32))
        .unwrap_or(b'N');
    let lctx = ctx.layout();
    if let Some(value) =
        bcf_layout::render_snp_with_bias(site, reads, &kept, ref_base, (chr, pos1), &lctx, out)
    {
        *ctx.snp_bias.lock().unwrap() = value;
    }
    let inherited = *ctx.snp_bias.lock().unwrap();
    if ctx.skip_indels || matches!(ref_base, b'N' | b'n') {
        return;
    }
    let count = reads
        .iter()
        .filter(|read| kept.contains(&read.sample_idx))
        .count();
    if count >= ctx.args.max_idepth.unwrap_or(250) as usize * kept.len() {
        return;
    }
    let Some(reference) = ctx.fasta.and_then(|fasta| fasta.contig(chr)) else {
        return;
    };
    let options = crate::bam::indel::IndelOptions {
        min_support: ctx.min_ireads as usize,
        min_fraction: ctx.gap_frac,
        per_sample: ctx.args.per_sample_mf,
        window: ctx.args.indel_size.max(20) as usize,
        open_quality: ctx.args.open_prob_dup.unwrap_or(40) as i32,
        extension_quality: ctx.args.ext_prob as i32,
        tandem_quality: ctx.args.tandem_qual as i32,
        bias: ctx.args.indel_bias.map_or(1.0, |value| 1.0 / value),
        minimum_quality: ctx.engine.min_bq as i32,
        ambiguous: match ctx.args.ambig_reads.as_deref() {
            Some("incAD") => 1,
            Some("incAD0") => 2,
            _ => 0,
        },
    };
    if let Some(prepared) =
        crate::bam::indel::prepare(reads, &kept, pos1 as usize - 1, reference, &options)
    {
        bcf_layout::render_indel_model(
            reads,
            &kept,
            (chr, pos1, reference),
            &prepared,
            &lctx,
            inherited,
            out,
        );
    }
}

/// Realignment flank (bp each side of the anchor).
const REALIGN_WINDOW: u32 = 20;
/// A read supports the indel when the alt haplotype is this many nats more
/// likely than the reference window (one decade).
const REALIGN_MARGIN: f64 = 2.3;

/// Reads whose window fits `halt` at least [`REALIGN_MARGIN`] better than `href`.
fn glocal_support(reads: &[LiveRead], lo: u32, hi: u32, href: &[u8], halt: &[u8]) -> u32 {
    let mut genuine = 0u32;
    for lr in reads {
        let Some((bases, quals)) = lr.query_window_qual(lo, hi) else {
            continue;
        };
        if bases.is_empty() {
            continue;
        }
        let ll_ref = crate::call::pairhmm::read_vs_hap_loglik(&bases, &quals, href);
        let ll_alt = crate::call::pairhmm::read_vs_hap_loglik(&bases, &quals, halt);
        if ll_alt - ll_ref >= REALIGN_MARGIN {
            genuine += 1;
        }
    }
    genuine
}

/// Count reads whose window realigns better to ref+ins than ref; `u32::MAX` if realignment impossible.
fn realign_ins_support(reads: &[LiveRead], chr: &str, pos1: u64, ins: &[u8], ctx: &EmitCtx) -> u32 {
    let w = REALIGN_WINDOW;
    let Some(fa) = ctx.fasta else { return u32::MAX };
    let Some(anchor0) = (pos1 as u32).checked_sub(1) else {
        return u32::MAX;
    };
    let lo = anchor0.saturating_sub(w);
    let hi = anchor0 + 1 + w; // [lo, hi) reference window, 0-based
    let wlen = (hi - lo) as usize;
    let Some(refbytes) = fa.slice_bytes(chr, lo + 1, wlen) else {
        return u32::MAX;
    };
    if refbytes.len() < wlen {
        return u32::MAX;
    }
    let anchor_off = (anchor0 + 1 - lo) as usize; // index just past the anchor base
    if anchor_off > wlen {
        return u32::MAX;
    }
    let href: &[u8] = &refbytes[..wlen];
    let mut halt: Vec<u8> = Vec::with_capacity(wlen + ins.len());
    halt.extend_from_slice(&refbytes[..anchor_off]);
    halt.extend_from_slice(ins);
    halt.extend_from_slice(&refbytes[anchor_off..wlen]);
    glocal_support(reads, lo, hi, href, &halt)
}

/// Count reads whose window realigns better to ref-with-deletion than ref; `u32::MAX` if impossible.
fn realign_del_support(
    reads: &[LiveRead],
    chr: &str,
    pos1: u64,
    del_len: u32,
    ctx: &EmitCtx,
) -> u32 {
    let w = REALIGN_WINDOW;
    let Some(fa) = ctx.fasta else { return u32::MAX };
    let Some(anchor0) = (pos1 as u32).checked_sub(1) else {
        return u32::MAX;
    };
    let lo = anchor0.saturating_sub(w);
    let Some(reference) = fa.contig(chr) else {
        return u32::MAX;
    };
    let start = anchor0 as usize + 1;
    let end = start + del_len as usize;
    if end > reference.len() {
        return u32::MAX;
    }
    let shift = indels::deletion_shift(reference, start, del_len as usize);
    let ext_hi = (end + shift + w as usize).min(reference.len()) as u32;
    let href = &reference[lo as usize..ext_hi as usize];
    let mut halt = Vec::with_capacity(href.len() - del_len as usize);
    halt.extend_from_slice(&reference[lo as usize..start]);
    halt.extend_from_slice(&reference[end..ext_hi as usize]);
    glocal_support(reads, lo, ext_hi, href, &halt)
}

#[path = "mpileup_indels.rs"]
mod indels;
use indels::emit_indels;

/// The repeat context of an indel anchored at `pos1`: `seq` is the inserted
/// or deleted sequence, taken with up to 64 reference bases on each side.
fn str_context_at(
    fa: Option<&Fasta>,
    chr: &str,
    pos1: u64,
    seq: &[u8],
    is_ins: bool,
) -> Option<crate::bam::str_model::StrContext> {
    let fa = fa?;
    let left_start = (pos1 as u32).saturating_sub(63).max(1);
    let left = fa.slice_bytes(chr, left_start, (pos1 as u32 - left_start + 1) as usize)?;
    let right = fa.slice_bytes(chr, pos1 as u32 + 1, 64).unwrap_or(&[]);
    Some(crate::bam::str_model::str_context(seq, left, right, is_ins))
}

struct AsmCfg {
    up: u32,
    len: usize,
    nonref: u32,
    min_sup: u32,
    max_mm: u32,
    /// Graph assembler: k-mer sizes (`KIRA_ASM_K`, comma list), reads per
    /// non-reference edge (`KIRA_ASM_KMER`), haplotypes kept (`KIRA_ASM_HAPS`).
    asm: crate::call::assembly::AsmParams,
}
/// Assembler window/gate, env-tunable. The mismatch-modeled indel's anchor sits
/// UPSTREAM of the non-ref trigger, so `up` must reach back far enough to cover it.
fn asm_cfg() -> &'static AsmCfg {
    static C: std::sync::OnceLock<AsmCfg> = std::sync::OnceLock::new();
    C.get_or_init(|| {
        let g = |k: &str, d: u32| {
            std::env::var(k)
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(d)
        };
        let min_sup = g("KIRA_ASM_SUP", 3);
        let mut asm = crate::call::assembly::AsmParams {
            min_support: min_sup,
            ..Default::default()
        };
        if let Ok(v) = std::env::var("KIRA_ASM_K") {
            let ks: Vec<usize> = v.split(',').filter_map(|t| t.trim().parse().ok()).collect();
            if !ks.is_empty() {
                asm.ks = ks;
            }
        }
        asm.min_kmer = g("KIRA_ASM_KMER", asm.min_kmer);
        asm.max_haps = g("KIRA_ASM_HAPS", asm.max_haps as u32) as usize;
        AsmCfg {
            up: g("KIRA_ASM_UP", 6),
            len: g("KIRA_ASM_LEN", 57) as usize,
            nonref: g("KIRA_ASM_NONREF", 3),
            min_sup,
            max_mm: g("KIRA_ASM_MM", 3),
            asm,
        }
    })
}

/// Emit an assembled indel: per-sample PLs come from the call's read-vs-
/// haplotype pair-HMM likelihoods, the site from the multiallelic caller.
fn emit_assembled(
    call: crate::call::haplotype::AssembledCall,
    site: &PileupSite,
    chr: &str,
    ctx: &EmitCtx,
    out: &mut Vec<u8>,
    annotate: &AnnotateSpec,
) {
    let args = ctx.args;
    if !ctx.in_regions(chr, call.pos1) {
        return;
    }
    let hs = haplotype_pls(site.per_sample.len(), &call);
    let mut kept_samples: Vec<usize> = Vec::new();
    let mut pls_all: Vec<i32> = Vec::new();
    let mut qs = [0.0f64; 2];
    for si in 0..site.per_sample.len() {
        if ctx.any_filter && !ctx.sample_keep.get(si).copied().unwrap_or(false) {
            continue;
        }
        kept_samples.push(si);
        let h = hs[si];
        let depth = h.n_ref + h.n_alt;
        if depth == 0 {
            pls_all.extend([PL_MISSING; 3]);
        } else {
            pls_all.extend(h.pl.iter().map(|&v| v as i32));
            qs[0] += h.n_ref as f64 / depth as f64;
            qs[1] += h.n_alt as f64 / depth as f64;
        }
    }
    let mut call_site = CallSite {
        n_samples: kept_samples.len(),
        n_alleles: 2,
        pls: pls_all,
        is_indel: true,
        depths: None,
        qs: Some(qs.to_vec()),
        unseen: None,
        sample_af: None,
        prior_an_ac: None,
    };
    let CallResult::Called {
        alleles_kept,
        qual,
        gts,
        gqs,
        pls: pls_sub,
        ..
    } = ctx.caller.call_site(&mut call_site)
    else {
        return;
    };
    let qual = qual.unwrap_or(0.0);
    // Assembly only reports variant calls.
    if alleles_kept.len() < 2 || (args.variants_only && qual < args.min_qual as f64) {
        return;
    }
    let ref_c = call.total.saturating_sub(call.support);
    let alt_c = call.support;
    let mut info = format!("DP={};INDEL;ASSEMBLED", call.total);
    append_quality_sums(&mut info, annotate, &call_site, &alleles_kept);
    if annotate.info_ad {
        info.push_str(&format!(";AD={},{}", ref_c, alt_c));
    }
    let qual_str = fmt_qual(qual);
    let _ = write!(
        out,
        "{}\t{}\t.\t{}\t{}\t{}\t.\t{}\t{}",
        chr, call.pos1, call.ref_str, call.alt_str, qual_str, info, ctx.fmt_keys
    );
    for (k, &si) in kept_samples.iter().enumerate() {
        out.push(b'\t');
        let h = hs[si];
        let depth = h.n_ref + h.n_alt;
        if depth == 0 {
            push_empty_sample_col(out, annotate, 2);
            continue;
        }
        // Strand counts are not tracked per haplotype; ADF/ADR/DP4/SP read as 0.
        let counts = [h.n_ref, h.n_alt];
        let fwd = [0u32, 0u32];
        let quals = [h.n_ref * 30, h.n_alt * 30];
        push_sample_col(
            out,
            annotate,
            &alleles_kept,
            gts[k],
            depth,
            &counts,
            &fwd,
            &quals,
            0,
            &pls_sub[k],
            gqs[k],
        );
    }
    out.push(b'\n');
}

/// Wrapper for the sequential path when gvcf blocking is active. Returns false
/// when the site was emitted as a gVCF ref-block (caller should not append the
/// SNV record).
fn emit_site_or_gvcf<W: Write>(
    site: &PileupSite,
    overlapping_reads: &[LiveRead],
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
    gvcf: Option<&mut GvcfBlocker>,
    direct_out: &mut W,
) -> Result<bool> {
    let chr = ctx
        .ref_names
        .get(site.ref_id)
        .map(|s| s.as_str())
        .unwrap_or(".");
    let pos1 = site.pos as u64 + 1;
    if !ctx.in_regions(chr, pos1) {
        return Ok(false);
    }
    let ref_base = ctx
        .fasta
        .and_then(|fa| fa.base(chr, pos1 as u32))
        .unwrap_or(b'N');
    if ref_base == b'N' {
        return Ok(false);
    }
    let agg = site.aggregated();
    let total: u32 = agg.base_counts.iter().sum();
    if total == 0 {
        return Ok(false);
    }
    // For gVCF, branch on whether any alts were observed at all.
    let any_nonref = (0..4)
        .filter(|&i| {
            let rb = match ref_base {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            i != rb && agg.base_counts[i] > 0
        })
        .count()
        > 0;
    if let Some(g) = gvcf {
        if !any_nonref {
            g.add_ref_site(
                chr,
                pos1,
                &(ref_base as char).to_string(),
                total,
                0.0,
                direct_out,
            )?;
            return Ok(false);
        }
        g.flush(direct_out)?;
    }
    emit_site(site, overlapping_reads, ctx, buf)?;
    Ok(true)
}

/// `--hp-indel`: in tracts where the STR error model expects slippage, an
/// indel needs more reads and a higher fraction of them.
fn indel_repeat_stringency(
    fa: Option<&Fasta>,
    chr: &str,
    pos1: u64,
    seq: &[u8],
    is_ins: bool,
    base_min: u32,
    base_af: f64,
) -> (u32, f64) {
    match str_context_at(fa, chr, pos1, seq, is_ins) {
        Some(c) if crate::bam::str_model::error_prone(&c) => (base_min.max(4), base_af + 0.12),
        _ => (base_min, base_af),
    }
}
