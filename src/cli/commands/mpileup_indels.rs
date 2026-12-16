use super::*;
use crate::call::haplotype::{Indel, apply_indel};
use crate::call::math::{gt_index, n_genotypes};
use crate::call::pairhmm::HaplotypeScorer;

struct Evidence {
    ad: Vec<u32>,
    adf: Vec<u32>,
    qs: Vec<u32>,
}

impl Evidence {
    fn new(n: usize) -> Self {
        Self {
            ad: vec![0; n],
            adf: vec![0; n],
            qs: vec![0; n],
        }
    }

    fn subset(&self, kept: &[u32]) -> Self {
        let select = |v: &[u32]| kept.iter().map(|&i| v[i as usize]).collect();
        Self {
            ad: select(&self.ad),
            adf: select(&self.adf),
            qs: select(&self.qs),
        }
    }
}

fn accumulate(row: &mut [f64], quality: u8, log_likelihoods: &mut [f64], qs: &mut [u32]) {
    let best = row
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    let max = row[best];
    let error = 10f64.powf(-f64::from(quality) / 10.);
    for value in row.iter_mut() {
        *value = (1. - error) * (*value - max).exp() + error;
    }
    let second = row
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != best)
        .map(|(_, &p)| p)
        .fold(0., f64::max);
    qs[best] += (-10. * second.log10()).round() as u32;
    for (j, &p) in row.iter().enumerate() {
        for (i, &q) in row[..=j].iter().enumerate() {
            log_likelihoods[gt_index(i, j)] += ((p + q) * 0.5).ln();
        }
    }
}

fn adjacent_substitution(
    site: &PileupSite,
    reads: &[LiveRead],
    next: u32,
    reference: u8,
    minimum: u8,
) -> Option<u8> {
    let mut alternate = None;
    let mut support = 0;
    for &index in &site.per_sample.first()?.indel_sources {
        let read = &reads[index];
        let deletion = matches!(read.indel_after_cursor(site.pos), Some(IndelEvent::Del(_)));
        let Some((i, j)) = read.query_span(next, next.checked_add(1)?) else {
            if deletion {
                return None;
            }
            continue;
        };
        if j != i + 1 {
            return None;
        }
        let base = read.seq()[i].to_ascii_uppercase();
        if !deletion {
            if base != reference {
                return None;
            }
            continue;
        }
        let quality = read.qual()[i];
        if quality >= minimum
            || base == reference
            || !b"ACGT".contains(&base)
            || alternate.is_some_and(|old| old != base)
        {
            return None;
        }
        let original = quality.saturating_add(*read.baq_delta.as_ref()?.get(i)?);
        if original < minimum {
            return None;
        }
        alternate = Some(base);
        support += 1;
    }
    alternate.filter(|_| support >= 2)
}

pub(super) fn deletion_shift(reference: &[u8], start: usize, len: usize) -> usize {
    const MAX_SHIFT: usize = 256;
    let shift = reference[start..]
        .iter()
        .zip(&reference[start + len..])
        .take(MAX_SHIFT + 1)
        .take_while(|(a, b)| a == b && **a != b'N')
        .count();
    if (REALIGN_WINDOW as usize..=MAX_SHIFT).contains(&shift) {
        shift
    } else {
        0
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn emit_indels(
    site: &PileupSite,
    agg: &crate::bam::SampleSiteCounts,
    chr: &str,
    pos1: u64,
    mean_mq: f64,
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
    overlapping_reads: &[LiveRead],
) -> Result<()> {
    let args = ctx.args;
    let annotate = ctx.annotate;
    let (ind_min, ind_af) = if args.variants_only {
        (
            args.min_alt_reads.max(ctx.min_ireads),
            args.min_af.max(ctx.gap_frac),
        )
    } else {
        (ctx.min_ireads, ctx.gap_frac)
    };
    let total = agg.indel_depth;
    let denom = total.max(1) as f64;

    if agg.ins_alleles.is_empty() && agg.del_alleles.is_empty() {
        return Ok(());
    }
    let Some(reference) = ctx.fasta.and_then(|fa| fa.contig(chr)) else {
        return Ok(());
    };
    let anchor = site.pos as usize;
    let lo = site.pos.saturating_sub(REALIGN_WINDOW) as usize;
    let ref_off = anchor + 1 - lo;
    let mut candidates = Vec::new();
    let insertions = agg
        .ins_alleles
        .iter()
        .map(|(s, c, _)| (true, s.as_bytes(), *c));
    let deletions = agg.del_alleles.iter().filter_map(|&(len, c, _)| {
        let deleted = reference.get(anchor + 1..anchor + 1 + len as usize)?;
        (!deleted.contains(&b'N')).then_some((false, deleted, c))
    });
    for (is_ins, seq, count) in insertions.chain(deletions) {
        let (min, af) = if ctx.hp_indel {
            indel_repeat_stringency(ctx.fasta, chr, pos1, seq, is_ins, ind_min, ind_af)
        } else {
            (ind_min, ind_af)
        };
        let passes = |c: u32| c >= min && f64::from(c) / denom >= af;
        if !passes(count) {
            continue;
        }
        if ctx.realign.confirms(is_ins) {
            let support = if is_ins {
                realign_ins_support(overlapping_reads, chr, pos1, seq, ctx)
            } else {
                realign_del_support(overlapping_reads, chr, pos1, seq.len() as u32, ctx)
            };
            if !passes(support) {
                continue;
            }
        }
        let cap = if ctx.hp_indel {
            str_context_at(ctx.fasta, chr, pos1, seq, is_ins)
                .map(|c| crate::bam::str_model::indel_quality(&c))
                .unwrap_or(60)
        } else {
            60
        };
        candidates.push((
            count,
            Indel {
                is_ins,
                ref_off,
                len: seq.len(),
                bases: if is_ins { seq.to_vec() } else { Vec::new() },
            },
            cap,
        ));
    }
    if candidates.is_empty() {
        return Ok(());
    }
    candidates.sort_by(|(a, x, _), (b, y, _)| {
        b.cmp(a).then(x.bases.cmp(&y.bases)).then(x.len.cmp(&y.len))
    });
    if candidates.len() > 31 {
        bail!("More than 31 supported indels at {chr}:{pos1}");
    }
    let deletion = candidates
        .iter()
        .filter(|(_, a, _)| !a.is_ins)
        .map(|(_, a, _)| a.len)
        .max()
        .unwrap_or(0);
    let next = anchor + 1 + deletion;
    let compound = if candidates.len() == 1
        && deletion > 0
        && next < reference.len()
        && site.per_sample.len() == 1
        && args.stage.direct()
        && args.nm_weight == crate::bam::baq::NmWeight::OFF
        && agg.del_alleles.len() == 1
        && agg.ins_alleles.is_empty()
    {
        adjacent_substitution(
            site,
            overlapping_reads,
            next as u32,
            reference[next],
            ctx.engine.min_bq,
        )
    } else {
        None
    };
    let n = candidates.len() + 1 + usize::from(compound.is_some());
    let end = next + usize::from(compound.is_some());
    let shift = if deletion > 0 && candidates.len() == 1 && compound.is_none() {
        deletion_shift(reference, anchor + 1, deletion)
    } else {
        0
    };
    let hi = (end + shift + REALIGN_WINDOW as usize).min(reference.len());
    let window = &reference[lo..hi];
    let ref_str = std::str::from_utf8(&reference[anchor..end])?;
    let mut haps = vec![window.to_vec()];
    let mut alts = Vec::new();
    for (_, event, _) in &candidates {
        let hap = apply_indel(window, event);
        alts.push(String::from_utf8(
            hap[anchor - lo..hap.len() - (hi - end)].to_vec(),
        )?);
        haps.push(hap);
    }
    if let Some(base) = compound {
        let mut hap = haps[1].clone();
        hap[ref_off] = base;
        alts.push(String::from_utf8(vec![reference[anchor], base])?);
        haps.push(hap);
    }
    let mut scorer = HaplotypeScorer::new(&haps);
    let mut qualities = Vec::new();
    let mut row = Vec::with_capacity(n);
    let ng = n_genotypes(n);
    let haploid = match &args.stage {
        PileupOutput::Evidence(cfg) => {
            cfg.ploidy_regions
                .iter()
                .find(|region| {
                    (region.chrom == "*" || region.chrom == chr)
                        && u64::from(region.beg) <= pos1
                        && pos1 <= u64::from(region.end)
                })
                .map_or(cfg.ploidy, |region| region.ploidy)
                == 1
        }
        PileupOutput::Call(_) => ctx
            .fused
            .is_some_and(|caller| caller.first_ploidy_at(chr, pos1 as u32) == 1),
        PileupOutput::Standard | PileupOutput::Solid | PileupOutput::Legacy(_) => false,
    };
    let mut likelihoods = vec![0.; ng];
    let kept = ctx.kept_samples(site.per_sample.len());
    let mut samples = Vec::new();
    let mut all = Evidence::new(n);
    let mut qs = vec![0.; n];
    let mut pls = Vec::with_capacity(kept.len() * ng);
    for &si in &kept {
        let mut sample = Evidence::new(n);
        likelihoods.fill(0.);
        for &index in &site.per_sample[si].indel_sources {
            let read = &overlapping_reads[index];
            if shift > 0 && read.ref_end() as usize <= end + shift {
                continue;
            }
            let allele = match read.indel_after_cursor(site.pos) {
                None => 0,
                Some(event) => {
                    let Some(index) = candidates.iter().position(|(_, a, _)| match event {
                        IndelEvent::Ins(seq) => a.is_ins && a.bases.eq_ignore_ascii_case(seq),
                        IndelEvent::Del(len) => !a.is_ins && a.len == len as usize,
                    }) else {
                        continue;
                    };
                    index + 1
                }
            };
            let Some((a, b)) =
                read.query_span(read.ref_start.max(lo as u32), read.ref_end().min(hi as u32))
            else {
                continue;
            };
            let mut qual = &read.qual()[a..b];
            let mut observed = allele;
            if allele == 1
                && let Some(base) = compound
            {
                let (i, _) = read
                    .query_span(next as u32, end as u32)
                    .context("missing compound allele observation")?;
                anyhow::ensure!(
                    (a..b).contains(&i) && read.seq()[i].to_ascii_uppercase() == base,
                    "compound allele outside haplotype window"
                );
                qualities.clear();
                qualities.extend_from_slice(qual);
                qualities[i - a] =
                    qual[i - a].saturating_add(read.baq_delta.as_ref().map_or(0, |delta| delta[i]));
                qual = &qualities;
                observed = 2;
            }
            scorer.score_into(&read.seq()[a..b], qual, &mut row);
            if !row.iter().any(|x| x.is_finite()) {
                continue;
            }
            let cap = if allele == 0 {
                60
            } else {
                candidates[allele - 1].2
            };
            accumulate(
                &mut row,
                read.mapq.min(cap),
                &mut likelihoods,
                &mut sample.qs,
            );
            sample.ad[observed] += 1;
            sample.adf[observed] += u32::from(!read.is_reverse());
        }
        let weight = sample.qs.iter().sum::<u32>().max(1) as f64;
        for (i, q) in qs.iter_mut().enumerate() {
            *q += f64::from(sample.qs[i]) / weight;
            all.ad[i] += sample.ad[i];
            all.adf[i] += sample.adf[i];
            all.qs[i] += sample.qs[i];
        }
        if sample.ad.iter().all(|&v| v == 0) {
            pls.resize(pls.len() + ng, PL_MISSING);
        } else {
            if haploid {
                for j in 1..n {
                    for i in 0..j {
                        likelihoods[gt_index(i, j)] = f64::NEG_INFINITY;
                    }
                }
            }
            let best = likelihoods
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            pls.extend(likelihoods.iter().map(|&ll| {
                ((best - ll) * 10. / std::f64::consts::LN_10)
                    .round()
                    .min(255.) as i32
            }));
        }
        samples.push(sample);
    }
    let total = all.ad.iter().sum();
    if total == 0 {
        return Ok(());
    }
    let mut call_site = CallSite::new(kept.len(), n, pls);
    call_site.is_indel = true;
    call_site.qs = Some(qs);
    if let Some(observations) = &args.observations {
        observations.candidate();
    }
    if args.stage.direct() {
        return emit_candidate(
            ctx,
            buf,
            site,
            call_site,
            ref_str,
            &alts.iter().map(String::as_str).collect::<Vec<_>>(),
            total,
            mean_mq,
            &all.ad,
            &all.adf,
            &all.qs,
        );
    }
    let CallResult::Called {
        mut alleles_kept,
        qual,
        gts,
        gqs,
        pls,
        ..
    } = ctx.caller.call_site(&mut call_site)
    else {
        return Ok(());
    };
    let qual = qual.unwrap_or(0.);
    if args.variants_only && (alleles_kept.len() < 2 || qual < args.min_qual as f64) {
        return Ok(());
    }
    if alleles_kept.len() == 1 {
        alleles_kept = (0..n as u32).collect();
    }
    if args.stage.preselected() {
        let alleles = std::iter::once(ref_str)
            .chain(
                alleles_kept
                    .iter()
                    .skip(1)
                    .map(|&i| alts[i as usize - 1].as_str()),
            )
            .collect::<Vec<_>>();
        let selected = all.subset(&alleles_kept);
        let pl = if pls[0].is_empty() {
            &call_site.pls[..ng]
        } else {
            &pls[0]
        };
        return emit_preselected(
            ctx,
            buf,
            site,
            &alleles,
            &call_site,
            &alleles_kept,
            qual,
            gts[0],
            gqs[0],
            pl,
            SiteEvidence {
                site_depth: total,
                depth: samples[0].ad.iter().sum(),
                mean_mq,
                counts: &selected.ad,
                forward: &selected.adf,
                quals: &selected.qs,
                clips: agg.n_softclip,
            },
        );
    }
    let out = &mut buf.bytes;
    let alt = alleles_kept
        .iter()
        .skip(1)
        .map(|&i| alts[i as usize - 1].as_str())
        .collect::<Vec<_>>()
        .join(",");
    let ad = all.subset(&alleles_kept);
    let mut info = site_info(
        total,
        mean_mq,
        &ad.ad,
        &ad.adf,
        agg.n_softclip,
        annotate,
        true,
    );
    append_quality_sums(&mut info, annotate, &call_site, &alleles_kept);
    write!(
        out,
        "{chr}\t{pos1}\t.\t{ref_str}\t{alt}\t{}\t.\t{info}\t{}",
        fmt_qual(qual),
        ctx.fmt_keys
    )?;
    for (k, &si) in kept.iter().enumerate() {
        out.push(b'\t');
        let depth = samples[k].ad.iter().sum();
        if depth == 0 {
            push_empty_sample_col(out, annotate, alleles_kept.len());
            continue;
        }
        let s = samples[k].subset(&alleles_kept);
        let pl = if pls[k].is_empty() {
            &call_site.pls[k * ng..(k + 1) * ng]
        } else {
            &pls[k]
        };
        push_sample_col(
            out,
            annotate,
            &alleles_kept,
            gts[k],
            depth,
            &s.ad,
            &s.adf,
            &s.qs,
            site.per_sample[si].n_softclip,
            pl,
            gqs[k],
        );
    }
    out.push(b'\n');
    Ok(())
}
