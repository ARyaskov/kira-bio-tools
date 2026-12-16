use super::{
    CallMode, CallResult, CallRow, CallSite, EmitCtx, PL_MISSING, PileupSite, SiteBuffer,
    strand_bias_phred,
};
use crate::bcf::{SiteRecord, SiteValue};
use crate::call::stream::CallConfig;
use crate::cli::args::PileupOutput;
use anyhow::{Context, Result, ensure};
use std::io::Write;

pub(super) struct SiteEvidence<'a> {
    pub depth: u32,
    pub site_depth: u32,
    pub mean_mq: f64,
    pub counts: &'a [u32],
    pub forward: &'a [u32],
    pub quals: &'a [u32],
    pub clips: u32,
}

fn round_fixed(value: f64, scale: f64) -> f32 {
    let scaled = value * scale;
    let rounded = if scaled.fract() == 0.5 {
        let residual = value.mul_add(scale, -scaled);
        if residual > 0.0 {
            scaled.ceil()
        } else if residual < 0.0 {
            scaled.floor()
        } else {
            scaled.round_ties_even()
        }
    } else {
        scaled.round_ties_even()
    };
    (rounded / scale) as f32
}

fn integers(values: impl IntoIterator<Item = u32>) -> Result<SiteValue> {
    Ok(SiteValue::Ints(
        values
            .into_iter()
            .map(i32::try_from)
            .collect::<Result<Vec<_>, _>>()?,
    ))
}

fn genotype(gt: Option<(u32, u32)>, ploidy: u8, kept: &[u32]) -> SiteValue {
    let mapped = |allele| kept.iter().position(|&a| a == allele).map(|i| i as u32);
    let mut values = vec![gt.filter(|_| ploidy != 0).and_then(|g| mapped(g.0))];
    if ploidy == 2 {
        values.push(gt.and_then(|g| mapped(g.1)));
    }
    SiteValue::Genotype(values)
}

impl SiteEvidence<'_> {
    fn record(
        &self,
        tags: &super::AnnotateSpec,
        typed_blocks: Option<u32>,
        pos: u32,
        alleles: &[&str],
        kept: &[u32],
        indel: bool,
        qual: Option<f32>,
        gt: SiteValue,
    ) -> Result<SiteRecord> {
        let depth = SiteValue::Int(self.depth.try_into()?);
        let mut record = SiteRecord {
            pos,
            alleles: kept
                .iter()
                .map(|&i| alleles[i as usize].to_owned())
                .collect(),
            qual,
            info: Vec::new(),
            format: vec![("GT", gt)],
        };
        if kept.len() == 1
            && typed_blocks.is_some_and(|min| self.depth >= min)
            && matches!(&record.format[0].1,SiteValue::Genotype(g) if g.iter().all(|a| *a==Some(0)))
        {
            record.format.push(("DP", depth));
            return Ok(record);
        }
        let info = &mut record.info;
        let format = &mut record.format;
        info.push(("DP", SiteValue::Int(self.site_depth.try_into()?)));
        info.push(("MQ", SiteValue::Float(round_fixed(self.mean_mq, 10.))));
        if indel {
            info.push(("INDEL", SiteValue::Flag));
        }
        if tags.fmt_dp {
            format.push(("DP", depth));
        }
        let reverse = |i: usize| self.counts[i].saturating_sub(self.forward[i]);
        let selected = |values: &[u32]| integers(kept.iter().map(|&i| values[i as usize]));
        for (key, enabled_info, enabled_format) in [
            ("AD", tags.info_ad, tags.fmt_ad),
            ("ADF", tags.info_adf, tags.fmt_adf),
            ("ADR", tags.info_adr, tags.fmt_adr),
        ] {
            if !enabled_info && !enabled_format {
                continue;
            }
            let value = match key {
                "AD" => selected(self.counts)?,
                "ADF" => selected(self.forward)?,
                _ => integers(kept.iter().map(|&i| reverse(i as usize)))?,
            };
            match (enabled_info, enabled_format) {
                (true, true) => {
                    info.push((key, value.clone()));
                    format.push((key, value));
                }
                (true, false) => info.push((key, value)),
                _ => format.push((key, value)),
            }
        }
        if tags.fmt_dv {
            format.push((
                "DV",
                SiteValue::Int(self.counts[1..].iter().sum::<u32>().try_into()?),
            ));
        }
        let rf = self.forward[0];
        let rr = reverse(0);
        let af = self.forward[1..].iter().sum();
        let ar = (1..self.counts.len()).map(reverse).sum();
        if tags.info_dp4 {
            info.push(("DP4", integers([rf, rr, af, ar])?));
        }
        if tags.fmt_dp4 {
            format.push(("DP4", integers([rf, rr, af, ar])?));
        }
        if tags.fmt_qs {
            format.push(("QS", selected(self.quals)?));
        }
        if tags.fmt_sp {
            format.push((
                "SP",
                SiteValue::Int(strand_bias_phred(rf, rr, af, ar).try_into()?),
            ));
        }
        if tags.info_scr {
            info.push(("SCR", SiteValue::Int(self.clips.try_into()?)));
        }
        if tags.fmt_scr {
            format.push(("SCR", SiteValue::Int(self.clips.try_into()?)));
        }
        Ok(record)
    }
}

pub(super) fn emit_preselected(
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
    site: &PileupSite,
    alleles: &[&str],
    input: &CallSite,
    kept: &[u32],
    qual: f64,
    gt: Option<(u32, u32)>,
    gq: u32,
    pl: &[i32],
    data: SiteEvidence,
) -> Result<()> {
    let qs = if ctx.annotate.info_qs {
        input.qs.as_ref().map(|sums| {
            kept.iter()
                .map(|&i| sums[i as usize] as f32)
                .collect::<Vec<_>>()
        })
    } else {
        None
    };
    if let PileupOutput::Legacy(cfg) = &ctx.args.stage {
        let mut evidence = CallSite::new(1, alleles.len(), pl.to_vec());
        evidence.is_indel = input.is_indel;
        evidence.qs = qs.map(|values| values.into_iter().map(f64::from).collect());
        return emit_call(
            ctx,
            buf,
            site,
            alleles[0],
            &alleles[1..],
            evidence,
            data,
            cfg,
        );
    }
    let order: Vec<_> = (0..alleles.len() as u32).collect();
    let mut gt = genotype(gt, 2, kept);
    if let SiteValue::Genotype(values) = &mut gt {
        values.sort_unstable();
    }
    let qual = (qual > 0.).then(|| {
        if (qual - qual.round()).abs() < 1e-3 {
            qual.round() as f32
        } else {
            round_fixed(qual, 100.)
        }
    });
    let mut record = data.record(
        ctx.annotate,
        ctx.typed_blocks,
        site.pos + 1,
        alleles,
        &order,
        input.is_indel,
        qual,
        gt,
    )?;
    if let Some(qs) = qs {
        record.info.push(("QS", SiteValue::Floats(qs)));
    }
    if ctx.annotate.fmt_pl {
        record.format.push(("PL", SiteValue::Ints(pl.to_vec())));
    }
    if ctx.annotate.fmt_gq {
        record.format.push(("GQ", SiteValue::Int(gq.try_into()?)));
    }
    buf.records.push(CallRow {
        ref_id: site.ref_id,
        record,
    });
    Ok(())
}

pub(super) fn emit_call(
    ctx: &EmitCtx,
    buf: &mut SiteBuffer,
    site: &PileupSite,
    reference: &str,
    alts: &[&str],
    evidence: CallSite,
    data: SiteEvidence,
    cfg: &CallConfig,
) -> Result<()> {
    let caller = ctx.fused.context("missing SOLID caller")?;
    let chrom = &ctx.ref_names[site.ref_id];
    let pos = site.pos + 1;
    let alleles: Vec<_> = std::iter::once(reference)
        .chain(alts.iter().copied())
        .collect();
    let n = alleles.len();
    ensure!(
        evidence.n_samples == 1 && evidence.n_alleles == n && evidence.pls.len() == n * (n + 1) / 2,
        "inconsistent pileup likelihoods"
    );
    let indel = evidence.is_indel;
    let record = if cfg.mode == CallMode::Consensus {
        let Some(c) = caller.call_consensus_evidence(&alleles, &evidence.pls)? else {
            return Ok(());
        };
        let kept: Vec<_> = (0..c.kept as u32).collect();
        let mut r = data.record(
            ctx.annotate,
            ctx.typed_blocks,
            pos,
            &alleles,
            &kept,
            indel,
            Some(c.qual),
            genotype(c.gt, 2, &kept),
        )?;
        if let Some(af) = c.af1 {
            r.info.push(("AF1", SiteValue::Float(af)));
        }
        if let Some(g) = c.g3 {
            r.info.push(("G3", SiteValue::Floats(g.to_vec())));
        }
        if let Some(h) = c.hwe {
            r.info.push(("HWE", SiteValue::Float(h)));
        }
        r.info.push(("AC1", SiteValue::Float(c.ac1 as f32)));
        r.info.push(("FQ", SiteValue::Float(c.fq)));
        if !cfg.hide_pl {
            let mut pl = evidence.pls;
            pl.truncate(c.kept * (c.kept + 1) / 2);
            r.format.push(("PL", SiteValue::Ints(pl)));
        }
        if cfg.emit_gq {
            r.format.push((
                "GQ",
                if c.gt.is_some() {
                    SiteValue::Int(c.gq)
                } else {
                    SiteValue::Missing
                },
            ));
        }
        r
    } else {
        let (call, ploidy) = caller.call_evidence(chrom, pos, evidence);
        let CallResult::Called {
            alleles_kept,
            qual,
            gts,
            gqs,
            gps,
            mut pls,
            ac,
            an,
            ..
        } = call
        else {
            return Ok(());
        };
        let gt = genotype(gts[0], ploidy, &alleles_kept);
        let mut r = data.record(
            ctx.annotate,
            ctx.typed_blocks,
            pos,
            &alleles,
            &alleles_kept,
            indel,
            qual.map(|q| q as f32),
            gt,
        )?;
        if ac.len() > 1 {
            r.info.push(("AC", integers(ac[1..].iter().copied())?));
        }
        r.info.push(("AN", SiteValue::Int(an.try_into()?)));
        if !cfg.hide_pl && !pls[0].is_empty() {
            r.format
                .push(("PL", SiteValue::Ints(std::mem::take(&mut pls[0]))));
        }
        let gq = if gps[0].is_empty() {
            SiteValue::Missing
        } else {
            SiteValue::Int(gqs[0].try_into()?)
        };
        if cfg.emit_gq && ctx.annotate.fmt_gq {
            r.format.push(("GQ", gq.clone()));
        }
        if cfg.emit_gp {
            r.format.push((
                "GP",
                if gps[0].is_empty() {
                    SiteValue::Missing
                } else {
                    SiteValue::Floats(gps[0].iter().map(|&v| v as f32).collect())
                },
            ));
        }
        if cfg.emit_gq && !ctx.annotate.fmt_gq {
            r.format.push(("GQ", gq));
        }
        r
    };
    buf.records.push(CallRow {
        ref_id: site.ref_id,
        record,
    });
    Ok(())
}

fn write_value(w: &mut (impl Write + ?Sized), v: &SiteValue) -> std::io::Result<()> {
    let float = |x: f32| crate::util::fmt_g(f64::from(x));
    match v {
        SiteValue::Flag => {}
        SiteValue::Missing => w.write_all(b".")?,
        SiteValue::Int(n) => write!(w, "{n}")?,
        SiteValue::Float(x) => w.write_all(float(*x).as_bytes())?,
        SiteValue::Ints(ns) => {
            for (i, n) in ns.iter().enumerate() {
                if i != 0 {
                    w.write_all(b",")?;
                }
                if *n == PL_MISSING {
                    w.write_all(b".")?;
                } else {
                    write!(w, "{n}")?;
                }
            }
        }
        SiteValue::Floats(xs) => {
            for (i, x) in xs.iter().enumerate() {
                if i != 0 {
                    w.write_all(b",")?;
                }
                w.write_all(float(*x).as_bytes())?;
            }
        }
        SiteValue::PhasedHomRef => w.write_all(b"0|0")?,
        SiteValue::Genotype(gt) => {
            for (i, allele) in gt.iter().enumerate() {
                if i != 0 {
                    w.write_all(b"/")?;
                }
                if let Some(a) = allele {
                    write!(w, "{a}")?;
                } else {
                    w.write_all(b".")?;
                }
            }
        }
    }
    Ok(())
}

pub(in crate::cli::commands) fn write_vcf_site(
    w: &mut (impl Write + ?Sized),
    chrom: &str,
    site: &SiteRecord,
) -> Result<()> {
    write!(w, "{chrom}\t{}\t.\t{}\t", site.pos, site.alleles[0])?;
    if site.alleles.len() == 1 {
        w.write_all(b".")?;
    }
    for (i, alt) in site.alleles[1..].iter().enumerate() {
        if i > 0 {
            w.write_all(b",")?;
        }
        w.write_all(alt.as_bytes())?;
    }
    w.write_all(b"\t")?;
    write_value(w, &site.qual.map_or(SiteValue::Missing, SiteValue::Float))?;
    w.write_all(b"\t.\t")?;
    for (i, (k, v)) in site.info.iter().enumerate() {
        if i > 0 {
            w.write_all(b";")?;
        }
        w.write_all(k.as_bytes())?;
        if !matches!(v, SiteValue::Flag) {
            w.write_all(b"=")?;
            write_value(w, v)?;
        }
    }
    w.write_all(b"\t")?;
    for (i, (k, _)) in site.format.iter().enumerate() {
        if i > 0 {
            w.write_all(b":")?;
        }
        w.write_all(k.as_bytes())?;
    }
    w.write_all(b"\t")?;
    for (i, (_, v)) in site.format.iter().enumerate() {
        if i > 0 {
            w.write_all(b":")?;
        }
        write_value(w, v)?;
    }
    w.write_all(b"\n")?;
    Ok(())
}

#[cfg(test)]
#[path = "../../../tests/unit/solid_site.rs"]
mod tests;
