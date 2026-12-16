use std::io::Write;

use anyhow::{Context, Result, bail, ensure};

use super::header::{BcfHeaderDict, HdrField};
use super::record::{MAX_RECORD_BYTES, UNDEFINED_POLICY, undefined_tag};
use super::typed::*;

#[derive(Clone, Debug)]
pub struct SiteRecord {
    pub pos: u32,
    pub alleles: Vec<String>,
    pub qual: Option<f32>,
    pub info: Vec<(&'static str, SiteValue)>,
    pub format: Vec<(&'static str, SiteValue)>,
}

#[derive(Clone, Debug)]
pub enum SiteValue {
    Flag,
    Int(i32),
    Float(f32),
    Ints(Vec<i32>),
    Floats(Vec<f32>),
    Genotype(Vec<Option<u32>>),
    PhasedHomRef,
    Missing,
}

impl SiteValue {
    fn encode(
        &self,
        buf: &mut Vec<u8>,
        field: &HdrField,
        format: bool,
        n_allele: u16,
    ) -> Result<()> {
        write_typed_int_one(buf, i64::from(field.idx))?;
        let typ = if format && field.id == "GT" {
            "GT"
        } else {
            &field.typ
        };
        match (typ, self) {
            ("Flag", Self::Flag) if !format => buf.push(BT_NULL),
            ("Integer", Self::Int(v)) => write_typed_ints(buf, &[*v])?,
            ("Integer", Self::Ints(v)) if !v.is_empty() => write_typed_ints(buf, v)?,
            ("Float", Self::Float(v)) => write_typed_floats(buf, &[*v])?,
            ("Float", Self::Floats(v)) if !v.is_empty() => write_typed_floats(buf, v)?,
            ("GT", Self::Genotype(gt)) if !gt.is_empty() => {
                let max = gt.iter().flatten().copied().max();
                ensure!(
                    max.is_none_or(|a| a < u32::from(n_allele)),
                    "GT exceeds the allele count"
                );
                let width = min_int_type(&[encode_gt(max, false)]);
                write_type_desc(buf, gt.len(), width)?;
                for &a in gt {
                    write_int_as(buf, encode_gt(a, false), width)?;
                }
            }
            ("GT", Self::PhasedHomRef) => {
                write_typed_ints(buf, &[encode_gt(Some(0), false), encode_gt(Some(0), true)])?
            }
            ("GT", Self::Missing) => write_typed_ints(buf, &[0])?,
            ("Integer", Self::Missing) => write_typed_ints(buf, &[INT32_MISSING])?,
            ("Float", Self::Missing) => {
                write_typed_floats(buf, &[f32::from_bits(FLOAT_MISSING_BITS)])?
            }
            _ => bail!("invalid value for BCF field {} of type {typ}", field.id),
        }
        Ok(())
    }
}

impl SiteRecord {
    pub(super) fn encode(
        &self,
        chrom: &str,
        dict: &BcfHeaderDict,
        buf: &mut Vec<u8>,
    ) -> Result<()> {
        ensure!(
            dict.samples.len() == 1,
            "typed BCF site requires exactly one sample"
        );
        let rid = dict
            .contig_idx
            .get(chrom)
            .with_context(|| format!("contig {chrom:?} not in header"))?;
        ensure!(self.pos > 0, "zero BCF position");
        let pos = i32::try_from(self.pos).context("BCF position out of range")? - 1;
        let n_allele = u16::try_from(self.alleles.len()).context("too many BCF alleles")?;
        let reference = self
            .alleles
            .first()
            .context("missing BCF reference allele")?;
        let mut rlen = i32::try_from(reference.len())?;
        let qual = self.qual.unwrap_or(f32::from_bits(FLOAT_MISSING_BITS));

        buf.clear();
        buf.resize(8 + 24, 0);
        write_typed_string(buf, b"")?;
        for allele in &self.alleles {
            ensure!(
                !allele.is_empty() && allele.len() <= MAX_TYPED_BYTES,
                "invalid BCF allele length"
            );
            write_typed_string(buf, allele.as_bytes())?;
        }
        buf.push(BT_NULL);

        let mut n_info = 0u16;
        for (key, value) in &self.info {
            let Some(field) = dict
                .info_idx
                .get(*key)
                .and_then(|&idx| dict.info_field(idx))
            else {
                undefined_tag(*UNDEFINED_POLICY, "INFO", key, chrom, i64::from(self.pos))?;
                continue;
            };
            if let ("END", SiteValue::Int(end)) = (*key, value) {
                ensure!(*end > pos, "BCF END precedes POS");
                rlen = rlen.max(end - pos);
            }
            value.encode(buf, field, false, n_allele)?;
            n_info = n_info.checked_add(1).context("too many BCF INFO fields")?;
        }
        let split = buf.len();
        let mut n_fmt = 0u8;
        for (key, value) in &self.format {
            let Some(field) = dict
                .format_idx
                .get(*key)
                .and_then(|&idx| dict.format_field(idx))
            else {
                undefined_tag(*UNDEFINED_POLICY, "FORMAT", key, chrom, i64::from(self.pos))?;
                continue;
            };
            value.encode(buf, field, true, n_allele)?;
            n_fmt = n_fmt.checked_add(1).context("too many BCF FORMAT fields")?;
        }
        ensure!(
            buf.len() - 8 <= MAX_RECORD_BYTES as usize,
            "BCF site exceeds size limit"
        );
        let shared = (split - 8) as u32;
        let indiv = (buf.len() - split) as u32;
        let mut header = &mut buf[..32];
        header.write_all(&shared.to_le_bytes())?;
        header.write_all(&indiv.to_le_bytes())?;
        header.write_all(&rid.to_le_bytes())?;
        header.write_all(&pos.to_le_bytes())?;
        header.write_all(&rlen.to_le_bytes())?;
        header.write_all(&qual.to_le_bytes())?;
        header.write_all(&n_info.to_le_bytes())?;
        header.write_all(&n_allele.to_le_bytes())?;
        header.write_all(&[1, 0, 0, n_fmt])?;
        Ok(())
    }
}

const SOLID_INFO: &[&str] = &[
    "DP", "MQ", "INDEL", "AD", "ADF", "ADR", "DP4", "SCR", "QS", "AC", "AN", "AF1", "G3", "HWE",
    "AC1", "FQ", "END", "MIN_DP",
];
const SOLID_FORMAT: &[&str] = &[
    "GT", "DP", "AD", "ADF", "ADR", "DV", "DP4", "QS", "SP", "SCR", "PL", "GP", "GQ",
];

fn read_value(input: &mut &[u8]) -> Result<BcfValue> {
    let descriptor = *input.first().context("missing SOLID BCF value")?;
    ensure!(
        descriptor == BT_NULL || descriptor >> 4 != 0 && descriptor & 15 != BT_NULL,
        "invalid SOLID BCF value descriptor"
    );
    if descriptor >> 4 == 15 {
        ensure!(
            matches!(input.get(1), Some(0x11..=0x13))
                && read_typed_int_one(&mut &input[1..])? >= 15,
            "invalid SOLID BCF vector length"
        );
    }
    let limit = input.len();
    Ok(read_typed_limited(input, limit)?)
}

fn decode_fields(
    mut bytes: &[u8],
    count: usize,
    dict: &BcfHeaderDict,
    format: bool,
    alleles: usize,
) -> Result<Vec<(&'static str, SiteValue)>> {
    let keys = if format { SOLID_FORMAT } else { SOLID_INFO };
    ensure!(count <= keys.len(), "too many SOLID BCF fields");
    let mut result = Vec::with_capacity(count);
    for _ in 0..count {
        ensure!(
            matches!(bytes.first(), Some(0x11..=0x13)),
            "invalid SOLID BCF tag index"
        );
        let idx = u32::try_from(read_typed_int_one(&mut bytes)?)?;
        let field = if format {
            dict.format_field(idx)
        } else {
            dict.info_field(idx)
        }
        .context("unknown SOLID BCF tag index")?;
        let key = keys
            .iter()
            .copied()
            .find(|&name| name == field.id)
            .context("unknown SOLID BCF tag")?;
        ensure!(
            !result.iter().any(|&(tag, _)| tag == key),
            "duplicate SOLID BCF field {key}"
        );
        let typ = match key {
            "GT" => "String",
            "INDEL" => "Flag",
            "QS" if !format => "Float",
            "GP" | "MQ" | "AF1" | "G3" | "HWE" | "AC1" | "FQ" => "Float",
            _ => "Integer",
        };
        ensure!(
            typ == field.typ,
            "incorrect SOLID BCF declaration for {key}"
        );
        let value = match (typ, read_value(&mut bytes)?) {
            ("Flag", BcfValue::Null) => SiteValue::Flag,
            ("String", BcfValue::Ints(v)) => {
                ensure!(
                    v.len() <= 2
                        && v.iter()
                            .all(|&a| a >= 0 && a % 2 == 0 && a as usize / 2 <= alleles),
                    "invalid SOLID BCF genotype"
                );
                SiteValue::Genotype(v.into_iter().map(|a| decode_gt(a).0).collect())
            }
            ("Integer", BcfValue::Ints(v)) => {
                ensure!(
                    v.iter().all(|&n| n >= 0 || n == INT32_MISSING),
                    "invalid SOLID BCF integer in {key}"
                );
                if v == [INT32_MISSING] {
                    SiteValue::Missing
                } else if matches!(key, "AD" | "ADF" | "ADR" | "DP4" | "AC" | "QS" | "PL") {
                    SiteValue::Ints(v)
                } else {
                    ensure!(v.len() == 1, "invalid SOLID BCF scalar {key}");
                    SiteValue::Int(v[0])
                }
            }
            ("Float", BcfValue::Floats(v)) => {
                if v.len() == 1 && float_is_missing(v[0]) {
                    SiteValue::Missing
                } else {
                    ensure!(
                        v.iter().all(|x| x.is_finite()),
                        "invalid SOLID BCF float in {key}"
                    );
                    if matches!(key, "GP" | "G3" | "QS") {
                        SiteValue::Floats(v)
                    } else {
                        ensure!(v.len() == 1, "invalid SOLID BCF scalar {key}");
                        SiteValue::Float(v[0])
                    }
                }
            }
            _ => bail!("invalid SOLID BCF type for {key}"),
        };
        let n = match &value {
            SiteValue::Ints(v) => Some(v.len()),
            SiteValue::Floats(v) => Some(v.len()),
            _ => None,
        };
        if let Some(n) = n {
            let valid = match key {
                "AD" | "ADF" | "ADR" | "QS" => n == alleles,
                "DP4" => n == 4,
                "AC" => n == alleles - 1,
                "G3" => n == 3,
                "GP" | "PL" => n == alleles || n == alleles * (alleles + 1) / 2,
                _ => false,
            };
            ensure!(valid, "invalid SOLID BCF cardinality for {key}");
        }
        result.push((key, value));
    }
    ensure!(bytes.is_empty(), "trailing data in SOLID BCF record");
    Ok(result)
}

impl SiteRecord {
    pub fn decode_solid(shared: &[u8], indiv: &[u8], dict: &BcfHeaderDict) -> Result<(u32, Self)> {
        ensure!(
            shared.len() >= 24
                && shared.len().saturating_add(indiv.len()) <= MAX_RECORD_BYTES as usize,
            "invalid SOLID BCF record size"
        );
        let meta = super::record::record_meta(shared).context("truncated SOLID BCF site")?;
        let rid = u32::try_from(meta.rid)?;
        ensure!(dict.contig_name(rid).is_some(), "unknown SOLID BCF contig");
        ensure!(
            meta.pos >= 0 && meta.pos < i32::MAX,
            "invalid SOLID BCF position"
        );
        let pos = meta.pos as u32 + 1;
        let quality = f32::from_le_bytes(shared[12..16].try_into()?);
        let qual = (!float_is_missing(quality)).then_some(quality);
        ensure!(qual.is_none_or(f32::is_finite), "invalid SOLID BCF quality");
        let n_info = u16::from_le_bytes(shared[16..18].try_into()?) as usize;
        let n_alleles = u16::from_le_bytes(shared[18..20].try_into()?) as usize;
        let n_format = shared[23] as usize;
        ensure!(
            dict.samples.len() == 1 && shared[20..23] == [1, 0, 0],
            "SOLID BCF requires a single sample"
        );
        let mut bytes = shared[24..]
            .strip_prefix(&[BT_CHAR])
            .context("unexpected SOLID BCF ID")?;
        ensure!(
            n_alleles > 0 && n_alleles <= bytes.len() / 2,
            "invalid SOLID BCF allele count"
        );
        let mut alleles = Vec::with_capacity(n_alleles);
        for _ in 0..n_alleles {
            let BcfValue::Str(raw) = read_value(&mut bytes)? else {
                bail!("expected SOLID BCF allele")
            };
            ensure!(
                !raw.is_empty()
                    && (raw.iter().all(u8::is_ascii_alphabetic)
                        || (!alleles.is_empty()
                            && matches!(raw.as_slice(), b"<NON_REF>" | b"<*>" | b"<X>" | b"*"))),
                "invalid SOLID BCF allele"
            );
            alleles.push(String::from_utf8(raw)?);
        }
        let bytes = bytes
            .strip_prefix(&[BT_NULL])
            .context("unexpected SOLID BCF filter")?;
        let info = decode_fields(bytes, n_info, dict, false, n_alleles)?;
        let format = decode_fields(indiv, n_format, dict, true, n_alleles)?;
        ensure!(
            matches!(format.first(), Some(("GT", SiteValue::Genotype(_)))),
            "missing SOLID BCF genotype"
        );
        let mut rlen = i32::try_from(alleles[0].len())?;
        for (key, value) in &info {
            if *key == "END" {
                let SiteValue::Int(end) = value else {
                    bail!("invalid SOLID BCF END")
                };
                ensure!(*end > meta.pos, "SOLID BCF END precedes POS");
                rlen = rlen.max(end - meta.pos);
            }
        }
        ensure!(meta.rlen == rlen, "inconsistent SOLID BCF span");
        Ok((
            rid,
            Self {
                pos,
                alleles,
                qual,
                info,
                format,
            },
        ))
    }
}
