use std::io::{BufRead, Read, Write};

use super::super::mpileup::{CallRow, PileupWriter};
use super::{MAX_VCF_HEADER_BYTES, MAX_VCF_LINE_BYTES, vcf_header};
use crate::bcf::{
    BCF_MAGIC, BcfHeaderDict, SiteRecord, header::serialize_header, parse_header_to_dict,
    reader::strip_idx,
};
use crate::cli::args::SiteCounts;
use crate::vcf::sink::StreamingVcfSink;
use anyhow::{Context, Result, ensure};

impl PileupWriter for StreamingVcfSink {
    fn write_sites(&mut self, data: &[u8], rows: &[CallRow], contigs: &[String]) -> Result<()> {
        ensure!(data.is_empty(), "unexpected text in binary SOLID job");
        for row in rows {
            self.write_site(
                contigs.get(row.ref_id).context("missing job contig")?,
                &row.record,
            )?;
        }
        Ok(())
    }
}

fn read_length(input: &mut impl Read) -> Result<usize> {
    let mut buf = [0; 4];
    input.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf) as usize)
}

fn header_len(input: &mut impl Read) -> Result<usize> {
    let mut magic = [0; 5];
    input.read_exact(&mut magic)?;
    ensure!(magic == BCF_MAGIC, "invalid BCF job magic");
    let len = read_length(input)?;
    ensure!(
        (1..=MAX_VCF_HEADER_BYTES).contains(&len),
        "invalid BCF job header size"
    );
    Ok(len)
}

pub(super) fn extend_header(
    input: &mut impl Read,
    out: &mut impl Write,
    extra: usize,
) -> Result<()> {
    let len = header_len(input)?
        .checked_add(extra)
        .context("BCF job header overflow")?;
    ensure!(
        len <= MAX_VCF_HEADER_BYTES,
        "BCF job header exceeds the size limit"
    );
    out.write_all(BCF_MAGIC)?;
    out.write_all(&(len as u32).to_le_bytes())?;
    Ok(())
}

pub(super) fn job_header<const BOUNDED: bool>(
    input: &mut impl BufRead,
) -> Result<(Vec<u8>, Option<SiteCounts>, Option<BcfHeaderDict>)> {
    if input.fill_buf()?.first() != Some(&b'B') {
        let (header, counts) = vcf_header::<BOUNDED>(input)?;
        return Ok((header, counts, None));
    }
    let len = header_len(input)?;
    let mut bytes = vec![0; len];
    input.read_exact(&mut bytes)?;
    ensure!(
        bytes.pop() == Some(0) && !bytes.contains(&0),
        "invalid BCF job header termination"
    );
    let text = std::str::from_utf8(&bytes)?;
    let lines = text.lines().map(strip_idx).collect::<Vec<_>>();
    ensure!(
        lines.iter().all(|l| !l.contains(",IDX=")),
        "ambiguous BCF dictionary"
    );
    let dict = parse_header_to_dict(&lines);
    ensure!(
        dict.samples.len() == 1 && serialize_header(&dict) == text,
        "inconsistent BCF job dictionary"
    );
    let mut plain = lines.join("\n");
    plain.push('\n');
    let mut reader = plain.as_bytes();
    let (header, counts) = vcf_header::<true>(&mut reader)?;
    ensure!(
        reader.is_empty(),
        "unexpected entries after BCF sample header"
    );
    Ok((header, counts, Some(dict)))
}

pub(super) fn records(
    input: &mut impl BufRead,
    dict: &BcfHeaderDict,
    contig: Option<&[u8]>,
    range: Option<(u64, u64)>,
    mut emit: impl FnMut(&str, &SiteRecord) -> Result<()>,
) -> Result<()> {
    let mut last = 0;
    let mut bytes = Vec::new();
    while !input.fill_buf()?.is_empty() {
        let shared = read_length(input)?;
        let indiv = read_length(input)?;
        let len = shared
            .checked_add(indiv)
            .context("BCF job record size overflow")?;
        ensure!(
            shared >= 24 && len <= MAX_VCF_LINE_BYTES,
            "invalid BCF job record length"
        );
        bytes.resize(len, 0);
        input.read_exact(&mut bytes)?;
        let (rid, site) = SiteRecord::decode_solid(&bytes[..shared], &bytes[shared..], dict)?;
        let name = dict.contig_name(rid).context("unknown BCF job contig")?;
        ensure!(
            Some(name.as_bytes()) == contig,
            "BCF record lies outside its assigned contig"
        );
        ensure!(
            site.pos >= last
                && site.pos > 0
                && range.is_none_or(|(lo, hi)| (lo..=hi).contains(&u64::from(site.pos))),
            "invalid or unsorted BCF job coordinate"
        );
        last = site.pos;
        emit(name, &site)?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "../../../tests/unit/solid_job_bcf.rs"]
mod tests;
