use super::header::ContigDict;
use super::structs::{Result, VcfError, VcfRecord};

/// Parse a single VCF data line held in memory. `offset` is meaningless for a
/// record that never came from a file, so it is reported as 0; the contig id is
/// 0 because there is no dictionary to resolve it against.
pub fn parse_vcf_line(line: &str) -> Option<VcfRecord> {
    let mut dict = ContigDict::new();
    parse_vcf_record(line, 0, &mut dict).ok().flatten()
}

pub fn parse_vcf_record(
    line: &str,
    offset: u64,
    contigs: &mut ContigDict,
) -> Result<Option<VcfRecord>> {
    let cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    if cols.len() < 8 {
        return Err(VcfError::ParseError(format!(
            "VCF record at offset {offset} has {} columns, expected at least 8",
            cols.len()
        )));
    }

    let chrom = cols[0];
    let pos = cols[1]
        .parse::<u32>()
        .map_err(|_| VcfError::ParseError(format!("invalid POS {:?} on {chrom}", cols[1])))?;

    let chr_id = contigs.insert(chrom);

    let format = if cols.len() > 8 {
        Some(cols[8].to_string())
    } else {
        None
    };

    let samples = if cols.len() > 9 {
        cols[9..].iter().map(|s| s.to_string()).collect()
    } else {
        Vec::new()
    };

    Ok(Some(VcfRecord {
        chrom: chrom.to_string(),
        pos,
        id: cols[2].to_string(),
        ref_allele: cols[3].to_string(),
        alt: cols[4].to_string(),
        qual: cols[5].to_string(),
        filter: cols[6].to_string(),
        info: cols[7].to_string(),
        format,
        samples,
        chr_id,
        position: pos,
        offset,
    }))
}
