use super::VcfRecord;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum SpanKind {
    Tabix,
    Record,
}

pub(crate) fn end0<'a>(
    kind: SpanKind,
    start: i64,
    reference: &str,
    alternate: &str,
    info: &str,
    format: &str,
    samples: impl IntoIterator<Item = &'a str>,
) -> u64 {
    let mut end = None;
    let mut svlen = None;
    for entry in info.split(';') {
        if let Some(value) = entry.strip_prefix("END=") {
            end = value.parse::<i64>().ok();
        } else if let Some(value) = entry.strip_prefix("SVLEN=") {
            svlen = Some(value);
        }
    }
    let len = block_length(kind, alternate, format, samples);
    end0_from_fields(kind, start, reference.len(), alternate, end, svlen, len)
}

pub(crate) fn end0_from_fields(
    kind: SpanKind,
    start: i64,
    ref_len: usize,
    alternate: &str,
    end: Option<i64>,
    svlen: Option<&str>,
    block_len: u64,
) -> u64 {
    let structural_len = svlen
        .and_then(|values| {
            alternate
                .split(',')
                .zip(values.split(','))
                .filter_map(|(allele, len)| {
                    let bytes = allele.as_bytes();
                    if bytes.len() < 5 || bytes.last() != Some(&b'>') {
                        return None;
                    }
                    match (&bytes[..4], bytes[4]) {
                        (b"<CNV" | b"<DEL" | b"<DUP" | b"<INV", b':' | b'>') => {
                            len.parse::<i64>().ok().map(i64::unsigned_abs)
                        }
                        _ => None,
                    }
                })
                .max()
        })
        .unwrap_or(0);
    let structural_span = if kind == SpanKind::Record && structural_len > 0 {
        structural_len.saturating_add(1)
    } else {
        structural_len
    };
    let span = (ref_len.max(1) as u64).max(structural_span).max(block_len);
    let span = span.min(i64::MAX as u64) as i64;
    start.saturating_add(span).max(end.unwrap_or(0)).max(0) as u64
}

pub(crate) fn block_length<'a>(
    kind: SpanKind,
    alternate: &str,
    format: &str,
    samples: impl IntoIterator<Item = &'a str>,
) -> u64 {
    if format.is_empty()
        || !alternate
            .split(',')
            .any(|allele| matches!(allele, "<*>" | "<NON_REF>"))
    {
        return 0;
    }
    let Some(index) = format.split(':').position(|key| key == "LEN") else {
        return 0;
    };
    samples
        .into_iter()
        .filter_map(|sample| sample.split(':').nth(index))
        .flat_map(|field| {
            field.split(',').take(if kind == SpanKind::Tabix {
                1
            } else {
                usize::MAX
            })
        })
        .filter_map(|field| field.parse::<u64>().ok())
        .max()
        .unwrap_or(0)
}

pub(crate) fn record_end(record: &VcfRecord) -> u32 {
    end0(
        SpanKind::Record,
        i64::from(record.pos) - 1,
        &record.ref_allele,
        &record.alt,
        &record.info,
        record.format.as_deref().unwrap_or(""),
        record.samples.iter().map(String::as_str),
    )
    .min(u64::from(u32::MAX)) as u32
}
