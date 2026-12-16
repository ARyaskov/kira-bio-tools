use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

use anyhow::{Context, Result, ensure};
use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::{self as sam, alignment::RecordBuf, alignment::record_buf::data::field::Value};
use serde::{Deserialize, Serialize};

use super::solid::{SPILL_ORDER_HIGH, SPILL_ORDER_LOW, mark_duplicates_and_rebucket};
use super::solid_read_stats::ReadStats;
use super::solid_windows::{
    BGZF_EOF, SpilledWindow, WindowId, WindowSpiller, partition_id, window_path,
};

const INDEX_PREFIX: &str = "kira-window-archive-v1:";
const MAX_INDEX_BYTES: usize = 16 << 20;

#[derive(Serialize, Deserialize)]
struct Fragment {
    id: WindowId,
    bytes: u64,
    records: u64,
}

#[derive(Default, PartialEq, Serialize, Deserialize)]
struct Stats {
    records: u64,
    primary: u64,
    unplaced: u64,
    unplaced_primary: u64,
    mapped_reads: u64,
    mapped_bases: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    placed: Option<ReadStats>,
}

impl Stats {
    fn observe(&mut self, record: &RecordBuf) {
        let placed = record.reference_sequence_id().is_some() && record.alignment_start().is_some();
        let flags = record.flags();
        if placed {
            self.placed
                .get_or_insert_with(ReadStats::default)
                .observe(record);
        }
        self.records += 1;
        self.unplaced += u64::from(!placed);
        if !flags.is_secondary() && !flags.is_supplementary() {
            self.primary += 1;
            self.unplaced_primary += u64::from(!placed);
            if !flags.is_unmapped() {
                self.mapped_reads += 1;
                self.mapped_bases += record.sequence().len() as u64;
            }
        }
    }
}

#[derive(Serialize, Deserialize)]
struct Directory {
    shard: usize,
    window_len: u32,
    markdup: bool,
    stats: Stats,
    fragments: Vec<Fragment>,
}

fn order_prefix(shard: usize) -> Result<u32> {
    u32::try_from(shard)?
        .checked_add(1)
        .context("too many alignment shards")
}

fn spill(
    spiller: &mut WindowSpiller,
    header: &sam::Header,
    stats: &mut Stats,
    record: &mut RecordBuf,
    prefix: Option<u32>,
) -> Result<()> {
    if let Some(prefix) = prefix {
        record
            .data_mut()
            .insert(SPILL_ORDER_LOW, Value::from(u32::try_from(stats.records)?));
        record
            .data_mut()
            .insert(SPILL_ORDER_HIGH, Value::from(prefix));
    }
    stats.observe(record);
    spiller.push(header, record)
}

pub(super) struct WindowArchiveWriter<'a> {
    header: &'a sam::Header,
    scratch: tempfile::TempDir,
    spiller: WindowSpiller,
    index: Directory,
    order_prefix: Option<u32>,
}

impl<'a> WindowArchiveWriter<'a> {
    pub(super) fn new(
        header: &'a sam::Header,
        scratch: &Path,
        window_len: u32,
        markdup: bool,
        shard_id: usize,
    ) -> Result<Self> {
        ensure!(window_len > 0, "window size is zero");
        let scratch = tempfile::Builder::new()
            .prefix("solid-window-parts-")
            .tempdir_in(scratch)?;
        let spiller = WindowSpiller::partitioned(scratch.path().into(), window_len, markdup, false);
        Ok(Self {
            header,
            scratch,
            spiller,
            index: Directory {
                shard: shard_id,
                markdup,
                window_len,
                stats: Stats::default(),
                fragments: Vec::new(),
            },
            order_prefix: markdup.then(|| order_prefix(shard_id)).transpose()?,
        })
    }

    pub(super) fn append(&mut self, record: &mut RecordBuf) -> Result<()> {
        spill(
            &mut self.spiller,
            self.header,
            &mut self.index.stats,
            record,
            self.order_prefix,
        )
    }

    pub(super) fn finish(mut self, output: File) -> Result<()> {
        for window in self.spiller.finish()? {
            let bytes = check_eof(&mut File::open(window.path)?)?;
            self.index.fragments.push(Fragment {
                id: window.id,
                records: window.records,
                bytes,
            });
        }
        let mut header = self.header.clone();
        let json = serde_json::to_string(&self.index)?;
        ensure!(
            json.len() < MAX_INDEX_BYTES - 128,
            "too many fragments in an alignment shard"
        );
        header
            .comments_mut()
            .push(format!("{INDEX_PREFIX}{json}").into());
        let mut output = BufWriter::new(output);
        output.write_all(&compressed_header(&header)?)?;
        for fragment in self.index.fragments {
            let path = window_path(self.scratch.path(), fragment.id);
            copy_exact(&mut File::open(path)?, &mut output, fragment.bytes)?;
        }
        output.write_all(&BGZF_EOF)?;
        output.flush()?;
        Ok(())
    }
}

fn check_eof(file: &mut File) -> Result<u64> {
    let content_len = file.seek(SeekFrom::End(-(BGZF_EOF.len() as i64)))?;
    let mut end = [0; BGZF_EOF.len()];
    file.read_exact(&mut end)?;
    ensure!(end == BGZF_EOF, "missing BGZF terminator");
    file.rewind()?;
    Ok(content_len)
}

fn copy_exact(input: &mut File, output: &mut impl Write, bytes: u64) -> Result<()> {
    ensure!(
        io::copy(&mut input.take(bytes), output)? == bytes,
        "short window fragment"
    );
    Ok(())
}

fn compressed_header(header: &sam::Header) -> Result<Vec<u8>> {
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(header)?;
    let mut bgzf = writer.into_inner();
    bgzf.flush()?;
    Ok(bgzf.into_inner())
}

fn expect_bytes(reader: &mut impl Read, mut expected: &[u8]) -> Result<()> {
    let mut data = [0; 8192];
    while !expected.is_empty() {
        let len = data.len().min(expected.len());
        reader.read_exact(&mut data[..len])?;
        ensure!(
            data[..len] == expected[..len],
            "alignment archive header mismatch"
        );
        expected = &expected[len..];
    }
    Ok(())
}

fn open_archive(
    file: &mut File,
    header: &sam::Header,
    pairs: u64,
    shard: usize,
    window_len: u32,
    markdup: bool,
) -> Result<Directory> {
    ensure!(window_len > 0, "window size is zero");
    let end = check_eof(file)?;
    let mut expected = Vec::new();
    bam::io::Writer::from(&mut expected).write_header(header)?;
    let text_len = u32::from_le_bytes(expected[4..8].try_into()?) as usize;
    let mut data = bgzf::io::Reader::new(&mut *file);
    expect_bytes(&mut data, &expected[..4])?;
    let mut size = [0; 4];
    data.read_exact(&mut size)?;
    let extra = (u32::from_le_bytes(size) as usize)
        .checked_sub(text_len)
        .context("short BAM header")?;
    ensure!(
        extra <= MAX_INDEX_BYTES,
        "archive directory exceeds its size limit"
    );
    expect_bytes(&mut data, &expected[8..8 + text_len])?;
    let mut comment = vec![0; extra];
    data.read_exact(&mut comment)?;
    let json = comment
        .strip_prefix(b"@CO\t")
        .and_then(|line| line.strip_prefix(INDEX_PREFIX.as_bytes()))
        .and_then(|line| line.strip_suffix(b"\n"))
        .context("missing window archive directory")?;
    let index: Directory = serde_json::from_slice(json)?;
    expect_bytes(&mut data, &expected[8 + text_len..])?;
    let start = data.virtual_position();
    ensure!(
        start.uncompressed() == 0,
        "archive header must end on a BGZF boundary"
    );
    ensure!(
        index.shard == shard && index.markdup == markdup && index.window_len == window_len,
        "window archive assignment mismatch"
    );
    let stats = &index.stats;
    ensure!(
        Some(stats.primary) == pairs.checked_mul(2)
            && stats.unplaced_primary <= stats.unplaced
            && stats.unplaced_primary <= stats.primary
            && stats.primary <= stats.records
            && stats.mapped_reads <= stats.primary - stats.unplaced_primary
            && stats.placed.as_ref().is_none_or(|details| {
                details.valid()
                    && stats.records.checked_sub(stats.unplaced) == Some(details.records)
                    && stats.primary - stats.unplaced_primary == details.primary
                    && stats.mapped_reads == details.mapped_reads
                    && stats.mapped_bases == details.mapped_bases
            }),
        "archive primary count differs from FASTQ shard"
    );
    let mut offset = start.compressed();
    let mut records = stats.unplaced;
    let mut previous = None;
    for fragment in &index.fragments {
        let (ref_id, widx) = fragment.id;
        let (_, contig) = header
            .reference_sequences()
            .get_index(ref_id)
            .context("unknown reference in archive directory")?;
        ensure!(
            markdup
                || u64::from(widx) * u64::from(window_len) < usize::from(contig.length()) as u64,
            "window exceeds reference bounds"
        );
        ensure!(
            previous.is_none_or(|id| id < fragment.id)
                && fragment.bytes > 0
                && fragment.records > 0,
            "invalid fragment directory"
        );
        previous = Some(fragment.id);
        offset = offset
            .checked_add(fragment.bytes)
            .context("fragment offsets overflow")?;
        records = records
            .checked_add(fragment.records)
            .context("fragment record count overflow")?;
    }
    ensure!(
        offset == end && records == stats.records,
        "window fragment totals disagree with archive"
    );
    file.seek(SeekFrom::Start(start.compressed()))?;
    Ok(index)
}

pub(super) fn validate(
    file: &mut File,
    header: &sam::Header,
    pairs: u64,
    shard: usize,
    window_len: u32,
    markdup: bool,
) -> Result<()> {
    let index = open_archive(file, header, pairs, shard, window_len, markdup)?;
    archive_stats(file, header, &index, shard, window_len, markdup)?;
    Ok(())
}

fn archive_stats(
    file: &mut File,
    header: &sam::Header,
    index: &Directory,
    shard: usize,
    window_len: u32,
    markdup: bool,
) -> Result<ReadStats> {
    let stats = &index.stats;
    let mut found = Stats {
        records: stats.unplaced,
        primary: stats.unplaced_primary,
        unplaced: stats.unplaced,
        unplaced_primary: stats.unplaced_primary,
        ..Default::default()
    };
    let mut record = RecordBuf::default();
    let mut decoder = bam::io::Reader::from(io::Cursor::new(Vec::new()));
    for fragment in &index.fragments {
        let mut data = bgzf::io::Reader::new((&mut *file).take(fragment.bytes));
        let mut previous_order = None;
        for _ in 0..fragment.records {
            let mut raw_size = [0; 4];
            data.read_exact(&mut raw_size)?;
            let bytes = u32::from_le_bytes(raw_size) as usize;
            ensure!(
                (32..=16 << 20).contains(&bytes),
                "invalid alignment record size"
            );
            let cursor = decoder.get_mut();
            cursor.set_position(0);
            let frame = cursor.get_mut();
            frame.resize(4 + bytes, 0);
            frame[..4].copy_from_slice(&raw_size);
            data.read_exact(&mut frame[4..])?;
            decoder.read_record_buf(header, &mut record)?;
            for reference in [
                record.reference_sequence_id(),
                record.mate_reference_sequence_id(),
            ]
            .into_iter()
            .flatten()
            {
                ensure!(
                    reference < header.reference_sequences().len(),
                    "invalid reference in archive record"
                );
            }
            ensure!(
                partition_id(&record, window_len, markdup)? == fragment.id,
                "alignment record is in the wrong window"
            );
            if markdup {
                let part = |tag| {
                    record
                        .data()
                        .get(&tag)
                        .and_then(Value::as_int)
                        .and_then(|v| u32::try_from(v).ok())
                };
                let order = part(SPILL_ORDER_LOW).context("missing record ordinal")?;
                ensure!(
                    part(SPILL_ORDER_HIGH) == Some(order_prefix(shard)?)
                        && u64::from(order) < stats.records
                        && previous_order.is_none_or(|last| last < order),
                    "invalid record ordinal"
                );
                previous_order = Some(order);
            }
            found.observe(&record);
        }
        let end = data.virtual_position();
        ensure!(
            end.uncompressed() == 0 && end.compressed() == fragment.bytes,
            "window fragment length differs from record data"
        );
    }
    let observed = found.placed.take().unwrap_or_default();
    found.placed = stats.placed.as_ref().map(|_| observed.clone());
    ensure!(found == *stats, "archive statistics disagree with records");
    Ok(observed)
}

pub(super) fn merge(
    root: &Path,
    pair_counts: &[u64],
    calibrated_pairs: u64,
    staging: &Path,
    header: &sam::Header,
    window_len: u32,
    markdup: bool,
) -> Result<(Vec<SpilledWindow>, Option<usize>, ReadStats)> {
    ensure!(window_len > 0, "window size is zero");
    let mut prefix = File::open(root.join("calibration.bam"))?;
    check_eof(&mut prefix)?;
    let mut calibration = bam::io::Reader::new(prefix);
    ensure!(
        &calibration.read_header()? == header,
        "wrong calibration BAM header"
    );
    let mut calibration_stats = Stats::default();
    let mut spiller = WindowSpiller::partitioned(staging.into(), window_len, markdup, true);
    let mut record = RecordBuf::default();
    let mut stats = ReadStats::default();
    while calibration.read_record_buf(header, &mut record)? != 0 {
        stats.observe(&record);
        spill(
            &mut spiller,
            header,
            &mut calibration_stats,
            &mut record,
            markdup.then_some(0),
        )?;
    }
    ensure!(
        Some(calibration_stats.primary) == calibrated_pairs.checked_mul(2),
        "wrong calibration BAM primary count"
    );
    let mut counts = BTreeMap::new();
    for window in spiller.finish()? {
        let mut output = OpenOptions::new()
            .read(true)
            .write(true)
            .open(window.path)?;
        let len = check_eof(&mut output)?;
        output.set_len(len)?;
        counts.insert(window.id, window.records);
    }
    let header_bytes = compressed_header(header)?;
    let mut bases = calibration_stats.mapped_bases;
    let mut reads = calibration_stats.mapped_reads;
    for (id, &pairs) in pair_counts.iter().enumerate() {
        let mut input = File::open(root.join("aligned").join(format!("{id:08}.bam")))?;
        let index = open_archive(&mut input, header, pairs, id, window_len, markdup)?;
        bases = bases
            .checked_add(index.stats.mapped_bases)
            .context("mapped base count overflow")?;
        reads = reads
            .checked_add(index.stats.mapped_reads)
            .context("mapped read count overflow")?;
        stats
            .records
            .checked_add(index.stats.records)
            .context("alignment record count overflow")?;
        if let Some(placed) = &index.stats.placed {
            stats.merge(placed);
        } else if index.stats.records != index.stats.unplaced {
            let start = input.stream_position()?;
            let placed = archive_stats(&mut input, header, &index, id, window_len, markdup)?;
            stats.merge(&placed);
            input.seek(SeekFrom::Start(start))?;
        }
        stats.records += index.stats.unplaced;
        stats.primary += index.stats.unplaced_primary;
        for fragment in index.fragments {
            let count = counts.entry(fragment.id).or_insert(0);
            let mut output = OpenOptions::new()
                .append(true)
                .create_new(*count == 0)
                .open(window_path(staging, fragment.id))?;
            if *count == 0 {
                output.write_all(&header_bytes)?;
            }
            copy_exact(&mut input, &mut output, fragment.bytes)?;
            *count = count
                .checked_add(fragment.records)
                .context("merged window record count overflow")?;
        }
    }
    let mut windows = Vec::with_capacity(counts.len());
    for (id, records) in counts {
        let path = window_path(staging, id);
        OpenOptions::new()
            .append(true)
            .open(&path)?
            .write_all(&BGZF_EOF)?;
        windows.push(SpilledWindow::temporary(id, path, records, window_len));
    }
    if markdup {
        let target = staging.join("coordinate");
        fs::create_dir(&target)?;
        windows =
            mark_duplicates_and_rebucket(header, &windows, target, window_len, Some(&mut stats))?;
    }
    Ok((
        windows,
        bases.checked_div(reads).map(usize::try_from).transpose()?,
        stats,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles_core::Position;
    use sam::alignment::io::Write as _;
    use sam::alignment::record::{
        Flags,
        cigar::{Op, op::Kind},
    };
    use sam::alignment::record_buf::{Cigar, Sequence};
    use sam::header::record::value::{Map, map::ReferenceSequence};

    fn header() -> sam::Header {
        sam::Header::builder()
            .add_reference_sequence(
                "chrA",
                Map::<ReferenceSequence>::new(300.try_into().unwrap()),
            )
            .build()
    }

    fn mapped(name: &str, position: usize, n: usize) -> RecordBuf {
        RecordBuf::builder()
            .set_name(name.as_bytes())
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::new(position).unwrap())
            .set_cigar(Cigar::from(vec![Op::new(Kind::Match, n)]))
            .set_sequence(Sequence::from(vec![b'A'; n]))
            .build()
    }

    #[test]
    fn fragments_merge_across_shards_in_original_order() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let root = tmp.path();
        fs::create_dir(root.join("aligned"))?;
        let header = header();
        let mut prefix = bam::io::Writer::new(File::create(root.join("calibration.bam"))?);
        prefix.write_header(&header)?;
        for pos in [1, 102] {
            prefix.write_alignment_record(&header, &mapped("prefix", pos, 4))?;
        }
        prefix.try_finish()?;
        for id in [1, 0] {
            let name = format!("shard{id}");
            let mut writer = WindowArchiveWriter::new(&header, root, 100, false, id)?;
            let mut skipped = RecordBuf::builder().set_flags(Flags::UNMAPPED).build();
            for (p, len) in [(105, 8), (2, 12), (102, 4)] {
                writer.append(&mut mapped(&name, p, len))?;
            }
            writer.append(&mut skipped)?;
            let path = root.join(format!("aligned/{id:08}.bam"));
            writer.finish(File::create(&path)?)?;
            validate(&mut File::open(&path)?, &header, 2, id, 100, false)?;
            assert!(validate(&mut File::open(&path)?, &header, 1, id, 100, false).is_err());
            assert!(validate(&mut File::open(&path)?, &header, 2, id, 100, true).is_err());
        }
        let path = root.join("aligned/00000000.bam");
        let mut input = File::open(&path)?;
        let mut index = open_archive(&mut input, &header, 2, 0, 100, false)?;
        assert!(index.stats.placed.take().is_some());
        let mut payload = Vec::new();
        input.read_to_end(&mut payload)?;
        let mut legacy = header.clone();
        legacy
            .comments_mut()
            .push(format!("{INDEX_PREFIX}{}", serde_json::to_string(&index)?).into());
        let mut file = File::create(&path)?;
        file.write_all(&compressed_header(&legacy)?)?;
        file.write_all(&payload)?;
        drop(file);
        validate(&mut File::open(&path)?, &header, 2, 0, 100, false)?;
        let staging = tempfile::tempdir_in(root)?;
        let (windows, mean, stats) = merge(root, &[2, 2], 1, staging.path(), &header, 100, false)?;
        assert_eq!(mean, Some(7));
        assert_eq!(stats.records, 10);
        assert_eq!(stats.primary, 10);
        assert_eq!(stats.mapped_reads, 8);
        let summary = stats.summary(21);
        assert_eq!(summary["filtering"]["unmapped"], 2);
        assert_eq!(summary["filtering"]["below_min_mq"], 8);
        assert_eq!(summary["alignment"]["mapq_histogram"]["20"], 8);
        assert_eq!(windows.len(), 2);
        let (merged_header, reads) = windows[0].load()?;
        assert_eq!(merged_header, header);
        let names: Vec<&[u8]> = reads.iter().map(|r| r.name().unwrap().as_ref()).collect();
        assert_eq!(names, [b"prefix", b"shard0", b"shard1"]);
        assert_eq!(windows[1].load()?.1.len(), 5);
        Ok(())
    }

    #[test]
    fn validation_checks_partition_against_record_and_requires_terminator() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let path = tmp.path().join("aligned.bam");
        let expected = header();
        let mut writer = WindowArchiveWriter::new(&expected, tmp.path(), 100, true, 3)?;
        writer.append(&mut mapped("x", 27, 12))?;
        writer.append(&mut mapped("y", 29, 12))?;
        writer.finish(File::create(&path)?)?;
        let mut input = File::open(&path)?;
        validate(&mut input, &expected, 1, 3, 100, true)?;
        let mut index = open_archive(&mut input, &expected, 1, 3, 100, true)?;
        let mut payload = Vec::new();
        input.read_to_end(&mut payload)?;
        index.fragments[0].id.1 = 1;
        let mut altered = expected.clone();
        altered
            .comments_mut()
            .push(format!("{INDEX_PREFIX}{}", serde_json::to_string(&index)?).into());
        let damaged = tmp.path().join("wrong-window.bam");
        let mut out = File::create(&damaged)?;
        out.write_all(&compressed_header(&altered)?)?;
        out.write_all(&payload)?;
        drop(out);
        assert!(validate(&mut File::open(damaged)?, &expected, 1, 3, 100, true).is_err());
        drop(input);
        let len = fs::metadata(&path)?.len();
        OpenOptions::new()
            .write(true)
            .open(&path)?
            .set_len(len - 1)?;
        assert!(validate(&mut File::open(path)?, &expected, 1, 3, 100, true).is_err());
        Ok(())
    }
}
