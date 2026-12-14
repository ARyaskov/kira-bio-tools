//! Windowed execution for the fused `solid` pipeline.
//!
//! Alignments are spilled, as they are produced, into one temporary BAM per
//! reference window; each window is then loaded, sorted, deduplicated and called
//! on its own, so peak memory is one window's depth instead of the whole run.
//!
//! Two boundary problems have to be handled explicitly, because both fail
//! silently:
//!
//! * **Pileup coverage.** A read starting just before a window boundary still
//!   covers positions after it. Every record is therefore written to each window
//!   its reference span touches, and a window only *emits* calls inside its own
//!   coordinate range — so the extra copies add coverage without double-counting
//!   sites.
//!
use std::collections::BTreeMap;
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use noodles_bam as bam;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::io::Write as _;
use noodles_sam::alignment::record::{
    cigar::{Op, op::Kind},
    data::field::Tag,
};
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::{self as sam, Header};
use rayon::prelude::*;

use super::solid::spill_order;
use crate::bam::pileup::{LiveRead, build_live_from_cram};

/// Identifies one reference window: `(reference id, window index)`.
pub type WindowId = (usize, u32);

pub(super) const BGZF_EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

const MAX_OPEN_SPILL_WRITERS: usize = 128;

/// Writes alignment records into per-window temporary BAMs. Writers are opened
/// lazily, so only windows that receive reads get a file.
pub struct WindowSpiller {
    dir: PathBuf,
    window_len: u32,
    mode: SpillMode,
    writers: BTreeMap<WindowId, OpenWindow>,
    write_order: u64,
    contents: BTreeMap<WindowId, WindowContents>,
    unplaced_count: u64,
    write_header: bool,
}

enum SpillMode {
    Coverage { keep_mate_context: bool },
    DuplicateAnchors,
    StartPositions,
}

#[derive(Default)]
struct WindowContents {
    records: u64,
    has_coverage: bool,
}

struct OpenWindow {
    writer: BamFileWriter,
    last_write: u64,
}

/// `bam::io::Writer` wraps the sink in a BGZF writer, so the concrete type is
/// one layer deeper than the file it is built from.
type BamFileWriter = bam::io::Writer<noodles_bgzf::io::Writer<BufWriter<File>>>;

pub(super) fn window_path(dir: &Path, id: WindowId) -> PathBuf {
    dir.join(format!("w_{}_{}.bam", id.0, id.1))
}

fn finish_writer(writer: BamFileWriter) -> Result<()> {
    writer
        .into_inner()
        .finish()?
        .into_inner()
        .map_err(|e| anyhow::anyhow!("flush window spill: {e}"))?;
    Ok(())
}

fn unclipped_end<E>(
    start: usize,
    reverse: bool,
    cigar: impl Iterator<Item = std::result::Result<Op, E>>,
) -> Option<i64> {
    let mut reference_span = 0_i64;
    let mut trailing = 0_i64;
    let mut leading = 0_i64;
    let mut leading_clips = true;
    let mut last = None;
    for op in cigar {
        let op = op.ok()?;
        let len = op.len() as i64;
        if !(1..1 << 28).contains(&len) {
            return None;
        }
        if matches!(op.kind(), Kind::SoftClip | Kind::HardClip) {
            if leading_clips {
                if last == Some(Kind::SoftClip) && op.kind() == Kind::HardClip {
                    return None;
                }
                leading = leading.checked_add(len)?;
            } else {
                if last == Some(Kind::HardClip) && op.kind() == Kind::SoftClip {
                    return None;
                }
                trailing = trailing.checked_add(len)?;
            }
        } else {
            if trailing != 0 {
                return None;
            }
            leading_clips = false;
            if op.kind().consumes_reference() {
                reference_span = reference_span.checked_add(len)?;
            }
        }
        last = Some(op.kind());
    }
    if reference_span == 0 {
        return None;
    }
    let start = i64::try_from(start).ok()?;
    if reverse {
        start.checked_add(reference_span - 1)?.checked_add(trailing)
    } else {
        start.checked_sub(leading)
    }
}

type ReadEnd = (usize, i64, bool);

pub(super) struct DuplicateCandidate {
    pub key: (ReadEnd, Option<ReadEnd>),
    pub mate_score: u32,
}

pub(super) fn duplicate_candidate(rec: &RecordBuf) -> Result<Option<DuplicateCandidate>> {
    let flags = rec.flags();
    if flags.is_unmapped() || flags.is_secondary() || flags.is_supplementary() || flags.is_qc_fail()
    {
        return Ok(None);
    }
    let id = rec
        .reference_sequence_id()
        .context("markdup: missing reference")?;
    let start = rec.alignment_start().context("markdup: missing position")?;
    let own_end = unclipped_end(
        start.get(),
        flags.is_reverse_complemented(),
        rec.cigar()
            .as_ref()
            .iter()
            .copied()
            .map(Ok::<_, std::convert::Infallible>),
    )
    .context("markdup: invalid read CIGAR")?;
    let own = (id, own_end, flags.is_reverse_complemented());
    if !flags.is_segmented() || flags.is_mate_unmapped() {
        return Ok(Some(DuplicateCandidate {
            key: (own, None),
            mate_score: 0,
        }));
    }
    let name = rec
        .name()
        .filter(|n| !n.is_empty())
        .context("markdup: a mapped pair requires a read name")?;
    let mate_id = rec
        .mate_reference_sequence_id()
        .with_context(|| format!("markdup: missing mate reference for {name}"))?;
    let mate_start = rec
        .mate_alignment_start()
        .with_context(|| format!("markdup: missing mate position for {name}"))?;
    let mate_end = match rec.data().get(&Tag::MATE_CIGAR) {
        Some(Value::String(mc)) => unclipped_end(
            mate_start.get(),
            flags.is_mate_reverse_complemented(),
            sam::record::Cigar::new(mc.as_ref()).iter(),
        ),
        _ => None,
    }
    .with_context(|| format!("markdup: missing or invalid MC tag for {name}"))?;
    let mate_score = rec
        .data()
        .get(&Tag::new(b'm', b's'))
        .and_then(Value::as_int)
        .and_then(|score| u32::try_from(score).ok())
        .with_context(|| format!("markdup: missing or invalid ms tag for {name}"))?;
    let mate = (mate_id, mate_end, flags.is_mate_reverse_complemented());
    Ok(Some(DuplicateCandidate {
        key: (own.min(mate), Some(own.max(mate))),
        mate_score,
    }))
}

pub(super) fn partition_id(rec: &RecordBuf, window_len: u32, markdup: bool) -> Result<WindowId> {
    let (reference, pos) = if markdup && let Some(candidate) = duplicate_candidate(rec)? {
        let (reference, pos, _) = candidate.key.0;
        (reference, pos.saturating_sub(1).max(0) as usize)
    } else {
        let reference = rec
            .reference_sequence_id()
            .context("missing window reference")?;
        let start = rec.alignment_start().context("missing window position")?;
        (reference, start.get() - 1)
    };
    Ok((reference, (pos / window_len as usize) as u32))
}

impl WindowSpiller {
    pub fn new(dir: PathBuf, window_len: u32) -> Self {
        Self::with_mate_context(dir, window_len, true)
    }

    pub(super) fn with_mate_context(
        dir: PathBuf,
        window_len: u32,
        keep_mate_context: bool,
    ) -> Self {
        Self {
            dir,
            window_len,
            mode: SpillMode::Coverage { keep_mate_context },
            writers: BTreeMap::new(),
            write_order: 0,
            contents: BTreeMap::new(),
            unplaced_count: 0,
            write_header: true,
        }
    }

    pub(super) fn with_duplicate_anchors(dir: PathBuf, window_len: u32) -> Self {
        Self {
            mode: SpillMode::DuplicateAnchors,
            ..Self::with_mate_context(dir, window_len, false)
        }
    }

    pub(super) fn with_start_positions(dir: PathBuf, window_len: u32) -> Self {
        Self {
            mode: SpillMode::StartPositions,
            ..Self::with_mate_context(dir, window_len, false)
        }
    }

    pub(super) fn partitioned(
        dir: PathBuf,
        window_len: u32,
        markdup: bool,
        write_header: bool,
    ) -> Self {
        let mut spiller = if markdup {
            Self::with_duplicate_anchors(dir, window_len)
        } else {
            Self::with_start_positions(dir, window_len)
        };
        spiller.write_header = write_header;
        spiller
    }

    /// Spill one record into every window that needs it.
    pub fn push(&mut self, header: &Header, rec: &RecordBuf) -> Result<()> {
        let (Some(ref_id), Some(start)) = (rec.reference_sequence_id(), rec.alignment_start())
        else {
            self.unplaced_count += 1;
            return Ok(());
        };

        let start = usize::from(start) - 1;
        let wlen = self.window_len as usize;
        let keep_mate_context = match self.mode {
            SpillMode::Coverage { keep_mate_context } => keep_mate_context,
            SpillMode::DuplicateAnchors | SpillMode::StartPositions => {
                let markdup = matches!(self.mode, SpillMode::DuplicateAnchors);
                let id = partition_id(rec, self.window_len, markdup)?;
                return self.write_to_window(header, rec, id, true);
            }
        };
        let span = rec
            .cigar()
            .as_ref()
            .iter()
            .filter(|op| op.kind().consumes_reference())
            .map(|op| op.len())
            .sum::<usize>();
        let mut end = start + span.max(1);
        let first_covered = start / wlen;
        let last_covered = (end - 1) / wlen;
        // `end` is exclusive, so a record ending exactly on a boundary does not
        // reach into the next window.

        // Keep both mates of a template together so the dedup pass ranks them
        // against the same population.
        let mut template = start;
        if keep_mate_context
            && rec.mate_reference_sequence_id() == Some(ref_id)
            && let Some(mp) = rec.mate_alignment_start()
        {
            let mate_start = usize::from(mp) - 1;
            template = template.min(mate_start);
            end = end.max(mate_start.saturating_add(end - start));
            end = end.max(template.saturating_add(rec.template_length().unsigned_abs() as usize));
        }
        let template_window = template / wlen;

        let lo = first_covered.min(template_window);
        let hi = (end - 1) / wlen;
        for w in lo..=hi {
            self.write_to_window(
                header,
                rec,
                (ref_id, w as u32),
                (first_covered..=last_covered).contains(&w),
            )?;
        }
        Ok(())
    }

    fn write_to_window(
        &mut self,
        header: &Header,
        rec: &RecordBuf,
        id: WindowId,
        has_coverage: bool,
    ) -> Result<()> {
        if !self.writers.contains_key(&id) {
            if self.writers.len() >= MAX_OPEN_SPILL_WRITERS {
                let (&old, _) = self
                    .writers
                    .iter()
                    .min_by_key(|(_, window)| window.last_write)
                    .unwrap();
                finish_writer(self.writers.remove(&old).unwrap().writer)?;
            }
            let path = window_path(&self.dir, id);
            let existing = self.contents.contains_key(&id);
            let mut file = OpenOptions::new()
                .create(true)
                .truncate(!existing)
                .read(true)
                .write(true)
                .open(&path)?;
            if existing {
                let len = file.metadata()?.len();
                let mut eof = [0; 28];
                file.seek(SeekFrom::End(-28))?;
                file.read_exact(&mut eof)?;
                if eof != BGZF_EOF {
                    anyhow::bail!("window spill has no BGZF terminator");
                }
                file.set_len(len - 28)?;
                file.seek(SeekFrom::End(0))?;
            }
            let mut writer = bam::io::Writer::new(BufWriter::with_capacity(1 << 16, file));
            if !existing && self.write_header {
                writer.write_header(header).context("write spill header")?;
            }
            self.writers.insert(
                id,
                OpenWindow {
                    writer,
                    last_write: 0,
                },
            );
        }
        let open = self
            .writers
            .get_mut(&id)
            .expect("window has an open writer");
        open.last_write = self.write_order;
        self.write_order += 1;
        open.writer
            .write_alignment_record(header, rec as &dyn sam::alignment::Record)
            .context("write window record")?;
        let window = self.contents.entry(id).or_default();
        window.records += 1;
        window.has_coverage |= has_coverage;
        Ok(())
    }

    pub fn unplaced_records(&self) -> u64 {
        self.unplaced_count
    }

    /// Flush every writer and return the populated windows in coordinate order.
    pub fn finish(self) -> Result<Vec<SpilledWindow>> {
        self.finish_windows(false)
    }

    pub(super) fn finish_covered(self) -> Result<Vec<SpilledWindow>> {
        self.finish_windows(true)
    }

    fn finish_windows(mut self, only_covered: bool) -> Result<Vec<SpilledWindow>> {
        for (_, w) in std::mem::take(&mut self.writers) {
            finish_writer(w.writer)?;
        }
        let dir = self.dir.clone();
        let window_len = self.window_len;
        Ok(self
            .contents
            .iter()
            .filter(|(_, window)| !only_covered || window.has_coverage)
            .map(|(&id, window)| SpilledWindow {
                id,
                path: window_path(&dir, id),
                records: window.records,
                window_len,
                remove_after_read: true,
            })
            .collect())
    }
}

/// One populated window on disk.
#[derive(Clone, Debug)]
pub struct SpilledWindow {
    pub id: WindowId,
    pub path: PathBuf,
    pub records: u64,
    window_len: u32,
    remove_after_read: bool,
}

impl SpilledWindow {
    pub(super) fn temporary(id: WindowId, path: PathBuf, records: u64, window_len: u32) -> Self {
        Self {
            id,
            path,
            records,
            window_len,
            remove_after_read: true,
        }
    }
    pub(super) fn from_export(id: WindowId, path: PathBuf, records: u64, window_len: u32) -> Self {
        Self {
            id,
            path,
            records,
            window_len,
            remove_after_read: false,
        }
    }

    /// Window width in bases.
    pub fn window_len(&self) -> usize {
        self.window_len as usize
    }

    /// The reference range this window is responsible for emitting, formatted as
    /// mpileup's `-r` expects (1-based, inclusive).
    pub fn region_spec(&self, header: &Header) -> Option<String> {
        let (ref_id, widx) = self.id;
        let (name, seq) = header.reference_sequences().get_index(ref_id)?;
        let len = usize::from(seq.length());
        let start = widx as usize * self.window_len as usize;
        if start >= len {
            return None;
        }
        let end = ((widx as usize + 1) * self.window_len as usize).min(len);
        Some(format!("{name}:{}-{end}", start + 1))
    }

    /// Read this window's records back.
    pub fn load(&self) -> Result<(Header, Vec<RecordBuf>)> {
        let mut records = Vec::new();
        records.try_reserve_exact(usize::try_from(self.records)?)?;
        let header = self.visit_records(None, |record| {
            records.push(std::mem::take(record));
            Ok(())
        })?;
        Ok((header, records))
    }

    pub(super) fn sorted_spans(&self) -> Result<Vec<(u32, u32)>> {
        use noodles_sam::alignment::Record as _;
        let mut reader = bam::io::Reader::new(File::open(&self.path)?);
        reader.read_header()?;
        let mut record = bam::Record::default();
        let mut spans = Vec::new();
        spans.try_reserve_exact(usize::try_from(self.records)?)?;
        while reader.read_record(&mut record)? > 0 {
            let start = record
                .alignment_start()
                .transpose()?
                .context("missing window record start")?;
            let end = record
                .alignment_end()
                .transpose()?
                .context("missing window record end")?;
            spans.push((
                u32::try_from(usize::from(start))?,
                u32::try_from(usize::from(end))?,
            ));
        }
        anyhow::ensure!(
            spans.len() as u64 == self.records,
            "wrong record count in {}",
            self.path.display()
        );
        spans.sort_unstable();
        Ok(spans)
    }

    pub(super) fn load_pileup(
        &self,
        starts: Option<(u64, u64)>,
        marked: bool,
        report_timing: bool,
    ) -> Result<(Header, Vec<LiveRead>)> {
        let started = report_timing.then(std::time::Instant::now);
        let total = usize::try_from(self.records)?;
        let width = u64::from(self.window_len);
        let first = u64::from(self.id.1) * width + 1;
        let overlap = starts.map_or(width, |(lo, hi)| {
            (first + width)
                .min(hi.saturating_add(1))
                .saturating_sub(first.max(lo))
        });
        let reserve = if overlap * 4 >= width * 3 {
            total
        } else {
            (u128::from(self.records) * u128::from(overlap) / u128::from(width)) as usize
        };
        let mut reads = Vec::new();
        let mut order = Vec::new();
        reads.try_reserve_exact(reserve)?;
        order.try_reserve_exact(reserve)?;
        let header = self.visit_records(starts, |record| {
            if let Some(read) = build_live_from_cram(record, 0) {
                let index = reads.len();
                if index == reads.capacity() {
                    let additional = total.saturating_sub(index).min(index.max(4));
                    reads.try_reserve_exact(additional)?;
                    order.try_reserve_exact(additional)?;
                }
                let ordinal = if marked { spill_order(record) } else { 0 };
                order.push((
                    read.ref_start,
                    record.flags().is_reverse_complemented(),
                    ordinal,
                    index,
                ));
                reads.push(read);
            }
            Ok(())
        })?;
        if let Some(start) = started {
            eprintln!(
                "[KIRA_SOLID] Window BAM load: {:.3}s",
                start.elapsed().as_secs_f64()
            );
        }
        let started = report_timing.then(std::time::Instant::now);
        order.par_sort_unstable();
        for start in 0..order.len() {
            let mut current = start;
            loop {
                let source = std::mem::replace(&mut order[current].3, current);
                if source == start {
                    break;
                }
                reads.swap(current, source);
                current = source;
            }
        }
        if let Some(start) = started {
            eprintln!(
                "[KIRA_SOLID] Window pileup sort: {:.3}s",
                start.elapsed().as_secs_f64()
            );
        }
        Ok((header, reads))
    }

    fn visit_records(
        &self,
        starts: Option<(u64, u64)>,
        mut visit: impl FnMut(&mut RecordBuf) -> Result<()>,
    ) -> Result<Header> {
        let file = File::open(&self.path)
            .with_context(|| format!("open window spill {}", self.path.display()))?;
        let mut reader = bam::io::Reader::new(file);
        let header = reader.read_header().context("read spill header")?;
        let first = u64::from(self.id.1) * u64::from(self.window_len) + 1;
        let full = starts
            .is_none_or(|(lo, hi)| lo <= first && hi >= first + u64::from(self.window_len) - 1);
        let mut count = 0u64;
        let mut rec = RecordBuf::default();
        while reader
            .read_record_buf(&header, &mut rec)
            .context("read spill record")?
            != 0
        {
            count += 1;
            anyhow::ensure!(
                count <= self.records,
                "too many records in spill {}",
                self.path.display()
            );
            if !self.remove_after_read {
                let start_window = rec
                    .alignment_start()
                    .map(|start| (usize::from(start) - 1) / self.window_len());
                anyhow::ensure!(
                    rec.reference_sequence_id() == Some(self.id.0)
                        && start_window == Some(self.id.1 as usize),
                    "record lies outside exported window {:?}",
                    self.id
                );
            }
            if full
                || starts.is_some_and(|(lo, hi)| {
                    rec.alignment_start()
                        .is_some_and(|p| (lo..=hi).contains(&(usize::from(p) as u64)))
                })
            {
                visit(&mut rec)?;
            }
        }
        anyhow::ensure!(
            count == self.records,
            "wrong record count in spill {}",
            self.path.display()
        );
        Ok(header)
    }

    pub fn remove(&self) {
        if self.remove_after_read {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

/// Choose a directory for the spill files.
pub fn resolve_tmpdir(explicit: Option<&Path>, output: &Path) -> PathBuf {
    match explicit {
        Some(d) => d.to_path_buf(),
        None => output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from(".")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles_sam::alignment::record::cigar::{Op, op::Kind};
    use noodles_sam::alignment::record_buf::Cigar;
    use noodles_sam::header::record::value::{Map, map::ReferenceSequence};
    use std::num::NonZeroUsize;

    fn header() -> Header {
        Header::builder()
            .add_reference_sequence(
                "chrA",
                Map::<ReferenceSequence>::new(NonZeroUsize::new(1000).unwrap()),
            )
            .build()
    }

    fn rec(start: usize, len: usize, mate: Option<usize>) -> RecordBuf {
        let mut b = RecordBuf::builder()
            .set_name(format!("r{start}").as_bytes())
            .set_reference_sequence_id(0)
            .set_alignment_start(noodles_core::Position::new(start + 1).unwrap())
            .set_cigar(Cigar::from(vec![Op::new(Kind::Match, len)]));
        if let Some(m) = mate {
            b = b
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(noodles_core::Position::new(m + 1).unwrap());
        }
        b.build()
    }

    fn windows_touched(window_len: u32, r: &RecordBuf) -> Vec<u32> {
        let dir = tempfile::tempdir().unwrap();
        let mut s = WindowSpiller::new(dir.path().to_path_buf(), window_len);
        s.push(&header(), r).unwrap();
        s.finish().unwrap().iter().map(|w| w.id.1).collect()
    }

    #[test]
    fn a_read_inside_one_window_is_written_once() {
        assert_eq!(windows_touched(100, &rec(10, 20, None)), [0]);
    }

    /// A read overlapping the boundary must reach the next window, or coverage
    /// there silently drops.
    #[test]
    fn a_read_spanning_a_boundary_reaches_both_windows() {
        assert_eq!(windows_touched(100, &rec(90, 20, None)), [0, 1]);
    }

    #[test]
    fn start_spill_stores_a_crossing_read_only_once() {
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::with_start_positions(dir.path().to_path_buf(), 100);
        spiller.push(&header(), &rec(90, 20, None)).unwrap();
        let windows = spiller.finish_covered().unwrap();
        assert_eq!(windows.len(), 1);
        assert_eq!((windows[0].id, windows[0].records), ((0, 0), 1));
    }

    #[test]
    fn pileup_window_preserves_strand_and_spill_order_for_tied_starts() {
        use super::super::solid::{SPILL_ORDER_HIGH, SPILL_ORDER_LOW};
        use noodles_sam::alignment::record::Flags;

        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::with_start_positions(dir.path().to_owned(), 100);
        for (id, (pos, reverse, ordinal)) in [
            (30, false, 0u64),
            (15, true, 7),
            (15, false, 1 << 32),
            (5, false, 6),
            (15, false, 4),
            (15, true, 2),
        ]
        .into_iter()
        .enumerate()
        {
            let mut record = rec(pos, 4, None);
            *record.flags_mut() = if reverse {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            };
            *record.sequence_mut() = b"ACGT".to_vec().into();
            *record.quality_scores_mut() = vec![30; 4].into();
            record
                .data_mut()
                .insert(Tag::EDIT_DISTANCE, Value::from(id as u8));
            record
                .data_mut()
                .insert(SPILL_ORDER_LOW, Value::from(ordinal as u32));
            record
                .data_mut()
                .insert(SPILL_ORDER_HIGH, Value::from((ordinal >> 32) as u32));
            spiller.push(&header(), &record).unwrap();
        }
        let windows = spiller.finish().unwrap();
        let ordered_ids = |range, marked| {
            let (_, reads) = windows[0].load_pileup(range, marked, false).unwrap();
            reads.iter().map(|read| read.nm).collect::<Vec<_>>()
        };
        assert_eq!(ordered_ids(None, false), [3, 2, 4, 1, 5, 0]);
        assert_eq!(ordered_ids(Some((16, 16)), true), [4, 2, 5, 1]);
    }

    #[test]
    fn duplicate_anchors_group_differently_clipped_reads() {
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::with_duplicate_anchors(dir.path().to_path_buf(), 100);
        let mut unclipped = rec(95, 30, None);
        let mut clipped = rec(105, 20, None);
        *unclipped.flags_mut() = sam::alignment::record::Flags::empty();
        *clipped.flags_mut() = sam::alignment::record::Flags::empty();
        *clipped.cigar_mut() =
            Cigar::from(vec![Op::new(Kind::SoftClip, 10), Op::new(Kind::Match, 20)]);
        spiller.push(&header(), &unclipped).unwrap();
        spiller.push(&header(), &clipped).unwrap();
        let windows = spiller.finish_covered().unwrap();
        assert_eq!(windows.len(), 1);
        assert_eq!((windows[0].id, windows[0].records), ((0, 0), 2));
    }

    #[test]
    fn duplicate_anchors_use_mate_cigar_and_reference() {
        use noodles_sam::alignment::record::Flags;

        let mut forward = rec(400, 36, Some(75));
        *forward.reference_sequence_id_mut() = Some(1);
        *forward.flags_mut() = Flags::SEGMENTED | Flags::MATE_REVERSE_COMPLEMENTED;
        forward
            .data_mut()
            .insert(Tag::MATE_CIGAR, Value::String("23M8D2H".into()));

        let mut reverse = rec(75, 23, Some(400));
        *reverse.mate_reference_sequence_id_mut() = Some(1);
        *reverse.flags_mut() = Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED;
        *reverse.cigar_mut() = Cigar::from(vec![
            Op::new(Kind::Match, 23),
            Op::new(Kind::Deletion, 8),
            Op::new(Kind::HardClip, 2),
        ]);

        reverse
            .data_mut()
            .insert(Tag::MATE_CIGAR, Value::String("36M".into()));
        for rec in [&mut forward, &mut reverse] {
            rec.data_mut()
                .insert(Tag::new(b'm', b's'), Value::from(120));
            assert_eq!(
                duplicate_candidate(rec).unwrap().unwrap().key.0,
                (0, 108, true)
            );
        }
    }

    #[test]
    fn a_read_ending_exactly_on_the_boundary_stays_in_one_window() {
        // [80, 100) touches window 0 only; `end` is exclusive.
        assert_eq!(windows_touched(100, &rec(80, 20, None)), [0]);
    }

    /// Mates that straddle a boundary must both be present in the leftmost
    /// window so duplicate marking ranks them against the same population.
    #[test]
    fn mates_straddling_a_boundary_are_kept_together() {
        // Read at 250 whose mate starts at 90: template window is 0, covered
        // window is 2, so it is written to 0, 1 and 2.
        assert_eq!(windows_touched(100, &rec(250, 20, Some(90))), [0, 1, 2]);
        // The mate itself sits in window 0 already.
        assert_eq!(windows_touched(100, &rec(90, 20, Some(250))), [0, 1, 2]);
    }

    #[test]
    fn distant_mates_only_create_covered_windows_without_mate_context() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::with_mate_context(dir.path().to_path_buf(), 100, false);
        spiller.push(&h, &rec(95, 10, Some(850))).unwrap();
        spiller.push(&h, &rec(850, 20, Some(95))).unwrap();
        let windows = spiller.finish_covered().unwrap();
        let ids: Vec<_> = windows.iter().map(|w| (w.id.1, w.records)).collect();
        assert_eq!(ids, [(0, 1), (1, 1), (8, 1)]);
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 3);
    }

    #[test]
    fn processing_skips_padding_only_windows_but_retains_mates_in_covered_windows() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::new(dir.path().to_path_buf(), 100);
        spiller.push(&h, &rec(95, 10, Some(850))).unwrap();
        spiller.push(&h, &rec(850, 20, Some(95))).unwrap();
        let windows = spiller.finish_covered().unwrap();
        let ids: Vec<_> = windows.iter().map(|w| (w.id.1, w.records)).collect();
        assert_eq!(ids, [(0, 2), (1, 2), (8, 2)]);
        for window in windows {
            let (_, records) = window.load().unwrap();
            let starts: Vec<_> = records
                .iter()
                .map(|record| usize::from(record.alignment_start().unwrap()))
                .collect();
            assert_eq!(starts, [96, 851]);
        }
    }

    #[test]
    fn unplaced_records_are_counted_without_writing_a_file() {
        let dir = tempfile::tempdir().unwrap();
        let mut s = WindowSpiller::new(dir.path().to_path_buf(), 100);
        let unmapped = RecordBuf::builder().set_name(b"u").build();
        s.push(&header(), &unmapped).unwrap();
        assert_eq!(s.unplaced_records(), 1);
        assert!(s.finish().unwrap().is_empty());
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn region_spec_is_one_based_and_clamped_to_the_contig() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut s = WindowSpiller::new(dir.path().to_path_buf(), 400);
        s.push(&h, &rec(10, 20, None)).unwrap();
        s.push(&h, &rec(950, 20, None)).unwrap();
        let ws = s.finish().unwrap();
        assert_eq!(ws[0].region_spec(&h).unwrap(), "chrA:1-400");
        // Last window is clipped to the contig length, not 1200.
        assert_eq!(ws.last().unwrap().region_spec(&h).unwrap(), "chrA:801-1000");
    }

    #[test]
    fn records_round_trip_through_the_spill() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut s = WindowSpiller::new(dir.path().to_path_buf(), 1000);
        for start in [10usize, 40, 700] {
            s.push(&h, &rec(start, 30, None)).unwrap();
        }
        let ws = s.finish().unwrap();
        assert_eq!(ws.len(), 1);
        let (_, loaded) = ws[0].load().unwrap();
        assert_eq!(loaded.len(), 3);
        let starts: Vec<usize> = loaded
            .iter()
            .map(|r| usize::from(r.alignment_start().unwrap()) - 1)
            .collect();
        assert_eq!(starts, [10, 40, 700]);
    }

    #[test]
    fn interleaved_chromosome_windows_keep_their_writers_open() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::with_start_positions(dir.path().to_path_buf(), 10);
        for pass in 0..2 {
            for i in 0..65 {
                spiller.push(&h, &rec(i * 10 + pass, 1, None)).unwrap();
            }
            assert_eq!(spiller.writers.len(), 65);
        }
        for window in spiller.finish().unwrap() {
            let (_, records) = window.load().unwrap();
            assert_eq!(records.len(), 2);
        }
    }

    #[test]
    fn evicted_windows_reopen_without_losing_or_duplicating_records() {
        let h = header();
        let dir = tempfile::tempdir().unwrap();
        let mut spiller = WindowSpiller::new(dir.path().to_path_buf(), 4);
        let count = MAX_OPEN_SPILL_WRITERS + 2;
        for pass in 0..2 {
            for i in 0..count {
                spiller.push(&h, &rec(i * 4 + pass, 1, None)).unwrap();
                assert!(spiller.writers.len() <= MAX_OPEN_SPILL_WRITERS);
            }
        }
        let windows = spiller.finish().unwrap();
        assert_eq!(windows.len(), count);
        for window in windows {
            let (_, records) = window.load().unwrap();
            assert_eq!(records.len(), 2);
            let start = window.id.1 as usize * 4;
            assert_eq!(
                usize::from(records[0].alignment_start().unwrap()) - 1,
                start
            );
            assert_eq!(
                usize::from(records[1].alignment_start().unwrap()) - 1,
                start + 1
            );
        }
    }
}
