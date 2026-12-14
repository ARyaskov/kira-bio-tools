//! Pileup engine: walks sorted reads per sample position by position. Each
//! read keeps a CIGAR cursor that only moves forward, so a pileup pass costs
//! O(read length) per read instead of a CIGAR walk from the start at every
//! position. Per-site buffers are reused across positions.

use anyhow::Result;
use noodles_bam as bam;
use noodles_sam::alignment::record::cigar::op::Kind;
use smallvec::SmallVec;
use std::collections::VecDeque;

use crate::bam::pos_filter::InterestingMap;
use crate::fx::FxHashMap;

/// CIGAR ops, inline for typical short reads (one heap block for long ones).
pub type CigarOps = SmallVec<[(Kind, u32); 8]>;

/// Per-sample observations at one site. Counts are split by strand so
/// ADF/ADR and the strand-bias test can be derived.
#[derive(Default, Clone)]
pub struct SampleSiteCounts {
    pub depth: u32,
    pub base_counts: [u32; 4],
    pub base_quals: [u32; 4],
    /// Forward-strand part of `base_counts`.
    pub fwd_counts: [u32; 4],
    pub mq_sum: u64,
    /// Reads contributing a base here that carry a soft clip (bcftools SCR).
    pub n_softclip: u32,
    /// Per-read `(ACGT index | strand << 4, MAPQ-capped quality)` for the
    /// genotype-likelihood model. `base_counts`/`base_quals` stay raw (for
    /// AD/QS); only this carries the `min(BQ, MAPQ)` cap.
    pub obs: Vec<(u8, u8)>,
    /// Every base observation that passed the quality filter, ACGT and N
    /// alike, as `(index into the live-read slice handed to `emit`, query
    /// index)`; the bcftools layout rebuilds its annotations from these.
    pub obs_src: Vec<(u32, u32)>,
    /// Reads with a base at this position before any quality filter
    /// (bcftools' raw depth, INFO/DP).
    pub raw_depth: u32,
    pub indel_sources: Vec<usize>,
    pub indel_depth: u32,
    pub indel_fwd: u32,
    /// Insertions after this position: (sequence, count, forward count).
    pub ins_alleles: Vec<(String, u32, u32)>,
    /// Deletions after this position: (length, count, forward count).
    pub del_alleles: Vec<(u32, u32, u32)>,
}

impl SampleSiteCounts {
    #[inline]
    pub fn rev_count(&self, i: usize) -> u32 {
        self.base_counts[i].saturating_sub(self.fwd_counts[i])
    }

    /// Reset for the next site, keeping the allocations.
    fn clear(&mut self) {
        self.depth = 0;
        self.base_counts = [0; 4];
        self.base_quals = [0; 4];
        self.fwd_counts = [0; 4];
        self.mq_sum = 0;
        self.n_softclip = 0;
        self.obs.clear();
        self.obs_src.clear();
        self.raw_depth = 0;
        self.indel_sources.clear();
        self.indel_depth = 0;
        self.indel_fwd = 0;
        self.ins_alleles.clear();
        self.del_alleles.clear();
    }
}

#[derive(Default, Clone)]
pub struct PileupSite {
    pub ref_id: usize,
    pub pos: u32,
    pub per_sample: Vec<SampleSiteCounts>,
}

impl PileupSite {
    pub fn total_depth(&self) -> u32 {
        self.per_sample.iter().map(|s| s.depth).sum()
    }

    pub fn aggregated(&self) -> SampleSiteCounts {
        let mut a = SampleSiteCounts::default();
        for s in &self.per_sample {
            a.depth += s.depth;
            for i in 0..4 {
                a.base_counts[i] += s.base_counts[i];
                a.base_quals[i] += s.base_quals[i];
                a.fwd_counts[i] += s.fwd_counts[i];
            }
            a.mq_sum += s.mq_sum;
            a.n_softclip += s.n_softclip;
            a.indel_depth += s.indel_depth;
            a.indel_fwd += s.indel_fwd;
            for (seq, c, f) in &s.ins_alleles {
                if let Some(e) = a.ins_alleles.iter_mut().find(|(s, _, _)| s == seq) {
                    e.1 += c;
                    e.2 += f;
                } else {
                    a.ins_alleles.push((seq.clone(), *c, *f));
                }
            }
            for (len, c, f) in &s.del_alleles {
                if let Some(e) = a.del_alleles.iter_mut().find(|(l, _, _)| l == len) {
                    e.1 += c;
                    e.2 += f;
                } else {
                    a.del_alleles.push((*len, *c, *f));
                }
            }
        }
        a
    }

    /// Prepare for a new site, reusing the per-sample buffers.
    fn reset(&mut self, ref_id: usize, pos: u32, n_samples: usize) {
        self.ref_id = ref_id;
        self.pos = pos;
        self.per_sample
            .resize_with(n_samples, SampleSiteCounts::default);
        for s in &mut self.per_sample {
            s.clear();
        }
    }
}

#[inline]
fn base_to_idx(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
fn is_aligned(k: Kind) -> bool {
    matches!(
        k,
        Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
    )
}

/// One aligned read. Bases and qualities share one allocation; the CIGAR
/// cursor (`cur_*`) only moves forward, so a pileup walk visits every op once.
#[derive(Clone)]
pub struct LiveRead {
    /// Query bases followed by their qualities; shared between clones and
    /// copied on the first write (`Arc::make_mut`), so the parallel runner's
    /// per-chunk copies cost a reference count, not the sequence.
    data: std::sync::Arc<Vec<u8>>,
    len: u32,
    pub cigar_pairs: CigarOps,
    pub ref_start: u32,
    pub ref_end_cached: u32,
    pub ref_id: usize,
    pub mapq: u8,
    pub sample_idx: usize,
    pub flags: u16,
    pub has_softclip: bool,
    /// Hash of the read name, for pairing overlapping mates.
    pub qname_hash: u64,
    qname: Option<std::sync::Arc<[u8]>>,
    /// 0-based start of a mapped mate on the same contig, else `u32::MAX`.
    pub mate_pos: u32,
    /// BAQ has been applied (bcftools realigns a read once, lazily).
    pub realigned: bool,
    overlap_processed: bool,
    fragment_id: u64,
    /// `NM` tag (edit distance), -1 when absent.
    pub nm: i32,
    /// Stored `BQ` tag (BAQ offsets from `samtools calmd`), applied instead
    /// of recomputing BAQ unless `-E`.
    pub bq_tag: Option<Box<[u8]>>,
    pub baq_delta: Option<Box<[u8]>>,
    cur_op: u32,
    cur_r: u32,
    cur_q: u32,
}

impl LiveRead {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        seq: &[u8],
        qual: &[u8],
        cigar: CigarOps,
        ref_start: u32,
        ref_id: usize,
        mapq: u8,
        sample_idx: usize,
        flags: u16,
    ) -> Self {
        let mut data = Vec::with_capacity(seq.len() * 2);
        data.extend_from_slice(seq);
        push_quals(&mut data, qual.iter().copied(), seq.len());
        Self::from_parts(
            data,
            seq.len(),
            cigar,
            ref_start,
            ref_id,
            mapq,
            sample_idx,
            flags,
            0,
            u32::MAX,
        )
    }

    /// Attach mate information (see [`LiveRead::qname_hash`], [`LiveRead::mate_pos`]).
    pub fn with_mate(mut self, qname_hash: u64, mate_pos: u32) -> Self {
        self.qname = None;
        self.qname_hash = qname_hash;
        self.mate_pos = mate_pos;
        self
    }

    fn with_named_mate(mut self, name: Option<&[u8]>, mate_pos: u32) -> Self {
        if let Some(name) = name.filter(|name| !name.is_empty() && *name != b"*") {
            self.qname_hash = khash_qname_hash(name);
            self.mate_pos = mate_pos;
            if self.flags & 0x2 != 0 && mate_pos != u32::MAX {
                self.qname = Some(name.into());
            }
        }
        self
    }

    pub fn with_nm(mut self, nm: i32) -> Self {
        self.nm = nm;
        self
    }

    pub fn with_bq_tag(mut self, bq: Option<Vec<u8>>) -> Self {
        self.bq_tag = bq.map(Vec::into_boxed_slice);
        self
    }

    #[allow(clippy::too_many_arguments)]
    fn from_parts(
        data: Vec<u8>,
        len: usize,
        cigar: CigarOps,
        ref_start: u32,
        ref_id: usize,
        mapq: u8,
        sample_idx: usize,
        flags: u16,
        qname_hash: u64,
        mate_pos: u32,
    ) -> Self {
        let has_softclip = cigar.iter().any(|(k, _)| *k == Kind::SoftClip);
        let ref_end_cached = compute_ref_end(ref_start, &cigar);
        Self {
            data: std::sync::Arc::new(data),
            len: len as u32,
            cigar_pairs: cigar,
            ref_start,
            ref_end_cached,
            ref_id,
            mapq,
            sample_idx,
            flags,
            has_softclip,
            qname_hash,
            qname: None,
            mate_pos,
            realigned: false,
            overlap_processed: false,
            fragment_id: 0,
            nm: -1,
            bq_tag: None,
            baq_delta: None,
            cur_op: 0,
            cur_r: ref_start,
            cur_q: 0,
        }
    }

    /// `(reference position, query index)` of every aligned (M/=/X) base.
    pub fn aligned_positions(&self) -> Vec<(u32, u32)> {
        let mut out = Vec::with_capacity(self.len as usize);
        let (mut r, mut q) = (self.ref_start, 0u32);
        for &(kind, len) in &self.cigar_pairs {
            match kind {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for i in 0..len {
                        out.push((r + i, q + i));
                    }
                    r += len;
                    q += len;
                }
                Kind::Insertion | Kind::SoftClip => q += len,
                Kind::Deletion | Kind::Skip => r += len,
                _ => {}
            }
        }
        out
    }

    #[inline]
    pub fn seq(&self) -> &[u8] {
        &self.data[..self.len as usize]
    }

    #[inline]
    pub fn qual(&self) -> &[u8] {
        &self.data[self.len as usize..]
    }

    /// Bases and mutable qualities (BAQ rewrites qualities in place).
    #[inline]
    pub fn seq_qual_mut(&mut self) -> (&[u8], &mut [u8]) {
        let (s, q) = std::sync::Arc::make_mut(&mut self.data).split_at_mut(self.len as usize);
        (s, q)
    }

    pub fn skip_by_flags(&self) -> bool {
        let f = self.flags;
        let unmapped = f & 0x4 != 0;
        let secondary = f & 0x100 != 0;
        let supplementary = f & 0x800 != 0;
        let duplicate = f & 0x400 != 0;
        let qcfail = f & 0x200 != 0;
        unmapped || secondary || supplementary || duplicate || qcfail
    }

    #[inline]
    pub fn is_reverse(&self) -> bool {
        self.flags & 0x10 != 0
    }

    #[inline]
    pub fn ref_end(&self) -> u32 {
        self.ref_end_cached
    }

    /// Move the cursor to the op covering `ref_pos`; positions only increase.
    #[inline]
    pub fn seek(&mut self, ref_pos: u32) {
        while let Some(&(kind, len)) = self.cigar_pairs.get(self.cur_op as usize) {
            match kind {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    if ref_pos < self.cur_r + len {
                        return;
                    }
                    self.cur_r += len;
                    self.cur_q += len;
                }
                Kind::Deletion | Kind::Skip => {
                    if ref_pos < self.cur_r + len {
                        return;
                    }
                    self.cur_r += len;
                }
                Kind::Insertion | Kind::SoftClip => self.cur_q += len,
                Kind::HardClip | Kind::Pad => {}
            }
            self.cur_op += 1;
        }
    }

    /// Base, quality and query index at `ref_pos` after [`seek`]; `None`
    /// inside a deletion/skip or past the read.
    #[inline]
    fn base_at_cursor(&self, ref_pos: u32) -> Option<(u8, u8, usize)> {
        let &(kind, len) = self.cigar_pairs.get(self.cur_op as usize)?;
        if !is_aligned(kind) || ref_pos < self.cur_r || ref_pos >= self.cur_r + len {
            return None;
        }
        let qi = (self.cur_q + (ref_pos - self.cur_r)) as usize;
        if qi >= self.len as usize {
            return None;
        }
        Some((self.data[qi], self.data[self.len as usize + qi], qi))
    }

    /// The indel that follows `ref_pos` in this read once the engine has
    /// positioned the cursor there (valid inside an `emit` callback).
    pub fn indel_after(&self, ref_pos: u32) -> Option<IndelEvent<'_>> {
        self.indel_after_cursor(ref_pos)
    }

    /// The indel that follows `ref_pos` when it is the last aligned base
    /// before an insertion/deletion op (after [`seek`]).
    #[inline]
    pub(crate) fn indel_after_cursor(&self, ref_pos: u32) -> Option<IndelEvent<'_>> {
        let &(kind, len) = self.cigar_pairs.get(self.cur_op as usize)?;
        if !is_aligned(kind) || ref_pos + 1 != self.cur_r + len {
            return None;
        }
        let &(next, nlen) = self.cigar_pairs.get(self.cur_op as usize + 1)?;
        match next {
            Kind::Insertion => {
                let start = (self.cur_q + len) as usize;
                let end = (start + nlen as usize).min(self.len as usize);
                (start < end).then(|| IndelEvent::Ins(&self.data[start..end]))
            }
            Kind::Deletion => Some(IndelEvent::Del(nlen)),
            _ => None,
        }
    }

    /// Query index range `[s, e)` of the bases spanning reference window
    /// `[w_lo, w_hi)`, including bases the read inserts inside it. `None`
    /// unless the read fully covers the window.
    pub(crate) fn query_span(&self, w_lo: u32, w_hi: u32) -> Option<(usize, usize)> {
        if self.ref_start > w_lo || self.ref_end() < w_hi {
            return None;
        }
        let mut r = self.ref_start;
        let mut q: u32 = 0;
        // Query offset after the last reference-consuming op, so a window
        // ending exactly at the alignment end resolves.
        let mut q_ref_end: u32 = 0;
        let mut qs: Option<u32> = None;
        let mut qe: Option<u32> = None;
        for &(kind, len) in &self.cigar_pairs {
            match kind {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    let r2 = r + len;
                    if qs.is_none() && w_lo >= r && w_lo < r2 {
                        qs = Some(q + (w_lo - r));
                    }
                    if qe.is_none() && w_hi >= r && w_hi < r2 {
                        qe = Some(q + (w_hi - r));
                    }
                    r = r2;
                    q += len;
                    q_ref_end = q;
                }
                Kind::Insertion | Kind::SoftClip => {
                    q += len;
                }
                Kind::Deletion | Kind::Skip => {
                    let r2 = r + len;
                    if qs.is_none() && w_lo >= r && w_lo < r2 {
                        qs = Some(q);
                    }
                    if qe.is_none() && w_hi >= r && w_hi < r2 {
                        qe = Some(q);
                    }
                    r = r2;
                    q_ref_end = q;
                }
                _ => {}
            }
            if qs.is_some() && qe.is_some() {
                break;
            }
        }
        if qe.is_none() && w_hi == self.ref_end() {
            qe = Some(q_ref_end);
        }
        let (s, e) = (qs? as usize, qe? as usize);
        if e <= s || e > self.len as usize {
            return None;
        }
        Some((s, e))
    }

    /// The read's query bases spanning reference window [w_lo, w_hi) (0-based ref coords),
    /// INCLUDING any bases the read inserts inside the window (so a read carrying an
    /// insertion yields a longer substring than a ref-matching read). Returns None unless
    /// the read fully spans the window. Used for local indel realignment.
    pub fn query_window(&self, w_lo: u32, w_hi: u32) -> Option<Vec<u8>> {
        let (s, e) = self.query_span(w_lo, w_hi)?;
        Some(self.seq()[s..e].to_vec())
    }

    /// [`Self::query_window`] with the matching base qualities.
    pub fn query_window_qual(&self, w_lo: u32, w_hi: u32) -> Option<(Vec<u8>, Vec<u8>)> {
        let (s, e) = self.query_span(w_lo, w_hi)?;
        Some((self.seq()[s..e].to_vec(), self.qual()[s..e].to_vec()))
    }
}

/// htslib `tweak_overlap_quality`: where two mates of one fragment cover the
/// same reference base, agreeing bases pool their quality (capped at 200)
/// on one mate and zero the other; disagreeing bases keep 80% of the better
/// one and zero the other. Which mate keeps the pooled quality is decided
/// by a bit of the read-name hash, as htslib does. The fragment then counts
/// once in depth and likelihoods.
pub fn tweak_overlap_quality(a: &mut LiveRead, b: &mut LiveRead) {
    let la = a.len as usize;
    let lb = b.len as usize;
    let a_keeps = a.qname_hash & 1 == 1;
    let mut a_runs = overlap_runs(&a.cigar_pairs, a.ref_start).peekable();
    let mut b_runs = overlap_runs(&b.cigar_pairs, b.ref_start).peekable();
    while let (Some((ka, ra, qa)), Some((kb, rb, qb))) = (a_runs.peek(), b_runs.peek()) {
        let start = ra.start.max(rb.start);
        let end = ra.end.min(rb.end);

        if start < end {
            let n = (end - start) as usize;
            let qa = (qa + (start - ra.start)) as usize;
            let qb = (qb + (start - rb.start)) as usize;
            match (is_aligned(*ka), is_aligned(*kb)) {
                (true, true) => {
                    let n_valid = n.min(la.saturating_sub(qa)).min(lb.saturating_sub(qb));
                    if n_valid == 0 {
                        return;
                    }
                    let ad = std::sync::Arc::make_mut(&mut a.data);
                    let bd = std::sync::Arc::make_mut(&mut b.data);
                    for i in 0..n_valid {
                        let (qa, qb) = (qa + i, qb + i);
                        let (qual_a, qual_b) = (ad[la + qa], bd[lb + qb]);
                        let (out_a, out_b) = if ad[qa].eq_ignore_ascii_case(&bd[qb]) {
                            let pooled = qual_a.saturating_add(qual_b).min(200);
                            if a_keeps { (pooled, 0) } else { (0, pooled) }
                        } else if qual_a > qual_b || (qual_a == qual_b && a_keeps) {
                            (overlap_penalty(qual_a), 0)
                        } else {
                            (0, overlap_penalty(qual_b))
                        };
                        ad[la + qa] = out_a;
                        bd[lb + qb] = out_b;
                    }
                    if n_valid < n {
                        return;
                    }
                }
                (true, false) if *kb == Kind::Deletion => {
                    let data = std::sync::Arc::make_mut(&mut a.data);
                    for quality in &mut data[la + qa..la + qa + n] {
                        *quality = if a_keeps {
                            overlap_penalty(*quality)
                        } else {
                            0
                        };
                    }
                }
                (false, true) if *ka == Kind::Deletion => {
                    let data = std::sync::Arc::make_mut(&mut b.data);
                    for quality in &mut data[lb + qb..lb + qb + n] {
                        *quality = if a_keeps {
                            0
                        } else {
                            overlap_penalty(*quality)
                        };
                    }
                }
                _ => {}
            }
        }

        let advance_a = ra.end <= rb.end;
        let advance_b = rb.end <= ra.end;
        if advance_a {
            a_runs.next();
        }
        if advance_b {
            b_runs.next();
        }
    }
}

fn overlap_penalty(quality: u8) -> u8 {
    (0.8 * f64::from(quality)) as u8
}

fn overlap_runs(
    cigar: &CigarOps,
    ref_start: u32,
) -> impl Iterator<Item = (Kind, std::ops::Range<u32>, u32)> {
    let last_aligned = cigar
        .iter()
        .rposition(|&(kind, len)| is_aligned(kind) && len != 0);
    let (mut reference, mut query) = (ref_start, 0);
    cigar
        .iter()
        .take(last_aligned.map_or(0, |i| i + 1))
        .filter_map(move |&(kind, len)| {
            let query_start = query;
            if is_aligned(kind) || matches!(kind, Kind::Insertion | Kind::SoftClip) {
                query += len;
            }
            if !is_aligned(kind) && !matches!(kind, Kind::Deletion | Kind::Skip) {
                return None;
            }
            let start = reference;
            reference += len;
            (len != 0).then_some((kind, start..reference, query_start))
        })
}

/// Add a read to the live set, first folding it into an overlapping mate
/// that is already there (`bcftools mpileup` default; `-x` disables).
/// Like htslib's `overlap_push`, only proper pairs with a mapped mate on
/// the same contig take part.
fn fold_overlap(live: &mut VecDeque<LiveRead>, lr: &mut LiveRead, fragment_id: &mut u64) {
    if !lr.overlap_processed
        && lr.flags & 0x2 != 0
        && lr.mate_pos != u32::MAX
        && lr.mate_pos <= lr.ref_start
    {
        let mate = live.iter_mut().rev().find(|m| {
            m.sample_idx == lr.sample_idx
                && m.ref_id == lr.ref_id
                && m.qname_hash == lr.qname_hash
                && m.qname == lr.qname
                && m.ref_start == lr.mate_pos
                && m.mate_pos == lr.ref_start
        });
        if let Some(mate) = mate {
            tweak_overlap_quality(mate, lr);
            lr.overlap_processed = true;
            *fragment_id += 1;
            mate.fragment_id = *fragment_id;
            lr.fragment_id = *fragment_id;
        }
    }
}

fn push_live(
    live: &mut VecDeque<LiveRead>,
    mut lr: LiveRead,
    overlaps: bool,
    fragment_id: &mut u64,
) {
    if overlaps {
        fold_overlap(live, &mut lr, fragment_id);
    }
    live.push_back(lr);
}

/// Append `n` qualities, padding with 30 when the record carries fewer.
fn push_quals(data: &mut Vec<u8>, quals: impl Iterator<Item = u8>, n: usize) {
    let before = data.len();
    data.extend(quals.take(n));
    if data.len() - before < n {
        data.resize(before + n, 30);
    }
}

pub enum IndelEvent<'a> {
    Ins(&'a [u8]),
    Del(u32),
}

/// Filters and quality adjustments of one pileup pass.
#[derive(Clone, Copy, Debug)]
pub struct EngineOpts {
    pub min_mq: u8,
    pub min_bq: u8,
    pub skip_indels: bool,
    pub native_indel_counts: bool,
    /// Merge overlapping mates so a fragment counts once.
    pub overlaps: bool,
    /// `--max-BQ`: cap on the (neighbour-adjusted) base quality.
    pub max_bq: Option<u8>,
    /// `--delta-BQ`: a base quality may exceed either neighbour's by at most
    /// this much (`bcf_call_glfgen`).
    pub delta_bq: Option<u8>,
    /// Drop paired reads that are not in a proper pair (bcftools' default;
    /// `-A` keeps them).
    pub skip_orphans: bool,
    /// Record N bases in `obs_src` (bcftools counts them as non-reference).
    pub keep_n: bool,
    /// Emit every site a read spans, even when no base passes the filters
    /// (bcftools writes such records with PL 0).
    pub emit_covered: bool,
    /// htslib's per-file pileup cap (`-d`): a read starting at the current
    /// position is dropped when the file already holds more reads than this,
    /// except the first read at that start.
    pub max_depth: Option<u32>,
    /// Apply kira's built-in flag filter (unmapped, secondary, supplementary,
    /// duplicate, QC-fail); bcftools relies on `--ff` alone.
    pub builtin_flag_skip: bool,
}

impl EngineOpts {
    pub fn new(min_mq: u8, min_bq: u8, skip_indels: bool, overlaps: bool) -> Self {
        Self {
            min_mq,
            min_bq,
            skip_indels,
            native_indel_counts: true,
            overlaps,
            max_bq: None,
            delta_bq: None,
            skip_orphans: false,
            keep_n: false,
            emit_covered: false,
            max_depth: None,
            builtin_flag_skip: true,
        }
    }
}

/// htslib's read-name hash (`__ac_X31_hash_string` then `__ac_Wang_hash`);
/// its lowest bit decides which overlapping mate keeps the pooled quality.
pub fn khash_qname_hash(name: &[u8]) -> u64 {
    let mut h: u32 = 0;
    for (i, &c) in name.iter().enumerate() {
        if c == 0 {
            break;
        }
        h = if i == 0 {
            c as u32
        } else {
            (h << 5).wrapping_sub(h).wrapping_add(c as u32)
        };
    }
    let mut key = h;
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key as u64
}

/// Base quality at `qi` after the `--delta-BQ` neighbour rule and the
/// `--max-BQ` cap (`bcf_call_glfgen`).
#[inline]
pub fn adjusted_baseq(qual: &[u8], qi: usize, delta: Option<u8>, max: Option<u8>) -> u8 {
    let mut q = qual[qi];
    if let Some(d) = delta {
        if qi > 0 {
            q = q.min(qual[qi - 1].saturating_add(d));
        }
        if qi + 1 < qual.len() {
            q = q.min(qual[qi + 1].saturating_add(d));
        }
    }
    if let Some(m) = max {
        q = q.min(m);
    }
    q
}

/// Record one read's observation at `cur_pos` into `site`. `read_idx` is
/// the read's index in the live slice `emit` receives.
#[inline]
fn observe(
    lr: &mut LiveRead,
    read_idx: u32,
    cur_pos: u32,
    opts: &EngineOpts,
    site: &mut PileupSite,
) -> bool {
    lr.seek(cur_pos);
    if let Some((b, q_raw, qi)) = lr.base_at_cursor(cur_pos) {
        let s = &mut site.per_sample[lr.sample_idx];
        s.raw_depth += 1;
        let q = if opts.delta_bq.is_some() || opts.max_bq.is_some() {
            adjusted_baseq(lr.qual(), qi, opts.delta_bq, opts.max_bq)
        } else {
            q_raw
        };
        if q >= opts.min_bq {
            match base_to_idx(b) {
                Some(i) => {
                    s.base_counts[i] += 1;
                    s.base_quals[i] += q as u32;
                    if !lr.is_reverse() {
                        s.fwd_counts[i] += 1;
                    }
                    if lr.has_softclip {
                        s.n_softclip += 1;
                    }
                    s.mq_sum += lr.mapq as u64;
                    // Base index in the low nibble, strand in bit 4 (see
                    // `errmod::pack_base`); quality capped by MAPQ and `capQ` (60).
                    s.obs.push((
                        (i as u8) | ((lr.is_reverse() as u8) << 4),
                        q.min(lr.mapq.min(60)),
                    ));
                    s.obs_src.push((read_idx, qi as u32));
                    s.depth += 1;
                }
                None => {
                    if opts.keep_n {
                        s.obs_src.push((read_idx, qi as u32));
                    }
                }
            }
        }
    }
    opts.native_indel_counts && !opts.skip_indels && lr.indel_after_cursor(cur_pos).is_some()
}

#[derive(Clone, Copy)]
enum IndelAllele<'a> {
    Reference,
    Insertion(&'a [u8]),
    Deletion(u32),
}

impl PartialEq for IndelAllele<'_> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Reference, Self::Reference) => true,
            (Self::Insertion(a), Self::Insertion(b)) => a.eq_ignore_ascii_case(b),
            (Self::Deletion(a), Self::Deletion(b)) => a == b,
            _ => false,
        }
    }
}

struct IndelObservation<'a> {
    index: usize,
    allele: IndelAllele<'a>,
    anchor_quality: u8,
    usable: bool,
    forward: bool,
}

fn indel_observation<'a>(
    index: usize,
    lr: &'a LiveRead,
    pos: u32,
    opts: &EngineOpts,
) -> Option<IndelObservation<'a>> {
    let (base, raw_quality, qi) = lr.base_at_cursor(pos)?;
    base_to_idx(base)?;
    let qual = lr.qual();
    let anchor_quality = if opts.delta_bq.is_some() || opts.max_bq.is_some() {
        adjusted_baseq(qual, qi, opts.delta_bq, opts.max_bq)
    } else {
        raw_quality
    };
    let (allele, usable) = match lr.indel_after_cursor(pos) {
        Some(IndelEvent::Ins(bases)) => (
            IndelAllele::Insertion(bases),
            lr.cigar_pairs[lr.cur_op as usize + 1].1 as usize == bases.len()
                && bases.iter().enumerate().all(|(offset, &base)| {
                    base_to_idx(base).is_some()
                        && adjusted_baseq(qual, qi + 1 + offset, opts.delta_bq, opts.max_bq)
                            >= opts.min_bq
                }),
        ),
        Some(IndelEvent::Del(length)) => (IndelAllele::Deletion(length), length > 0),
        None => {
            let (_, length) = lr.cigar_pairs[lr.cur_op as usize];
            if pos + 1 == lr.cur_r + length
                && !lr
                    .cigar_pairs
                    .get(lr.cur_op as usize + 1)
                    .is_some_and(|&(kind, len)| is_aligned(kind) && len > 0)
            {
                return None;
            }
            (IndelAllele::Reference, true)
        }
    };
    Some(IndelObservation {
        index,
        allele,
        anchor_quality,
        usable: usable && anchor_quality >= opts.min_bq,
        forward: !lr.is_reverse(),
    })
}

fn merge_indel_observations<'a>(
    first: Option<IndelObservation<'a>>,
    second: Option<IndelObservation<'a>>,
) -> Option<IndelObservation<'a>> {
    match (first, second) {
        (Some(a), Some(b)) if a.allele == b.allele => {
            if (a.usable, a.anchor_quality) >= (b.usable, b.anchor_quality) {
                Some(a)
            } else {
                Some(b)
            }
        }
        (Some(_), Some(_)) => None,
        (a, b) => a.or(b),
    }
}

fn count_indel_observation(s: &mut SampleSiteCounts, observation: IndelObservation<'_>) {
    let f = u32::from(observation.forward);
    s.indel_sources.push(observation.index);
    s.indel_depth += 1;
    s.indel_fwd += f;
    match observation.allele {
        IndelAllele::Reference => {}
        IndelAllele::Insertion(seq) => {
            if let Some(e) = s
                .ins_alleles
                .iter_mut()
                .find(|(k, _, _)| k.as_bytes().eq_ignore_ascii_case(seq))
            {
                e.1 += 1;
                e.2 += f;
            } else {
                let sequence = seq
                    .iter()
                    .map(|base| char::from(base.to_ascii_uppercase()))
                    .collect();
                s.ins_alleles.push((sequence, 1, f));
            }
        }
        IndelAllele::Deletion(l) => {
            if let Some(e) = s.del_alleles.iter_mut().find(|(k, _, _)| *k == l) {
                e.1 += 1;
                e.2 += f;
            } else {
                s.del_alleles.push((l, 1, f));
            }
        }
    }
}

fn collect_indel_support(
    reads: &[LiveRead],
    site: &mut PileupSite,
    opts: &EngineOpts,
    mates: &mut FxHashMap<u64, (usize, Option<usize>)>,
) {
    mates.clear();
    if opts.overlaps {
        for (i, read) in reads.iter().enumerate().filter(|(_, r)| r.fragment_id != 0) {
            mates
                .entry(read.fragment_id)
                .and_modify(|(_, second)| *second = Some(i))
                .or_insert((i, None));
        }
    }
    for (i, read) in reads.iter().enumerate() {
        let mate = match mates.get(&read.fragment_id) {
            Some(&(first, _)) if first != i => continue,
            Some(&(_, second)) => second,
            None => None,
        };
        let observation = merge_indel_observations(
            indel_observation(i, read, site.pos, opts),
            mate.and_then(|j| indel_observation(j, &reads[j], site.pos, opts)),
        );
        if let Some(observation) = observation.filter(|observation| observation.usable) {
            count_indel_observation(&mut site.per_sample[read.sample_idx], observation);
        }
    }
}

/// A sorted per-sample stream of reads.
pub trait ReadSource {
    /// Next read passing the flag and MAPQ filters, tagged with `sample_idx`.
    fn next_read(&mut self, opts: &EngineOpts, sample_idx: usize) -> Option<LiveRead>;
}

impl ReadSource for &mut dyn ReadSource {
    fn next_read(&mut self, opts: &EngineOpts, sample_idx: usize) -> Option<LiveRead> {
        (**self).next_read(opts, sample_idx)
    }
}

/// Read-level filters (`mplp_func`): flags, MAPQ and the orphan rule.
#[inline]
fn read_passes(lr: &LiveRead, opts: &EngineOpts) -> bool {
    if (opts.builtin_flag_skip && lr.skip_by_flags()) || lr.mapq < opts.min_mq {
        return false;
    }
    !(opts.skip_orphans && lr.flags & 0x1 != 0 && lr.flags & 0x2 == 0)
}

impl ReadSource for std::vec::IntoIter<LiveRead> {
    fn next_read(&mut self, opts: &EngineOpts, sample_idx: usize) -> Option<LiveRead> {
        for mut lr in self.by_ref() {
            if !read_passes(&lr, opts) {
                continue;
            }
            lr.sample_idx = sample_idx;
            return Some(lr);
        }
        None
    }
}

impl ReadSource for crossbeam_channel::IntoIter<LiveRead> {
    fn next_read(&mut self, opts: &EngineOpts, sample_idx: usize) -> Option<LiveRead> {
        for mut lr in self.by_ref() {
            if !read_passes(&lr, opts) {
                continue;
            }
            lr.sample_idx = sample_idx;
            return Some(lr);
        }
        None
    }
}

/// Per-site hook over the live reads (contig id, 0-based position), run
/// before the bases are observed: bcftools' lazy BAQ lives here.
pub type SiteHook<'a> = dyn FnMut(&mut [LiveRead], usize, u32) + 'a;

/// Position-by-position walk over `sources` (one per sample). `emit` sees
/// every site with depth and the reads overlapping it. `pos_filter` skips
/// to the next listed position.
pub fn run_engine<S: ReadSource, F>(
    mut sources: Vec<S>,
    opts: &EngineOpts,
    pos_filter: Option<&InterestingMap>,
    mut hook: Option<&mut SiteHook<'_>>,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    let overlaps = opts.overlaps;
    let n_samples = sources.len();
    let mut next: Vec<Option<LiveRead>> = sources
        .iter_mut()
        .enumerate()
        .map(|(i, s)| s.next_read(opts, i))
        .collect();
    let mut live: VecDeque<LiveRead> = VecDeque::new();
    let mut site = PileupSite::default();
    let mut pool: Vec<u32> = Vec::new();
    let mut indel_mates = FxHashMap::default();
    let mut fragment_id = 0;
    let mut cur_ref: i32 = -1;
    let mut cur_pos: u32 = 0;

    loop {
        if live.is_empty() {
            // Jump to the earliest pending read.
            let mut pick: Option<(usize, i32, u32)> = None;
            for (i, r) in next.iter().enumerate() {
                if let Some(lr) = r {
                    let cand = (i, lr.ref_id as i32, lr.ref_start);
                    pick = Some(match pick {
                        None => cand,
                        Some(p) => {
                            if (cand.1, cand.2) < (p.1, p.2) {
                                cand
                            } else {
                                p
                            }
                        }
                    });
                }
            }
            let Some((idx, rid, p)) = pick else { break };
            cur_ref = rid;
            cur_pos = p;
            push_live(
                &mut live,
                next[idx].take().unwrap(),
                overlaps,
                &mut fragment_id,
            );
            next[idx] = sources[idx].next_read(opts, idx);
            continue;
        }

        if let Some(filter) = pos_filter {
            match filter.next_at_or_after(cur_ref as usize, cur_pos) {
                Some(next_pos) => {
                    if next_pos > cur_pos {
                        cur_pos = next_pos;
                        live.retain(|lr| lr.ref_end() > cur_pos);
                    }
                }
                None => {
                    live.clear();
                    continue;
                }
            }
        }

        if let Some(max) = opts.max_depth {
            // Pool sizes before this position's reads arrive (htslib frees a
            // read only when the position after its end is emitted).
            pool.clear();
            pool.resize(n_samples, 1);
            for lr in live.iter() {
                pool[lr.sample_idx] += 1;
            }
            for i in 0..n_samples {
                let mut first_at_pos = true;
                while let Some(lr) = &next[i] {
                    if lr.ref_id as i32 == cur_ref && lr.ref_start <= cur_pos {
                        let r = next[i].take().unwrap();
                        next[i] = sources[i].next_read(opts, i);
                        let starts_here = r.ref_start == cur_pos;
                        let drop = starts_here && !first_at_pos && pool[i] > max;
                        if starts_here {
                            first_at_pos = false;
                        }
                        if !drop {
                            pool[i] += 1;
                            push_live(&mut live, r, overlaps, &mut fragment_id);
                        }
                    } else {
                        break;
                    }
                }
            }
        } else {
            for i in 0..n_samples {
                while let Some(lr) = &next[i] {
                    if lr.ref_id as i32 == cur_ref && lr.ref_start <= cur_pos {
                        push_live(
                            &mut live,
                            next[i].take().unwrap(),
                            overlaps,
                            &mut fragment_id,
                        );
                        next[i] = sources[i].next_read(opts, i);
                    } else {
                        break;
                    }
                }
            }
        }

        if overlaps {
            for read in next.iter_mut().flatten() {
                fold_overlap(&mut live, read, &mut fragment_id);
            }
        }
        live.retain(|lr| lr.ref_end() > cur_pos);
        site.reset(cur_ref as usize, cur_pos, n_samples);
        if let Some(h) = hook.as_mut() {
            h(live.make_contiguous(), cur_ref as usize, cur_pos);
        }
        let mut has_indel = false;
        for (i, lr) in live.iter_mut().enumerate() {
            has_indel |= observe(lr, i as u32, cur_pos, opts, &mut site);
        }
        if has_indel {
            collect_indel_support(live.make_contiguous(), &mut site, opts, &mut indel_mates);
        }
        if site.total_depth() > 0 || (opts.emit_covered && !live.is_empty()) {
            // Every live read starts at or before `cur_pos` and ends after it.
            emit(&site, live.make_contiguous());
        }
        cur_pos += 1;
    }
    Ok(())
}

pub fn mpileup_engine<F>(
    bam: &mut crate::bam::BamReader,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    overlaps: bool,
    mut emit: F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    mpileup_engine_multi(
        std::slice::from_mut(bam),
        min_mq,
        min_bq,
        skip_indels,
        overlaps,
        &mut emit,
    )
}

/// Engine over decoder threads: nothing but the channel buffers is in RAM.
/// Decoder errors surface after the walk.
pub fn mpileup_engine_streaming<F>(
    streams: Vec<crate::bam::StreamingBam>,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    overlaps: bool,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    mpileup_engine_streaming_opts(
        streams,
        &EngineOpts::new(min_mq, min_bq, skip_indels, overlaps),
        None,
        emit,
    )
}

/// [`mpileup_engine_streaming`] with the full option set.
pub fn mpileup_engine_streaming_opts<F>(
    streams: Vec<crate::bam::StreamingBam>,
    opts: &EngineOpts,
    hook: Option<&mut SiteHook<'_>>,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    let mut handles = Vec::with_capacity(streams.len());
    let sources: Vec<crossbeam_channel::IntoIter<LiveRead>> = streams
        .into_iter()
        .map(|s| {
            handles.push(s.handle);
            s.rx.into_iter()
        })
        .collect();
    run_engine(sources, opts, None, hook, emit)?;
    for h in handles.into_iter().flatten() {
        h.join()
            .map_err(|_| anyhow::anyhow!("BAM decoder thread panicked"))??;
    }
    Ok(())
}

pub fn mpileup_engine_multi<F>(
    bams: &mut [crate::bam::BamReader],
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    overlaps: bool,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    let records_per_sample: Vec<Vec<LiveRead>> = bams
        .iter_mut()
        .map(|b| std::mem::take(&mut b.records_buf))
        .collect();
    mpileup_engine_from_records(
        records_per_sample,
        min_mq,
        min_bq,
        skip_indels,
        overlaps,
        None,
        emit,
    )
}

/// Engine entry point that takes owned records directly. Pass `pos_filter`
/// to visit only listed positions (the engine jumps to the next one).
#[allow(clippy::too_many_arguments)]
pub fn mpileup_engine_from_records<F>(
    records_per_sample: Vec<Vec<LiveRead>>,
    min_mq: u8,
    min_bq: u8,
    skip_indels: bool,
    overlaps: bool,
    pos_filter: Option<&InterestingMap>,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    mpileup_engine_from_records_opts(
        records_per_sample,
        &EngineOpts::new(min_mq, min_bq, skip_indels, overlaps),
        pos_filter,
        None,
        emit,
    )
}

/// [`mpileup_engine_from_records`] with the full option set.
pub fn mpileup_engine_from_records_opts<F>(
    records_per_sample: Vec<Vec<LiveRead>>,
    opts: &EngineOpts,
    pos_filter: Option<&InterestingMap>,
    hook: Option<&mut SiteHook<'_>>,
    emit: &mut F,
) -> Result<()>
where
    F: FnMut(&PileupSite, &[LiveRead]),
{
    let sources: Vec<std::vec::IntoIter<LiveRead>> = records_per_sample
        .into_iter()
        .map(|v| v.into_iter())
        .collect();
    run_engine(sources, opts, pos_filter, hook, emit)
}

/// Mate start for overlap detection: paired, mate mapped on the same contig.
fn mate_pos_of(
    flags: u16,
    ref_id: usize,
    mate_ref: Option<usize>,
    mate_start: Option<usize>,
) -> u32 {
    let paired = flags & 0x1 != 0;
    let mate_unmapped = flags & 0x8 != 0;
    match (paired && !mate_unmapped, mate_ref, mate_start) {
        (true, Some(mr), Some(ms)) if mr == ref_id && ms > 0 => (ms - 1) as u32,
        _ => u32::MAX,
    }
}

/// Sample of a read from its `RG` tag (`None` drops the read).
pub type SampleResolver<'a> = dyn Fn(Option<&[u8]>) -> Option<usize> + 'a;

pub fn build_live_from_bam(rec: &bam::Record, sample_idx: usize) -> Option<LiveRead> {
    build_live_from_bam_with(rec, &|_| Some(sample_idx))
}

/// Integer aux tag of a BAM record.
fn bam_aux_int(rec: &bam::Record, tag: &[u8; 2]) -> Option<i64> {
    use noodles_sam::alignment::record::data::field::Tag;
    let t = Tag::from(*tag);
    match rec.data().get(&t)? {
        Ok(v) => v.as_int(),
        Err(_) => None,
    }
}

/// String aux tag of a BAM record.
fn bam_aux_str(rec: &bam::Record, tag: &[u8; 2]) -> Option<Vec<u8>> {
    use noodles_sam::alignment::record::data::field::{Tag, Value};
    let t = Tag::from(*tag);
    match rec.data().get(&t)? {
        Ok(Value::String(s)) => Some(s.to_vec()),
        _ => None,
    }
}

/// [`build_live_from_bam`] with the sample chosen from the read group.
pub fn build_live_from_bam_with(
    rec: &bam::Record,
    resolve: &SampleResolver<'_>,
) -> Option<LiveRead> {
    let rg = bam_aux_str(rec, b"RG");
    let sample_idx = resolve(rg.as_deref())?;
    let nm = bam_aux_int(rec, b"NM")
        .map(|v| v.clamp(-1, i32::MAX as i64) as i32)
        .unwrap_or(-1);
    let bq = bam_aux_str(rec, b"BQ");
    let start = usize::from(rec.alignment_start().transpose().ok().flatten()?) as u32 - 1;
    let ref_id = rec.reference_sequence_id().transpose().ok().flatten()?;
    // MAPQ 255 (unavailable) counts as 20, like `bcf_call_glfgen`.
    let mapq: u8 = rec.mapping_quality().map(u8::from).unwrap_or(20);
    let flags = u16::from(rec.flags());
    let seq = rec.sequence();
    let n = seq.len();
    let mut data = Vec::with_capacity(n * 2);
    data.extend(seq.iter());
    push_quals(&mut data, rec.quality_scores().iter(), n);
    let mut cigar = CigarOps::new();
    for op in rec.cigar().iter() {
        let op = op.ok()?;
        cigar.push((op.kind(), op.len() as u32));
    }
    let mate_ref = rec.mate_reference_sequence_id().transpose().ok().flatten();
    let mate_start = rec
        .mate_alignment_start()
        .transpose()
        .ok()
        .flatten()
        .map(usize::from);
    let mate_pos = mate_pos_of(flags, ref_id, mate_ref, mate_start);
    Some(
        LiveRead::from_parts(
            data,
            n,
            cigar,
            start,
            ref_id,
            mapq,
            sample_idx,
            flags,
            0,
            u32::MAX,
        )
        .with_named_mate(rec.name().map(AsRef::as_ref), mate_pos)
        .with_nm(nm)
        .with_bq_tag(bq),
    )
}

pub fn build_live_from_cram(
    rb: &noodles_sam::alignment::RecordBuf,
    sample_idx: usize,
) -> Option<LiveRead> {
    build_live_from_cram_with(rb, &|_| Some(sample_idx))
}

/// [`build_live_from_cram`] with the sample chosen from the read group.
pub fn build_live_from_cram_with(
    rb: &noodles_sam::alignment::RecordBuf,
    resolve: &SampleResolver<'_>,
) -> Option<LiveRead> {
    use noodles_sam::alignment::record::cigar::Op;
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record_buf::data::field::Value;
    let rg: Option<&[u8]> = match rb.data().get(&Tag::READ_GROUP) {
        Some(Value::String(s)) => Some(s.as_ref()),
        _ => None,
    };
    let sample_idx = resolve(rg)?;
    let nm = rb
        .data()
        .get(&Tag::EDIT_DISTANCE)
        .and_then(|v| v.as_int())
        .map(|v| v.clamp(-1, i32::MAX as i64) as i32)
        .unwrap_or(-1);
    let bq: Option<Vec<u8>> = match rb.data().get(&Tag::from(*b"BQ")) {
        Some(Value::String(s)) => Some(s.to_vec()),
        _ => None,
    };
    let start = usize::from(rb.alignment_start()?) as u32 - 1;
    let ref_id = rb.reference_sequence_id()?;
    let mapq: u8 = rb.mapping_quality().map(u8::from).unwrap_or(20);
    let flags = u16::from(rb.flags());
    let seq: &[u8] = rb.sequence().as_ref();
    let qual: &[u8] = rb.quality_scores().as_ref();
    let cigar_ops: &[Op] = rb.cigar().as_ref();
    if cigar_ops.is_empty() {
        return None;
    }
    let cigar: CigarOps = cigar_ops
        .iter()
        .map(|op| (op.kind(), op.len() as u32))
        .collect();
    let mate_pos = mate_pos_of(
        flags,
        ref_id,
        rb.mate_reference_sequence_id(),
        rb.mate_alignment_start().map(usize::from),
    );
    Some(
        LiveRead::new(seq, qual, cigar, start, ref_id, mapq, sample_idx, flags)
            .with_named_mate(rb.name().map(AsRef::as_ref), mate_pos)
            .with_nm(nm)
            .with_bq_tag(bq),
    )
}

#[inline]
fn compute_ref_end(start: u32, cigar_pairs: &[(Kind, u32)]) -> u32 {
    let mut r = start;
    for &(k, l) in cigar_pairs {
        if matches!(
            k,
            Kind::Match
                | Kind::SequenceMatch
                | Kind::SequenceMismatch
                | Kind::Deletion
                | Kind::Skip
        ) {
            r += l;
        }
    }
    r
}

/// Two-tailed Fisher exact test p-value for a 2x2 table (htslib `kt_fisher_exact`).
pub fn fisher_exact_two_tailed(n11: u32, n12: u32, n21: u32, n22: u32) -> f64 {
    let n = n11 + n12 + n21 + n22;
    if n == 0 {
        return 1.0;
    }
    let r1 = n11 + n12;
    let c1 = n11 + n21;
    let lnf = |k: u32| -> f64 {
        let mut s = 0.0;
        for i in 2..=k {
            s += (i as f64).ln();
        }
        s
    };
    let ln_const = lnf(r1) + lnf(n - r1) + lnf(c1) + lnf(n - c1) - lnf(n);
    let prob = |a: u32| -> f64 {
        let b = r1 - a;
        let c = c1 - a;
        let d = n - r1 - c;
        (ln_const - lnf(a) - lnf(b) - lnf(c) - lnf(d)).exp()
    };
    let lo = r1.saturating_sub(n - c1);
    let hi = r1.min(c1);
    let p_obs = prob(n11);
    let mut p = 0.0;
    for a in lo..=hi {
        let pa = prob(a);
        if pa <= p_obs * (1.0 + 1e-7) {
            p += pa;
        }
    }
    p.min(1.0)
}

/// Phred-scaled strand bias (bcftools SP): Fisher test on ref/alt by strand.
pub fn strand_bias_phred(ref_fwd: u32, ref_rev: u32, alt_fwd: u32, alt_rev: u32) -> u32 {
    let p = fisher_exact_two_tailed(ref_fwd, ref_rev, alt_fwd, alt_rev);
    if p <= 0.0 {
        return 255;
    }
    ((-10.0 * p.log10()).round() as i64).clamp(0, 255) as u32
}

#[cfg(test)]
#[path = "../../tests/unit/bam_pileup.rs"]
mod tests;
