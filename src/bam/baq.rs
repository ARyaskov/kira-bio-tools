//! Base Alignment Quality: port of htslib `sam_prob_realn` with
//! `BAQ_APPLY | BAQ_EXTEND` (the `bcftools mpileup` default) on the shared
//! glocal pair-HMM. Li H. (2011) Bioinformatics 27(8):1157.

use noodles_sam::alignment::record::cigar::op::Kind;

use crate::align::{GlocalParams, GlocalScratch, encode_nt, glocal_with};

thread_local! {
    static SCRATCH: std::cell::RefCell<GlocalScratch> = std::cell::RefCell::new(GlocalScratch::default());
}

/// Apply BAQ in place: each aligned base keeps min(qual, extended BAQ);
/// inserted and soft-clipped bases get 0, as in htslib. `ref_window` holds
/// the reference for `[win_start, win_start + len)` (0-based) and should
/// reach a read length past both ends of the alignment. Returns false when
/// nothing was applied (reference skip, no aligned bases, no reference).
pub fn apply_baq_hmm(
    seq: &[u8],
    qual: &mut [u8],
    cigar: &[(Kind, u32)],
    ref_window: &[u8],
    win_start: u32,
    read_pos: u32,
) -> bool {
    let l_qseq = seq.len();
    if l_qseq == 0 || qual.len() != l_qseq || ref_window.is_empty() {
        return false;
    }
    // Alignment extent: x over the reference, y over the read.
    let (mut x, mut y) = (read_pos as i64, 0i64);
    let (mut yb, mut ye, mut xb, mut xe) = (-1i64, -1i64, -1i64, -1i64);
    for &(op, l) in cigar {
        let l = l as i64;
        match op {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                if yb < 0 {
                    yb = y;
                }
                if xb < 0 {
                    xb = x;
                }
                ye = y + l;
                xe = x + l;
                x += l;
                y += l;
            }
            Kind::SoftClip | Kind::Insertion => y += l,
            Kind::Deletion => x += l,
            Kind::Skip => return false,
            _ => {}
        }
    }
    if xb < 0 {
        return false;
    }
    let mut bw: i64 = 7;
    let skew = ((xe - xb) - (ye - yb)).abs();
    if skew > bw {
        bw = skew + 3;
    }
    xb -= yb + bw / 2;
    if xb < 0 {
        xb = 0;
    }
    xe += l_qseq as i64 - ye + bw / 2;
    if xe - xb - l_qseq as i64 > bw {
        xb += (xe - xb - l_qseq as i64 - bw) / 2;
        xe -= (xe - xb - l_qseq as i64 - bw) / 2;
    }
    // Reference codes for [xb, xe), truncated where the window ends.
    let ws = win_start as i64;
    let mut r: Vec<u8> = Vec::with_capacity((xe - xb).max(0) as usize);
    let mut i = xb;
    while i < xe {
        let off = i - ws;
        if off < 0 || off as usize >= ref_window.len() || ref_window[off as usize] == 0 {
            break;
        }
        r.push(encode_nt(ref_window[off as usize]));
        i += 1;
    }
    if r.is_empty() {
        return false;
    }
    let s: Vec<u8> = seq.iter().map(|&b| encode_nt(b)).collect();
    // `sam_prob_realn`: Illumina parameters, PacBio-CCS-like ones past 1 kb.
    let d = if l_qseq > 1000 { 1e-7 } else { 0.001 };
    let conf = GlocalParams {
        d,
        e: 0.1,
        bw: bw as usize,
    };
    let res = SCRATCH.with(|sc| glocal_with(&mut sc.borrow_mut(), &r, &s, Some(qual), &conf, true));
    let Some(res) = res else { return false };

    // Extended BAQ (`BAQ_EXTEND`): over a run of adjacent M/=/X ops a base's
    // BAQ is the smaller of the running maxima from the left and from the
    // right; clipped and inserted bases keep their quality.
    let mut bq: Vec<u8> = qual.to_vec();
    let mut left = vec![0u8; l_qseq];
    let mut rght = vec![0u8; l_qseq];
    let (mut x, mut y) = (read_pos as i64, 0usize);
    let mut pending = 0usize;
    let is_m = |k: Kind| {
        matches!(
            k,
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
        )
    };
    for (k, &(op, l)) in cigar.iter().enumerate() {
        let mut l = l as usize;
        if is_m(op) {
            if cigar.get(k + 1).is_some_and(|(next, _)| is_m(*next)) {
                pending += l;
                continue;
            }
            l += pending;
            pending = 0;
        }
        if l == 0 {
            continue;
        }
        if is_m(op) {
            let l = l.min(l_qseq - y);
            if l == 0 {
                continue;
            }
            for i in y..y + l {
                let st = res.state[i];
                let col = x - xb + (i - y) as i64;
                bq[i] = if (st & 3) != 0 || (st >> 2) as i64 != col {
                    0
                } else {
                    res.q[i]
                };
            }
            left[y] = bq[y];
            for i in y + 1..y + l {
                left[i] = bq[i].max(left[i - 1]);
            }
            rght[y + l - 1] = bq[y + l - 1];
            for i in (y..y + l - 1).rev() {
                rght[i] = bq[i].max(rght[i + 1]);
            }
            for i in y..y + l {
                bq[i] = left[i].min(rght[i]);
            }
            x += l as i64;
            y += l;
        } else if matches!(op, Kind::SoftClip | Kind::Insertion) {
            y += l.min(l_qseq - y);
        } else if op == Kind::Deletion {
            x += l as i64;
        }
    }
    for (q, &b) in qual.iter_mut().zip(bq.iter()) {
        if *q > b {
            *q = b;
        }
    }
    true
}

/// Apply a stored `BQ` tag the way `sam_prob_realn` does without
/// `BAQ_REDO`: each byte holds `64 + (qual - baq)`. Returns false (nothing
/// applied) when the tag does not match the read length.
pub fn apply_bq_tag(qual: &mut [u8], bq: &[u8]) -> bool {
    if bq.len() != qual.len() {
        return false;
    }
    for (q, &b) in qual.iter_mut().zip(bq) {
        let v = *q as i32 - (b as i32 - 64);
        *q = v.clamp(0, 255) as u8;
    }
    true
}

/// Per-platform NM down-weighting profile. Rate-based (mismatch fraction, not absolute count) so a
/// single profile auto-scales to any read length.
#[derive(Clone, Copy)]
pub struct NmProfile {
    /// mismatch rate (NM / aligned length) tolerated at full weight
    pub full_rate: f32,
    /// weight falloff per unit of excess mismatch rate
    pub slope: f32,
    /// minimum weight floor
    pub floor: f32,
}

thread_local! {
    pub(super) static NM_PROFILE: std::cell::Cell<Option<NmProfile>> = const { std::cell::Cell::new(None) };
}

#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "cli", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "cli", serde(try_from = "String", into = "String"))]
pub struct NmWeight(NmWeightMode);

#[derive(Clone, Copy, Debug, PartialEq)]
enum NmWeightMode {
    Off,
    Auto,
    Custom { full: f32, slope: f32 },
}

impl NmWeight {
    pub const OFF: Self = Self(NmWeightMode::Off);

    pub(crate) fn profile(self, read_len: usize) -> Option<NmProfile> {
        match self.0 {
            NmWeightMode::Off => None,
            NmWeightMode::Auto if (1..=320).contains(&read_len) => Some(NmProfile {
                full_rate: 0.02,
                slope: 18.0,
                floor: 0.12,
            }),
            NmWeightMode::Auto => None,
            NmWeightMode::Custom { full, slope } => {
                let len = read_len.max(1) as f32;
                Some(NmProfile {
                    full_rate: full / len,
                    slope: (slope * len).min(f32::MAX),
                    floor: 0.12,
                })
            }
        }
    }
}

impl std::str::FromStr for NmWeight {
    type Err = anyhow::Error;

    fn from_str(spec: &str) -> anyhow::Result<Self> {
        match spec.trim() {
            "" | "off" | "0" => Ok(Self::OFF),
            "auto" => Ok(Self(NmWeightMode::Auto)),
            value => {
                let pair = value.split_once(',').and_then(|(full, slope)| {
                    Some((
                        full.trim().parse::<f32>().ok()?,
                        slope.trim().parse::<f32>().ok()?,
                    ))
                });
                if let Some((full, slope)) = pair
                    && [full, slope].iter().all(|v| v.is_finite() && *v >= 0.0)
                {
                    Ok(Self(NmWeightMode::Custom { full, slope }))
                } else {
                    anyhow::bail!(
                        "expected off, auto, or FULL,SLOPE with two finite nonnegative numbers"
                    )
                }
            }
        }
    }
}

impl std::fmt::Display for NmWeight {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0 {
            NmWeightMode::Off => f.write_str("off"),
            NmWeightMode::Auto => f.write_str("auto"),
            NmWeightMode::Custom { full, slope } => write!(f, "{full},{slope}"),
        }
    }
}

impl TryFrom<String> for NmWeight {
    type Error = anyhow::Error;

    fn try_from(value: String) -> anyhow::Result<Self> {
        value.parse()
    }
}

impl From<NmWeight> for String {
    fn from(value: NmWeight) -> Self {
        value.to_string()
    }
}

pub fn init_nm_profile(spec: &str, read_len: usize) -> anyhow::Result<()> {
    NM_PROFILE.set(spec.parse::<NmWeight>()?.profile(read_len));
    Ok(())
}

/// NM-aware quality down-weighting (rate-based). Reads whose mismatch rate vs the local reference
/// exceeds the active profile threshold are likely paralog mismaps; scaling their base qualities down
/// suppresses their spurious variant evidence. Uses the profile selected by `init_nm_profile`.
/// `ref_seq` must start at the read's first reference base.
pub fn nm_weight_qual(seq: &[u8], qual: &mut [u8], cigar: &[(Kind, u32)], ref_seq: &[u8]) {
    if let Some(profile) = NM_PROFILE.get() {
        nm_weight_with_profile(seq, qual, cigar, ref_seq, profile);
    }
}

pub(super) fn nm_weight_with_profile(
    seq: &[u8],
    qual: &mut [u8],
    cigar: &[(Kind, u32)],
    ref_seq: &[u8],
    prof: NmProfile,
) {
    if qual.is_empty() || ref_seq.is_empty() {
        return;
    }
    let mut q_pos = 0usize;
    let mut r_pos = 0usize;
    let mut mism = 0u32;
    let mut alen = 0u32;
    for &(k, l) in cigar {
        let l = l as usize;
        match k {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for i in 0..l {
                    if q_pos + i < seq.len() && r_pos + i < ref_seq.len() {
                        alen += 1;
                        if !seq[q_pos + i].eq_ignore_ascii_case(&ref_seq[r_pos + i]) {
                            mism += 1;
                        }
                    }
                }
                q_pos += l;
                r_pos += l;
            }
            Kind::Insertion | Kind::SoftClip => q_pos += l,
            Kind::Deletion | Kind::Skip => r_pos += l,
            _ => {}
        }
    }
    if alen == 0 {
        return;
    }
    let rate = mism as f32 / alen as f32;
    if rate <= prof.full_rate {
        return;
    }
    let w = (1.0 - (rate - prof.full_rate) * prof.slope).max(prof.floor);
    for q in qual.iter_mut() {
        *q = ((*q as f32) * w) as u8;
    }
}

#[cfg(test)]
#[path = "../../tests/unit/bam_baq.rs"]
mod tests;
