//! Build noodles `RecordBuf`s straight from the aligner's scored batches,
//! bypassing the SAM text round trip.
//!
//! Must agree with the aligner's SAM emitter (`kira_ls_aligner::io::SamFormatter`)
//! field for field; the two paths are cross-checked in
//! `tests/solid_record_bridge.rs`.
//!
//! Indel left-normalization is not repeated here: kira-ls-aligner applies it
//! inside the pipeline, before pairing, so the scored batches already carry
//! canonical CIGARs.
//!
//! An unmapped read whose mate mapped takes the mate's reference and position
//! (SAM spec 2.4 recommended practice, what the emitter writes since
//! kira-ls-aligner 0.5.0), so the coordinate sort keeps it next to its mate.

use std::fmt::Write as _;

use anyhow::{Context, Result, ensure};

use noodles_sam::alignment::record::cigar::Op;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record::{Flags, MappingQuality};
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::alignment::record_buf::{Cigar, Data, QualityScores, Sequence};
use noodles_sam::{Header, alignment::RecordBuf};

use kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch;
use kira_ls_aligner::types::{Alignment, CigarKind, MateInfo, PairRole, ReadRecord, Strand};

/// Phred+33 ASCII → raw Phred score, the encoding `RecordBuf` holds.
#[inline]
fn phred_from_ascii(c: u8) -> u8 {
    c.saturating_sub(33)
}

use kira_ls_aligner::io::{
    append_reverse_complement, cigar_query_consumed, mapped_mate_fields, sam_flag_with,
    terminal_softclips, unmapped_fields,
};

fn cigar_kind(k: CigarKind) -> Kind {
    match k {
        CigarKind::Match => Kind::Match,
        CigarKind::Ins => Kind::Insertion,
        CigarKind::Del => Kind::Deletion,
        CigarKind::SoftClip => Kind::SoftClip,
        CigarKind::Skipped => Kind::Skip,
    }
}

fn mapped_record(read: &ReadRecord, aln: &Alignment) -> Result<RecordBuf> {
    let seq_len = read.seq.len() as u32;
    ensure!(
        cigar_query_consumed(&aln.cigar) == u64::from(seq_len),
        "CIGAR query length differs from SEQ length"
    );
    ensure!(
        aln.cigar.iter().all(|op| op.len > 0)
            && aln.cigar.iter().any(|op| op.op == CigarKind::Match),
        "mapped CIGAR must contain a match and have positive operation lengths"
    );
    ensure!(
        aln.ref_start < i32::MAX as u32 && aln.ref_start < aln.ref_end,
        "invalid mapped position or reference span"
    );

    let span: u64 = aln
        .cigar
        .iter()
        .filter(|op| {
            matches!(
                op.op,
                CigarKind::Match | CigarKind::Del | CigarKind::Skipped
            )
        })
        .map(|op| u64::from(op.len))
        .sum();
    ensure!(
        span == u64::from(aln.ref_end - aln.ref_start),
        "CIGAR reference span differs from alignment"
    );

    // bwa-mem hard-clips supplementary segments unless `-Y`, which the fused
    // aligner leaves at its default: the terminal clips become `H` and their
    // bases leave SEQ/QUAL, so a chimeric read's sequence is stored once, on
    // its primary record.
    let hard_clip = aln.is_supplementary;
    let (clip_lead, clip_trail) = if hard_clip {
        terminal_softclips(&aln.cigar)
    } else {
        (0, 0)
    };
    let keep_end = (seq_len as usize).saturating_sub(clip_trail as usize);
    let keep_start = (clip_lead as usize).min(keep_end);

    // SAM stores the sequence as it aligns to the forward strand; the clip
    // range indexes that oriented sequence, so it is applied after flipping.
    let bases = read.sequence_for_output();
    let seq: Vec<u8> = if aln.is_rev {
        let mut oriented = Vec::with_capacity(keep_end - keep_start);
        append_reverse_complement(
            &mut oriented,
            &bases[bases.len() - keep_end..bases.len() - keep_start],
        );
        oriented
    } else {
        bases[keep_start..keep_end].to_vec()
    };
    // FASTQ carries Phred+33 ASCII; `RecordBuf` stores raw Phred values. Passing
    // the ASCII through unchanged silently inflates every base quality.
    let qual: Vec<u8> = match read.qual.as_deref().filter(|q| !q.is_empty()) {
        Some(q) if aln.is_rev => q[q.len() - keep_end..q.len() - keep_start]
            .iter()
            .rev()
            .map(|&c| phred_from_ascii(c))
            .collect(),
        Some(q) => q[keep_start..keep_end]
            .iter()
            .map(|&c| phred_from_ascii(c))
            .collect(),
        None => Vec::new(),
    };

    let last_op = aln.cigar.len().saturating_sub(1);
    let cigar_ops: Vec<Op> = aln
        .cigar
        .iter()
        .enumerate()
        .map(|(i, op)| {
            let terminal_clip = op.op == CigarKind::SoftClip && (i == 0 || i == last_op);
            let kind = if hard_clip && terminal_clip {
                Kind::HardClip
            } else {
                cigar_kind(op.op)
            };
            Op::new(kind, op.len as usize)
        })
        .collect();
    let cigar = Cigar::from(cigar_ops);

    let mut builder = RecordBuf::builder()
        .set_name(read.id.as_bytes())
        .set_flags(Flags::from(sam_flag_with(aln, false)))
        .set_reference_sequence_id(aln.ref_id as usize)
        .set_cigar(cigar)
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(qual));

    // SAM is 1-based; `Position` rejects 0, the unmapped case handled elsewhere.
    if let Some(pos) = noodles_core::Position::new(aln.ref_start as usize + 1) {
        builder = builder.set_alignment_start(pos);
    }
    if let Some(mq) = MappingQuality::new(aln.mapq) {
        builder = builder.set_mapping_quality(mq);
    }
    let (mate, tlen) = mapped_mate_fields(aln);
    if let Some((mate_ref, pos)) = mate {
        builder = builder
            .set_mate_reference_sequence_id(mate_ref as usize)
            .set_mate_alignment_start(
                noodles_core::Position::new(pos as usize + 1).context("invalid mate position")?,
            )
            .set_template_length(tlen);
    }

    let mut data = Data::default();
    data.insert(Tag::EDIT_DISTANCE, Value::from(aln.nm as i32));
    builder = builder.set_data(data);

    Ok(builder.build())
}

/// Convert one unmapped read.
fn unmapped_record(read: &ReadRecord, mate: Option<&MateInfo>) -> RecordBuf {
    let (flags, placement) = unmapped_fields(mate);
    let mut builder = RecordBuf::builder()
        .set_name(read.id.as_bytes())
        .set_flags(Flags::from(flags))
        .set_sequence(Sequence::from(read.sequence_for_output().to_vec()))
        .set_quality_scores(QualityScores::from(
            read.qual
                .as_ref()
                .map(|q| q.iter().map(|&c| phred_from_ascii(c)).collect::<Vec<u8>>())
                .unwrap_or_default(),
        ));
    if let Some((mate_ref, pos)) = placement {
        builder = builder
            .set_reference_sequence_id(mate_ref as usize)
            .set_mate_reference_sequence_id(mate_ref as usize);
        if let Some(mpos) = noodles_core::Position::new(pos as usize + 1) {
            builder = builder
                .set_alignment_start(mpos)
                .set_mate_alignment_start(mpos);
        }
    }
    builder.build()
}

/// Append one scored batch's records to `out`.
///
/// `max_alignments` caps reported primary/secondary records per read exactly as
/// the SAM path's `retain_reported_alignments` does; supplementary records are
/// never dropped.
pub fn append_batch(
    batch: ScoredBatch,
    max_alignments: usize,
    out: &mut Vec<RecordBuf>,
) -> Result<()> {
    append_batch_with_tags(batch, max_alignments, false, None, false, out)
}

pub fn append_batch_with_tags(
    batch: ScoredBatch,
    max_alignments: usize,
    markdup: bool,
    header: Option<&Header>,
    export_tags: bool,
    out: &mut Vec<RecordBuf>,
) -> Result<()> {
    ensure!(
        !export_tags || header.is_some(),
        "export tags require a SAM header"
    );
    let start = out.len();
    let result = append_records(batch, max_alignments, markdup, header, export_tags, out);
    if result.is_err() {
        out.truncate(start);
    }
    result
}

fn validate_mate(role: PairRole, mate: Option<&MateInfo>) -> Result<()> {
    match mate {
        None => ensure!(role == PairRole::Unpaired, "missing mate information"),
        Some(mate) => {
            ensure!(
                mate.is_paired == (role != PairRole::Unpaired)
                    && mate.is_first_in_pair == (role == PairRole::R1)
                    && mate.is_second_in_pair == (role == PairRole::R2),
                "mate flags disagree with read role"
            );
            if mate.is_paired {
                ensure!(
                    mate.mate_ref_id.is_some() != mate.mate_is_unmapped
                        && (!mate.mate_is_unmapped || !mate.is_proper_pair)
                        && (mate.mate_is_unmapped || mate.mate_pos < i32::MAX as u32),
                    "inconsistent mate alignment fields"
                );
            }
        }
    }
    Ok(())
}

fn append_records(
    batch: ScoredBatch,
    max_alignments: usize,
    markdup: bool,
    header: Option<&Header>,
    export_tags: bool,
    out: &mut Vec<RecordBuf>,
) -> Result<()> {
    let ScoredBatch {
        reads,
        alignments,
        unmapped_mate_info,
        xa_has_alt,
        ..
    } = batch;

    ensure!(
        reads.len() == alignments.len()
            && reads.len() == unmapped_mate_info.len()
            && reads.len() == xa_has_alt.len(),
        "inconsistent scored batch lengths: reads={}, alignments={}, mate information={}, ALT markers={}",
        reads.len(),
        alignments.len(),
        unmapped_mate_info.len(),
        xa_has_alt.len(),
    );

    let read_group = header.and_then(|h| h.read_groups().keys().next());
    for (i, ((read, alns), mate)) in reads
        .iter()
        .zip(alignments.iter())
        .zip(unmapped_mate_info.iter())
        .enumerate()
    {
        ensure!(
            read.sequence_for_output().len() == read.seq.len()
                && read
                    .qual
                    .as_ref()
                    .is_none_or(|q| q.is_empty() || q.len() == read.seq.len()),
            "read {} has inconsistent SEQ or QUAL length",
            read.id
        );
        if alns.is_empty() {
            validate_mate(read.pair_role, mate.as_ref())
                .with_context(|| format!("unmapped read {}", read.id))?;
            let mut rec = unmapped_record(read, mate.as_ref());
            if let Some(id) = read_group {
                rec.data_mut()
                    .insert(Tag::READ_GROUP, Value::String(id.clone()));
            }
            if export_tags
                && mate
                    .as_ref()
                    .is_some_and(|m| m.is_paired && !m.mate_is_unmapped)
            {
                let (mate_read, mate_aln) = mapped_mate(&reads, &alignments, i)?;
                add_mate_tags(&mut rec, mate_read, mate_aln, true);
            }
            out.push(rec);
            continue;
        }
        ensure!(
            !alns[0].is_secondary
                && !alns[0].is_supplementary
                && alns[1..]
                    .iter()
                    .all(|a| a.is_secondary || a.is_supplementary),
            "read {} must have exactly one primary alignment in its first slot",
            read.id
        );
        let mut reported = 0usize;
        for (aln_index, aln) in alns.iter().enumerate() {
            if !aln.is_supplementary {
                if max_alignments > 0 && reported >= max_alignments {
                    continue;
                }
                reported += 1;
            }
            let context = || format!("mapped read {}", read.id);
            validate_mate(read.pair_role, Some(&aln.mate)).with_context(context)?;
            let mut rec = mapped_record(read, aln).with_context(context)?;
            if let Some(id) = read_group {
                rec.data_mut()
                    .insert(Tag::READ_GROUP, Value::String(id.clone()));
            }
            if export_tags && let Some(header) = header {
                add_export_tags(&mut rec, header, alns, aln_index).with_context(context)?;
            }
            if aln.mate.is_paired
                && !aln.mate.mate_is_unmapped
                && !aln.is_secondary
                && (export_tags || (markdup && !aln.is_supplementary))
            {
                let (mate_read, mate_aln) = mapped_mate(&reads, &alignments, i)?;
                add_mate_tags(&mut rec, mate_read, mate_aln, export_tags);
            }
            out.push(rec);
        }
    }
    Ok(())
}

fn mapped_mate<'a>(
    reads: &'a [ReadRecord],
    alignments: &'a [Vec<Alignment>],
    index: usize,
) -> Result<(&'a ReadRecord, &'a Alignment)> {
    let mate_index = index ^ 1;
    let mate = alignments
        .get(mate_index)
        .and_then(|alns| alns.first())
        .filter(|a| !a.is_secondary && !a.is_supplementary)
        .with_context(|| format!("read {} is missing its mapped mate", reads[index].id))?;
    Ok((&reads[mate_index], mate))
}

fn write_cigar(cigar: &mut String, aln: &Alignment) {
    for op in &aln.cigar {
        let kind = match op.op {
            CigarKind::Match => 'M',
            CigarKind::Ins => 'I',
            CigarKind::Del => 'D',
            CigarKind::SoftClip => 'S',
            CigarKind::Skipped => 'N',
        };
        write!(cigar, "{}{kind}", op.len).expect("writing to a String");
    }
}

fn add_export_tags(
    rec: &mut RecordBuf,
    header: &Header,
    alignments: &[Alignment],
    current: usize,
) -> Result<()> {
    let aln = &alignments[current];
    let data = rec.data_mut();
    data.insert(
        Tag::MISMATCHED_POSITIONS,
        Value::String(aln.md.as_str().into()),
    );
    data.insert(Tag::ALIGNMENT_SCORE, Value::from(aln.as_score));
    let xs = match aln.xs_strand {
        Some(Strand::Forward) => Some(Value::Character(b'+')),
        Some(Strand::Reverse) => Some(Value::Character(b'-')),
        None => aln.xs_score.map(Value::from),
    };
    if let Some(xs) = xs {
        data.insert(Tag::new(b'X', b'S'), xs);
    }
    if aln.is_secondary || !alignments.iter().any(|a| a.is_supplementary) {
        return Ok(());
    }

    let mut tag = String::new();
    for (i, a) in alignments.iter().enumerate() {
        if current == i || (i != 0 && !a.is_supplementary) {
            continue;
        }
        let (name, _) = header
            .reference_sequences()
            .get_index(a.ref_id as usize)
            .context("invalid split alignment reference ID")?;
        let strand = if a.is_rev { '-' } else { '+' };
        write!(tag, "{name},{},{strand},", a.ref_start as u64 + 1).expect("writing to a String");
        write_cigar(&mut tag, a);
        write!(tag, ",{},{};", a.mapq, a.nm).expect("writing to a String");
    }
    if !tag.is_empty() {
        data.insert(Tag::OTHER_ALIGNMENTS, Value::String(tag.into()));
    }
    Ok(())
}

fn add_mate_tags(rec: &mut RecordBuf, mate_read: &ReadRecord, mate_aln: &Alignment, export: bool) {
    let mut cigar = String::new();
    write_cigar(&mut cigar, mate_aln);
    if export {
        rec.data_mut()
            .insert(Tag::MATE_MAPPING_QUALITY, Value::from(mate_aln.mapq));
    }
    let score: u32 = mate_read.qual.as_deref().map_or(0, |qual| {
        qual.iter()
            .copied()
            .map(phred_from_ascii)
            .filter(|&q| q >= 15)
            .map(u32::from)
            .sum()
    });
    rec.data_mut()
        .insert(Tag::MATE_CIGAR, Value::String(cigar.into()));
    rec.data_mut()
        .insert(Tag::new(b'm', b's'), Value::from(score));
}
