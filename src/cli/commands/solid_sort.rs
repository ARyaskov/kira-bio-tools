use std::mem;

use anyhow::Result;
use noodles_sam::alignment::RecordBuf;
use rayon::prelude::*;

#[cfg(test)]
macro_rules! record_conversion {
    ($convert:ident, $source:ident, $destination:ident) => {
        fn $convert(
            mut record: $source::alignment::RecordBuf,
        ) -> $destination::alignment::RecordBuf {
            use $destination::alignment::{
                RecordBuf,
                record::{Flags, MappingQuality, cigar::Op, cigar::op::Kind, data::field::Tag},
                record_buf::data::field::{Value, value::Array},
            };
            use $source::alignment::{
                record::cigar::op::Kind as SourceKind,
                record_buf::data::field::{Value as SourceValue, value::Array as SourceArray},
            };

            let mut converted = RecordBuf::default();
            *converted.name_mut() = record.name_mut().take();
            *converted.flags_mut() = Flags::from_bits_retain(record.flags().bits());
            *converted.reference_sequence_id_mut() = record.reference_sequence_id();
            *converted.alignment_start_mut() = record.alignment_start();
            *converted.mapping_quality_mut() = record
                .mapping_quality()
                .and_then(|mq| MappingQuality::new(mq.get()));
            *converted.mate_reference_sequence_id_mut() = record.mate_reference_sequence_id();
            *converted.mate_alignment_start_mut() = record.mate_alignment_start();
            *converted.template_length_mut() = record.template_length();
            *converted.sequence_mut() = Vec::<u8>::from(mem::take(record.sequence_mut())).into();
            *converted.quality_scores_mut() =
                Vec::<u8>::from(mem::take(record.quality_scores_mut())).into();
            *converted.cigar_mut() = record
                .cigar()
                .as_ref()
                .iter()
                .map(|op| {
                    let kind = match op.kind() {
                        SourceKind::Match => Kind::Match,
                        SourceKind::Insertion => Kind::Insertion,
                        SourceKind::Deletion => Kind::Deletion,
                        SourceKind::Skip => Kind::Skip,
                        SourceKind::SoftClip => Kind::SoftClip,
                        SourceKind::HardClip => Kind::HardClip,
                        SourceKind::Pad => Kind::Pad,
                        SourceKind::SequenceMatch => Kind::SequenceMatch,
                        SourceKind::SequenceMismatch => Kind::SequenceMismatch,
                    };
                    Op::new(kind, op.len())
                })
                .collect();
            *converted.data_mut() = record
                .data()
                .iter()
                .map(|(tag, value)| {
                    let value = match value {
                        SourceValue::Character(value) => Value::Character(*value),
                        SourceValue::Int8(value) => Value::Int8(*value),
                        SourceValue::UInt8(value) => Value::UInt8(*value),
                        SourceValue::Int16(value) => Value::Int16(*value),
                        SourceValue::UInt16(value) => Value::UInt16(*value),
                        SourceValue::Int32(value) => Value::Int32(*value),
                        SourceValue::UInt32(value) => Value::UInt32(*value),
                        SourceValue::Float(value) => Value::Float(*value),
                        SourceValue::String(value) => Value::String(value.clone()),
                        SourceValue::Hex(value) => Value::Hex(value.clone()),
                        SourceValue::Array(array) => Value::Array(match array {
                            SourceArray::Int8(values) => Array::Int8(values.clone()),
                            SourceArray::UInt8(values) => Array::UInt8(values.clone()),
                            SourceArray::Int16(values) => Array::Int16(values.clone()),
                            SourceArray::UInt16(values) => Array::UInt16(values.clone()),
                            SourceArray::Int32(values) => Array::Int32(values.clone()),
                            SourceArray::UInt32(values) => Array::UInt32(values.clone()),
                            SourceArray::Float(values) => Array::Float(values.clone()),
                        }),
                    };
                    (Tag::from(*tag.as_ref()), value)
                })
                .collect();
            converted
        }
    };
}

#[cfg(test)]
record_conversion!(to_sort_record, noodles_sam, noodles_sam_kira_bam);
#[cfg(test)]
record_conversion!(from_sort_record, noodles_sam_kira_bam, noodles_sam);

pub(super) fn sort_and_markdup(
    mut records: Vec<RecordBuf>,
    markdup: bool,
) -> Result<Vec<RecordBuf>> {
    sort_coordinate(&mut records);
    if markdup {
        mark_duplicates(&mut records)?;
    }
    Ok(records)
}

fn mark_duplicates(records: &mut [RecordBuf]) -> Result<()> {
    use crate::fx::FxHashMap;
    use noodles_sam::alignment::record::Flags;
    let mut winners = FxHashMap::default();
    let name = |i: usize| -> &[u8] { records[i].name().map_or(&[], |n| n.as_ref()) };
    let mut slots = Vec::with_capacity(records.len());
    let mut templates = Vec::new();
    for (i, record) in records.iter().enumerate() {
        let Some(candidate) = super::solid_windows::duplicate_candidate(record)? else {
            continue;
        };
        let score = u64::from(candidate.mate_score)
            + record
                .quality_scores()
                .as_ref()
                .iter()
                .filter(|&&q| q >= 15)
                .map(|&q| u64::from(q))
                .sum::<u64>();
        let slot = *winners.entry(candidate.key).or_insert_with(|| {
            templates.push((i, score));
            templates.len() - 1
        });
        slots.push((i, slot));
        let (winner, best) = templates[slot];
        if score > best || (score == best && name(i) < name(winner)) {
            templates[slot] = (i, score);
        }
    }
    drop(winners);
    for (i, slot) in slots {
        let winner = templates[slot].0;
        if records[i].name() != records[winner].name() {
            *records[i].flags_mut() |= Flags::DUPLICATE;
        }
    }
    Ok(())
}

fn sort_coordinate(records: &mut [RecordBuf]) {
    let mut keys: Vec<_> = records
        .par_iter()
        .enumerate()
        .map(|(index, record)| {
            (
                record.reference_sequence_id().unwrap_or(usize::MAX),
                record
                    .alignment_start()
                    .map(usize::from)
                    .unwrap_or(usize::MAX),
                record.flags().is_reverse_complemented(),
                index,
            )
        })
        .collect();
    keys.par_sort_unstable();
    for start in 0..records.len() {
        let mut current = start;
        loop {
            let source = mem::replace(&mut keys[current].3, current);
            if source == current || source == start {
                break;
            }
            records.swap(current, source);
            current = source;
        }
    }
}

#[cfg(test)]
mod tests {
    use noodles_core::Position;
    use noodles_sam::alignment::{
        RecordBuf,
        record::{Flags, MappingQuality, cigar::Op, cigar::op::Kind, data::field::Tag},
        record_buf::data::field::{Value, value::Array},
    };

    use super::sort_and_markdup;

    fn record(name: &str, start: usize, quality: u8) -> RecordBuf {
        RecordBuf::builder()
            .set_name(name)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::new(start).unwrap())
            .set_flags(Flags::empty())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_sequence(b"aCRy".to_vec().into())
            .set_quality_scores(vec![quality; 4].into())
            .set_cigar(
                vec![
                    Op::new(Kind::SequenceMatch, 3),
                    Op::new(Kind::SequenceMismatch, 1),
                ]
                .into(),
            )
            .set_data(
                [
                    (Tag::EDIT_DISTANCE, Value::Int16(1)),
                    (Tag::READ_GROUP, Value::String("sample".into())),
                    (
                        Tag::new(b'X', b'V'),
                        Value::Array(Array::UInt32(vec![0, u32::MAX])),
                    ),
                    (Tag::new(b'X', b'H'), Value::Hex("AABB".into())),
                ]
                .into_iter()
                .collect(),
            )
            .build()
    }

    #[test]
    fn sorting_without_markdup_matches_kira_bam_order() -> anyhow::Result<()> {
        let mut reverse = record("reverse", 80, 30);
        *reverse.flags_mut() = Flags::REVERSE_COMPLEMENTED;
        let mut other_contig = record("other-contig", 1, 30);
        *other_contig.reference_sequence_id_mut() = Some(1);
        let mut unplaced = RecordBuf::default();
        *unplaced.flags_mut() = Flags::UNMAPPED;
        let input = vec![
            other_contig.clone(),
            record("later", 300, 30),
            reverse,
            record("first-tie", 80, 30),
            unplaced.clone(),
            record("second-tie", 80, 30),
            record("sole", 10, 30),
        ];
        let sorted = sort_and_markdup(input.clone(), false)?;
        let expected = kira_bam::sort::sort_and_markdup_in_memory(
            input.into_iter().map(super::to_sort_record).collect(),
            false,
        )?;
        assert_eq!(
            sorted,
            expected
                .into_iter()
                .map(super::from_sort_record)
                .collect::<Vec<_>>(),
        );
        assert_eq!(sorted[1].name().unwrap(), b"first-tie" as &[u8]);
        assert_eq!(sorted[2].name().unwrap(), b"second-tie" as &[u8]);
        assert_eq!(sorted[5], other_contig);
        assert_eq!(sorted[6], unplaced);
        Ok(())
    }

    #[test]
    fn native_markdup_matches_template_and_tie_decisions() -> anyhow::Result<()> {
        let mut records = vec![record("z", 1, 20), record("a", 1, 20), record("low", 1, 14)];
        for (name, q1, q2) in [("t2", 40, 16), ("t1", 20, 40), ("t3", 30, 30)] {
            for (pos, other, q, mate_q, orientation) in [
                (10, 80, q1, q2, Flags::MATE_REVERSE_COMPLEMENTED),
                (80, 10, q2, q1, Flags::REVERSE_COMPLEMENTED),
            ] {
                let mut rec = record(name, pos, q);
                *rec.flags_mut() = Flags::SEGMENTED | orientation;
                *rec.mate_reference_sequence_id_mut() = Some(0);
                *rec.mate_alignment_start_mut() = Position::new(other);
                rec.data_mut()
                    .insert(Tag::MATE_CIGAR, Value::String("4M".into()));
                rec.data_mut()
                    .insert(Tag::new(b'm', b's'), Value::Int32(4 * i32::from(mate_q)));
                records.push(rec);
            }
        }
        let expected = kira_bam::sort::sort_and_markdup_in_memory(
            records
                .clone()
                .into_iter()
                .map(super::to_sort_record)
                .collect(),
            true,
        )?;
        let got = sort_and_markdup(records, true)?;
        assert_eq!(
            got,
            expected
                .into_iter()
                .map(super::from_sort_record)
                .collect::<Vec<_>>()
        );
        assert_eq!(got.iter().filter(|r| !r.flags().is_duplicate()).count(), 3);
        Ok(())
    }

    #[test]
    fn duplicate_selection_matches_kira_bam_for_qc_and_repeated_names() -> anyhow::Result<()> {
        let mut failed = record("failed", 1, 50);
        *failed.flags_mut() = Flags::QC_FAIL;
        let records = vec![
            failed,
            record("loser", 1, 20),
            record("winner", 1, 30),
            record("same", 10, 20),
            record("same", 10, 40),
            record("other", 10, 30),
        ];
        let expected = kira_bam::sort::sort_and_markdup_in_memory(
            records
                .clone()
                .into_iter()
                .map(super::to_sort_record)
                .collect(),
            true,
        )?;
        let actual = sort_and_markdup(records, true)?;
        let flags = |records: &[RecordBuf]| {
            records
                .iter()
                .map(|r| r.flags().is_duplicate())
                .collect::<Vec<_>>()
        };
        assert_eq!(flags(&actual), [false, true, false, false, false, true]);
        assert_eq!(
            actual,
            expected
                .into_iter()
                .map(super::from_sort_record)
                .collect::<Vec<_>>()
        );
        Ok(())
    }

    #[test]
    fn prepared_pairs_require_valid_mate_metadata() -> anyhow::Result<()> {
        let mut pair = record("pair", 1, 30);
        *pair.flags_mut() =
            Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED;
        *pair.mate_reference_sequence_id_mut() = Some(0);
        *pair.mate_alignment_start_mut() = Position::new(80);
        for (mc, ms) in [
            (None, Some(120)),
            (Some("4M"), None),
            (Some("4M"), Some(-1)),
            (Some("1M1S2M"), Some(120)),
            (Some("4M"), Some(120)),
        ] {
            let mut rec = pair.clone();
            if let Some(cigar) = mc {
                rec.data_mut()
                    .insert(Tag::MATE_CIGAR, Value::String(cigar.into()));
            }
            if let Some(score) = ms {
                rec.data_mut()
                    .insert(Tag::new(b'm', b's'), Value::Int32(score));
            }
            let expected = kira_bam::markdup::mark_duplicates_in_memory_strict(
                &mut [super::to_sort_record(rec.clone())],
                &Default::default(),
            );
            let actual = sort_and_markdup(vec![rec.clone()], true);
            assert_eq!(actual.is_ok(), expected.is_ok(), "MC={mc:?}, ms={ms:?}");
            assert_eq!(
                super::super::solid_windows::partition_id(&rec, 100, true).is_ok(),
                expected.is_ok()
            );
            assert_eq!(
                super::super::solid_windows::partition_id(&rec, 100, false)?,
                (0, 0)
            );
            assert_eq!(sort_and_markdup(vec![rec.clone()], false)?, [rec]);
        }
        Ok(())
    }

    #[test]
    fn sorting_and_markdup_preserve_record_fields() -> Result<(), Box<dyn std::error::Error>> {
        let later = record("later", 200, 30);
        let winner = record("winner", 100, 40);
        let loser = record("loser", 100, 20);
        let input = vec![later.clone(), loser.clone(), winner.clone()];

        let sorted = sort_and_markdup(input.clone(), false)?;
        assert_eq!(sorted, [loser.clone(), winner.clone(), later.clone()]);

        let deduplicated = sort_and_markdup(input, true)?;
        let mut marked = loser;
        *marked.flags_mut() |= Flags::DUPLICATE;
        assert_eq!(deduplicated, [marked, winner, later]);
        Ok(())
    }
}
