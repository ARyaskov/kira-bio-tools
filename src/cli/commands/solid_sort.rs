use std::mem;

use anyhow::Result;
use noodles_sam::alignment::RecordBuf;
use noodles_sam_kira_bam::alignment::RecordBuf as SortRecord;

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

record_conversion!(to_sort_record, noodles_sam, noodles_sam_kira_bam);
record_conversion!(from_sort_record, noodles_sam_kira_bam, noodles_sam);

pub(super) fn sort_and_markdup(records: Vec<RecordBuf>, markdup: bool) -> Result<Vec<RecordBuf>> {
    let records: Vec<SortRecord> = records.into_iter().map(to_sort_record).collect();
    let sorted = kira_bam::sort::sort_and_markdup_in_memory(records, markdup)?;
    Ok(sorted.into_iter().map(from_sort_record).collect())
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
