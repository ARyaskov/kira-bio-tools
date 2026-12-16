use noodles_sam::alignment::RecordBuf;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub(super) struct ReadStats {
    pub(super) records: u64,
    pub(super) primary: u64,
    pub(super) mapped_reads: u64,
    pub(super) mapped_bases: u64,
    pub(super) duplicates: u64,
    qc_failed: u64,
    mapq: Vec<u64>,
    filterable_mapq: Vec<u64>,
}

impl ReadStats {
    pub(super) fn observe(&mut self, record: &RecordBuf) {
        self.records += 1;
        let flags = record.flags();
        if flags.is_secondary() || flags.is_supplementary() {
            return;
        }
        self.primary += 1;
        if flags.is_unmapped() {
            return;
        }
        self.mapped_reads += 1;
        self.mapped_bases += record.sequence().len() as u64;
        let mapq = usize::from(record.mapping_quality().map(u8::from).unwrap_or(20));
        Self::increment(&mut self.mapq, mapq);
        if flags.is_qc_fail() {
            self.qc_failed += 1;
        } else if flags.is_duplicate() {
            self.duplicates += 1;
        } else {
            Self::increment(&mut self.filterable_mapq, mapq);
        }
    }

    pub(super) fn observe_duplicate(&mut self, record: &RecordBuf) {
        let flags = record.flags();
        if flags.is_secondary()
            || flags.is_supplementary()
            || flags.is_unmapped()
            || flags.is_qc_fail()
        {
            return;
        }
        self.duplicates += 1;
        let mapq = usize::from(record.mapping_quality().map(u8::from).unwrap_or(20));
        if let Some(count) = self.filterable_mapq.get_mut(mapq) {
            *count = count.saturating_sub(1);
        }
    }

    fn increment(histogram: &mut Vec<u64>, index: usize) {
        if histogram.len() <= index {
            histogram.resize(index + 1, 0);
        }
        histogram[index] += 1;
    }

    pub(super) fn merge(&mut self, other: &Self) {
        self.records += other.records;
        self.primary += other.primary;
        self.mapped_reads += other.mapped_reads;
        self.mapped_bases += other.mapped_bases;
        self.duplicates += other.duplicates;
        self.qc_failed += other.qc_failed;
        for (target, source) in [
            (&mut self.mapq, &other.mapq),
            (&mut self.filterable_mapq, &other.filterable_mapq),
        ] {
            if target.len() < source.len() {
                target.resize(source.len(), 0);
            }
            for (count, add) in target.iter_mut().zip(source) {
                *count += add;
            }
        }
    }

    pub(super) fn valid(&self) -> bool {
        let sum = |histogram: &[u64]| histogram.iter().try_fold(0u64, |a, &b| a.checked_add(b));
        self.mapped_reads <= self.primary
            && self.primary <= self.records
            && self.mapq.len() <= 255
            && self.filterable_mapq.len() <= self.mapq.len()
            && self
                .filterable_mapq
                .iter()
                .zip(&self.mapq)
                .all(|(a, b)| a <= b)
            && sum(&self.mapq) == Some(self.mapped_reads)
            && sum(&self.filterable_mapq)
                .and_then(|n| n.checked_add(self.qc_failed))
                .and_then(|n| n.checked_add(self.duplicates))
                == Some(self.mapped_reads)
    }

    pub(super) fn summary(&self, min_mq: u8) -> Value {
        let below_min_mq: u64 = self.filterable_mapq.iter().take(min_mq.into()).sum();
        let remaining: u64 = self.filterable_mapq.iter().skip(min_mq.into()).sum();
        let histogram: serde_json::Map<_, _> = self
            .mapq
            .iter()
            .enumerate()
            .filter(|(_, count)| **count != 0)
            .map(|(quality, count)| (quality.to_string(), json!(count)))
            .collect();
        json!({
            "alignment": {
                "records": self.records,
                "primary_reads": self.primary,
                "mapped_reads": self.mapped_reads,
                "mapped_bases": self.mapped_bases,
                "mapq_histogram": histogram,
            },
            "filtering": {
                "nonprimary": self.records - self.primary,
                "unmapped": self.primary - self.mapped_reads,
                "qc_failed": self.qc_failed,
                "duplicates": self.duplicates,
                "below_min_mq": below_min_mq,
                "min_mq": min_mq,
                "eligible_for_pileup": remaining,
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use noodles_sam::alignment::record::{Flags, MappingQuality};

    use super::*;

    #[test]
    fn prefilters_account_for_each_record_once() {
        let record = |flags, mapq| {
            RecordBuf::builder()
                .set_flags(flags)
                .set_mapping_quality(MappingQuality::new(mapq).unwrap())
                .build()
        };
        let mut first = ReadStats::default();
        let mut second = ReadStats::default();
        let marked = record(Flags::empty(), 10);
        for rec in [
            &marked,
            &record(Flags::UNMAPPED, 0),
            &record(Flags::SECONDARY | Flags::QC_FAIL, 10),
            &record(Flags::QC_FAIL | Flags::DUPLICATE, 5),
        ] {
            first.observe(rec);
        }
        for rec in [
            record(Flags::empty(), 19),
            record(Flags::empty(), 20),
            record(Flags::DUPLICATE, 50),
        ] {
            second.observe(&rec);
        }
        first.merge(&second);
        first.observe_duplicate(&marked);
        assert!(first.valid());
        let report = first.summary(20);
        assert_eq!(report["alignment"]["records"], 7);
        assert_eq!(report["alignment"]["mapq_histogram"]["10"], 1);
        assert_eq!(
            report["filtering"],
            json!({
                "nonprimary": 1,
                "unmapped": 1,
                "qc_failed": 1,
                "duplicates": 2,
                "below_min_mq": 1,
                "min_mq": 20,
                "eligible_for_pileup": 1,
            })
        );
    }
}
