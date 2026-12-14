use kira_bio_tools::bam::pileup::EngineOpts;
use kira_bio_tools::bam::{CigarOps, LiveRead, SampleSiteCounts, mpileup_engine_from_records_opts};
use noodles_sam::alignment::record::cigar::op::Kind;

fn read(sequence: &[u8], qualities: &[u8], cigar: &[(Kind, u32)], flags: u16) -> LiveRead {
    LiveRead::new(
        sequence,
        qualities,
        CigarOps::from_slice(cigar),
        0,
        0,
        60,
        0,
        flags,
    )
}

fn insertion(sequence: &[u8], qualities: &[u8], flags: u16) -> LiveRead {
    read(
        sequence,
        qualities,
        &[(Kind::Match, 2), (Kind::Insertion, 1), (Kind::Match, 3)],
        flags,
    )
}

fn reference(flags: u16) -> LiveRead {
    read(b"AAAAA", &[30; 5], &[(Kind::Match, 5)], flags)
}

fn support_at_anchor(reads: Vec<LiveRead>, min_bq: u8, overlaps: bool) -> SampleSiteCounts {
    let opts = EngineOpts::new(0, min_bq, false, overlaps);
    let mut observed = None;
    mpileup_engine_from_records_opts(vec![reads], &opts, None, None, &mut |site, _| {
        if site.pos == 1 {
            observed = Some(site.aggregated());
        } else {
            assert_eq!(site.per_sample[0].indel_depth, 0);
        }
    })
    .unwrap();
    observed.unwrap()
}

#[test]
fn overlapping_mates_support_one_insertion_at_zero_base_quality_threshold() {
    let first = insertion(b"AACAAA", &[30; 6], 0x43).with_mate(1, 0);
    let second = insertion(b"AAcAAA", &[30; 6], 0x93).with_mate(1, 0);
    let folded = support_at_anchor(vec![first.clone(), second.clone(), reference(0)], 0, true);
    assert_eq!(folded.indel_depth, 2);
    assert_eq!(folded.indel_fwd, 2);
    assert_eq!(folded.ins_alleles, [("C".to_string(), 1, 1)]);

    let unfolded = support_at_anchor(vec![first, second, reference(0)], 0, false);
    assert_eq!(unfolded.indel_depth, 3);
    assert_eq!(unfolded.ins_alleles, [("C".to_string(), 2, 1)]);

    let independent = support_at_anchor(
        vec![
            insertion(b"AACAAA", &[30; 6], 0),
            insertion(b"AACAAA", &[30; 6], 0x10),
            reference(0),
        ],
        13,
        true,
    );
    assert_eq!(independent.indel_depth, 3);
    assert_eq!(independent.ins_alleles, [("C".to_string(), 2, 1)]);
}

#[test]
fn discordant_mates_do_not_support_either_indel_allele() {
    for mate in [reference(0x93), insertion(b"AAGAAA", &[30; 6], 0x93)] {
        let counts = support_at_anchor(
            vec![
                insertion(b"AACAAA", &[30; 6], 0x43).with_mate(1, 0),
                mate.with_mate(1, 0),
                reference(0x10),
            ],
            13,
            true,
        );
        assert_eq!(counts.indel_depth, 1);
        assert_eq!(counts.indel_fwd, 0);
        assert!(counts.ins_alleles.is_empty());
    }
}

#[test]
fn invalid_indel_evidence_contributes_to_neither_alt_nor_ref() {
    let counts = support_at_anchor(
        vec![
            insertion(b"AACAAA", &[30, 5, 30, 30, 30, 30], 0),
            insertion(b"AACAAA", &[30, 30, 5, 30, 30, 30], 0),
            insertion(b"AANAAA", &[30; 6], 0),
            insertion(b"ANCAAA", &[30; 6], 0),
            read(b"AA", &[30; 2], &[(Kind::Match, 2)], 0),
            read(
                b"AAAAA",
                &[30; 5],
                &[(Kind::Match, 2), (Kind::Deletion, 2), (Kind::Match, 3)],
                0x10,
            ),
            reference(0),
        ],
        13,
        true,
    );
    assert_eq!(counts.indel_depth, 2);
    assert_eq!(counts.indel_fwd, 1);
    assert!(counts.ins_alleles.is_empty());
    assert_eq!(counts.del_alleles, [(2, 1, 0)]);
}
