use super::*;

const REF: &[u8] = b"TTGACCGTAGACGTACGTACGTACGTACGTACGGATCCATTG";

#[test]
fn deletion_qualities_match_htslib() {
    let mut fixture = include_str!("../fixtures/baq-deletions.tsv").lines();
    let reference = fixture.next().unwrap().as_bytes();
    let mut differences = Vec::new();
    for case in fixture {
        let fields: Vec<_> = case.split('\t').collect();
        let query = fields[1].as_bytes();
        let parse_quality = |text: &str| {
            text.split(',')
                .map(|q| q.parse::<u8>().unwrap())
                .collect::<Vec<_>>()
        };
        let mut actual = parse_quality(fields[2]);
        let expected = parse_quality(fields[5]);
        let flank = fields[3].parse::<u32>().unwrap();
        let deletion = fields[4].parse::<u32>().unwrap();
        assert!(apply_baq_hmm(
            query,
            &mut actual,
            &[
                (Kind::Match, flank),
                (Kind::Deletion, deletion),
                (Kind::Match, flank)
            ],
            reference,
            0,
            30
        ));
        if actual != expected {
            differences.push((fields[0], actual, expected));
        }
    }
    assert!(differences.is_empty(), "{differences:?}");
}

#[test]
fn perfect_match_keeps_most_of_the_quality() {
    let read = &REF[10..30];
    let mut qual = vec![40u8; read.len()];
    let cigar = vec![(Kind::Match, read.len() as u32)];
    assert!(apply_baq_hmm(read, &mut qual, &cigar, REF, 0, 10));
    assert!(qual.iter().all(|&q| q > 0), "{qual:?}");
    let high = qual.iter().filter(|&&q| q >= 20).count();
    assert!(high * 2 >= qual.len(), "{qual:?}");
}

#[test]
fn inserted_and_clipped_bases_keep_their_quality() {
    // `sam_prob_realn` only caps aligned bases; inserted and soft-clipped
    // ones are untouched.
    let mut read = Vec::new();
    read.extend_from_slice(&REF[10..18]);
    read.extend_from_slice(b"TT");
    read.extend_from_slice(&REF[18..26]);
    let mut qual = vec![40u8; read.len()];
    let cigar = vec![(Kind::Match, 8), (Kind::Insertion, 2), (Kind::Match, 8)];
    assert!(apply_baq_hmm(&read, &mut qual, &cigar, REF, 0, 10));
    assert_eq!(qual[8], 40);
    assert_eq!(qual[9], 40);
    assert!(qual[..8].iter().any(|&q| q > 0));

    let mut clipped = b"GGGG".to_vec();
    clipped.extend_from_slice(&REF[10..26]);
    let mut qual = vec![35u8; clipped.len()];
    let cigar = vec![(Kind::SoftClip, 4), (Kind::Match, 16)];
    assert!(apply_baq_hmm(&clipped, &mut qual, &cigar, REF, 0, 10));
    assert!(qual[..4].iter().all(|&q| q == 35), "{qual:?}");
}

#[test]
fn bq_tag_applies_stored_offsets() {
    let mut qual = vec![40u8, 30, 20, 10];
    // 64 = no change, 74 = minus 10, 200 = floors at 0.
    assert!(apply_bq_tag(&mut qual, &[64, 74, 64, 200]));
    assert_eq!(qual, vec![40, 20, 20, 0]);
    assert!(!apply_bq_tag(&mut qual, &[64, 64]));
}

#[test]
fn reference_skip_and_missing_window_are_no_ops() {
    let read = &REF[10..20];
    let mut qual = vec![40u8; read.len()];
    assert!(!apply_baq_hmm(
        read,
        &mut qual,
        &[(Kind::Match, 5), (Kind::Skip, 3), (Kind::Match, 5)],
        REF,
        0,
        10
    ));
    assert!(!apply_baq_hmm(
        read,
        &mut qual,
        &[(Kind::Match, 10)],
        &[],
        0,
        10
    ));
    assert!(qual.iter().all(|&q| q == 40));
}

struct TestReference([u8; 80]);

impl crate::bam::reader::FastaLike for TestReference {
    fn slice(&self, chr: &str, pos: u32, len: usize) -> Option<&[u8]> {
        let start = (pos - 1) as usize;
        (chr == "chr1").then_some(&self.0[start..(start + len).min(self.0.len())])
    }
}

#[test]
fn repeated_baq_runs_isolate_reference_and_nm_profile() {
    use crate::bam::LiveRead;
    use crate::bam::reader::apply_hmm_baq_to_reads_masked;

    let read = LiveRead::new(
        &[b'A'; 20],
        &[40; 20],
        [(Kind::Match, 10), (Kind::Skip, 2), (Kind::Match, 10)]
            .into_iter()
            .collect(),
        5,
        0,
        60,
        0,
        0,
    );
    let names = ["chr1".to_string()];
    let matches = TestReference([b'A'; 80]);
    let mismatches = TestReference([b'C'; 80]);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    pool.install(|| {
        for (fasta, profile, quality) in [
            (&matches, "0,0.5", 40),
            (&mismatches, "0,0.5", 4),
            (&mismatches, "off", 40),
            (&mismatches, "0,0.5", 4),
        ] {
            let mut batch = [read.clone(), read.clone()];
            apply_hmm_baq_to_reads_masked(&mut batch, &names, fasta, None, profile, false).unwrap();
            for actual in batch {
                assert_eq!(actual.qual(), &[quality; 20], "{profile}");
            }
        }
    });
}
