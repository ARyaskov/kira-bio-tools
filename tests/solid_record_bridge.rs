#![cfg(feature = "cli")]

//! The fused `solid` pipeline builds `RecordBuf`s directly from the aligner's
//! scored batches instead of round-tripping through SAM text. That bridge must
//! agree with the aligner's SAM emitter field for field: a mismatch is silent,
//! since record counts still match and only the contents drift. (The first
//! version passed Phred+33 ASCII where `RecordBuf` expects raw Phred, halving the
//! chr20 variant count with no error.) Both paths run the same reads here and the
//! records are compared field by field.

use std::io::Write;

use noodles_sam::alignment::RecordBuf;
use noodles_sam::{self as sam};

use kira_bio_tools::cli::commands::solid_records::{append_batch, append_batch_with_tags};
use kira_ls_aligner::aligner_core::Aligner;
use kira_ls_aligner::cli::commands::mem::{FusedAlignerParams, build_short_pe_aligner};
use kira_ls_aligner::index::{Index, IndexConfig};
use kira_ls_aligner::io::read_reference;

/// Deterministic pseudo-random DNA.
fn dna(len: usize, mut state: u64) -> Vec<u8> {
    let alphabet = b"ACGT";
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            alphabet[(state >> 60) as usize & 3]
        })
        .collect()
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Build a small reference plus paired reads sampled from it, with substitutions
/// and a short indel so mapped, clipped and gapped records all appear.
fn make_fixture(dir: &std::path::Path) -> (std::path::PathBuf, Vec<std::path::PathBuf>) {
    let reference = dna(200_000, 0xC0FFEE);
    let ref_path = dir.join("ref.fa");
    let mut f = std::fs::File::create(&ref_path).unwrap();
    writeln!(f, ">chrT").unwrap();
    for chunk in reference.chunks(60) {
        f.write_all(chunk).unwrap();
        f.write_all(b"\n").unwrap();
    }
    drop(f);

    let r1_path = dir.join("r1.fq");
    let r2_path = dir.join("r2.fq");
    let mut f1 = std::fs::File::create(&r1_path).unwrap();
    let mut f2 = std::fs::File::create(&r2_path).unwrap();
    let mut state = 0x1234_5678u64;
    for i in 0..600 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let frag = 300 + (state >> 55) as usize % 100;
        let start = (state >> 20) as usize % (reference.len() - frag - 1);
        let mut r1 = reference[start..start + 150].to_vec();
        let mut r2: Vec<u8> = reference[start + frag - 150..start + frag]
            .iter()
            .rev()
            .map(|&b| complement(b))
            .collect();
        // A substitution in most reads, a deletion in some.
        if i % 3 == 0 {
            r1[40] = if r1[40] == b'A' { b'T' } else { b'A' };
        }
        if i % 7 == 0 {
            r2.remove(70);
            r2.push(b'A');
        }
        if i % 11 == 0 {
            r1[45] = b'R';
            r2[47] = b'Y';
        }
        // Vary the qualities so an encoding mistake cannot hide behind a constant.
        let q1: String = (0..r1.len())
            .map(|j| (b'#' + ((j + i) % 40) as u8) as char)
            .collect();
        let q2: String = (0..r2.len())
            .map(|j| (b'#' + ((j * 3 + i) % 40) as u8) as char)
            .collect();
        writeln!(f1, "@rd{i}/1\n{}\n+\n{}", String::from_utf8_lossy(&r1), q1).unwrap();
        writeln!(f2, "@rd{i}/2\n{}\n+\n{}", String::from_utf8_lossy(&r2), q2).unwrap();
    }

    // Chimeric pairs: each R1 joins two distant loci, so the aligner splits it
    // and emits a supplementary record. kira-ls-aligner hard-clips those
    // by default, and the bridge has to do the same or SEQ and CIGAR drift.
    for i in 0..40usize {
        let a = 1_000 + i * 977;
        let b = 120_000 + i * 613;
        let mut r1 = reference[a..a + 75].to_vec();
        r1.extend_from_slice(&reference[b..b + 75]);
        let r2: Vec<u8> = reference[a + 250..a + 400]
            .iter()
            .rev()
            .map(|&x| complement(x))
            .collect();
        let q1: String = (0..r1.len())
            .map(|j| (b'#' + ((j + i) % 40) as u8) as char)
            .collect();
        let q2: String = (0..r2.len())
            .map(|j| (b'#' + ((j * 3 + i) % 40) as u8) as char)
            .collect();
        writeln!(
            f1,
            "@chim{i}/1\n{}\n+\n{}",
            String::from_utf8_lossy(&r1),
            q1
        )
        .unwrap();
        writeln!(
            f2,
            "@chim{i}/2\n{}\n+\n{}",
            String::from_utf8_lossy(&r2),
            q2
        )
        .unwrap();
    }
    drop(f1);
    drop(f2);
    (ref_path, vec![r1_path, r2_path])
}

fn build_aligner(ref_path: &std::path::Path) -> Aligner {
    let params = FusedAlignerParams {
        reference: ref_path.to_path_buf(),
        index: None,
        threads: 2,
        num_p_threads: None,
        num_e_threads: None,
        batch_bases: 100_000, // small, so several batches are exercised
        read_group: Some("@RG\tID:group1\tSM:sample1".to_owned()),
        paired: true,
        interleaved: false,
        insert_size: None,
        insert_window: "0,1000,350,50".to_string(),
        n_read_files: 2,
    };
    build_short_pe_aligner(&params).unwrap().0
}

fn describe(r: &RecordBuf) -> String {
    format!(
        "name={:?} flags={:#06x} ref={:?} pos={:?} mapq={:?} cigar={:?} \
         mate_ref={:?} mate_pos={:?} tlen={} seq={:?} qual={:?}",
        r.name(),
        u16::from(r.flags()),
        r.reference_sequence_id(),
        r.alignment_start().map(usize::from),
        r.mapping_quality().map(u8::from),
        r.cigar(),
        r.mate_reference_sequence_id(),
        r.mate_alignment_start().map(usize::from),
        r.template_length(),
        r.sequence().as_ref(),
        r.quality_scores().as_ref(),
    )
}

#[test]
fn streaming_records_match_the_sam_text_path() {
    let dir = tempfile::tempdir().unwrap();
    let (ref_path, reads) = make_fixture(dir.path());

    // Path 1: SAM text, then parse back.
    let aligner = build_aligner(&ref_path);
    let index = Index::build(read_reference(&ref_path).unwrap(), IndexConfig::default());
    // Deprecated because it buffers the whole run's SAM in RAM. That is exactly
    // what this test wants: the emitter's own text output for a small fixture,
    // to compare the bridge against. Production code uses `align_streaming`.
    #[allow(deprecated)]
    let sam_bytes = aligner.align_to_sam_bytes(index, &reads).unwrap();
    let mut reader = sam::io::Reader::new(std::io::Cursor::new(&sam_bytes[..]));
    let header = reader.read_header().unwrap();
    let via_text: Vec<RecordBuf> = reader.record_bufs(&header).map(|r| r.unwrap()).collect();

    // Path 2: structured batches straight to records.
    let aligner = build_aligner(&ref_path);
    let index = Index::build(read_reference(&ref_path).unwrap(), IndexConfig::default());
    let mut via_records: Vec<RecordBuf> = Vec::new();
    aligner
        .align_streaming(index, &reads, |batch| {
            append_batch_with_tags(batch, 1, false, Some(&header), true, &mut via_records)
        })
        .unwrap();

    assert!(!via_text.is_empty(), "fixture produced no alignments");
    assert_eq!(
        via_text.len(),
        via_records.len(),
        "record counts differ: text={} records={}",
        via_text.len(),
        via_records.len()
    );
    // Without a split read the hard-clip branch of the bridge is never taken and
    // this comparison proves nothing about it.
    let supplementary = via_text
        .iter()
        .filter(|r| u16::from(r.flags()) & 0x800 != 0)
        .count();
    assert!(
        supplementary > 0,
        "fixture produced no supplementary records, hard-clipping is untested"
    );
    for reverse in [false, true] {
        assert!(via_text.iter().any(|r| {
            r.flags().is_reverse_complemented() == reverse && r.sequence().as_ref().contains(&b'R')
        }));
    }

    use noodles_sam::alignment::record::data::field::Tag;
    for (i, (t, r)) in via_text.iter().zip(via_records.iter()).enumerate() {
        for tag in [
            Tag::READ_GROUP,
            Tag::MISMATCHED_POSITIONS,
            Tag::MATE_CIGAR,
            Tag::OTHER_ALIGNMENTS,
        ] {
            assert_eq!(
                t.data().get(&tag),
                r.data().get(&tag),
                "record {i}: {tag:?}"
            );
        }
        for tag in [
            Tag::EDIT_DISTANCE,
            Tag::ALIGNMENT_SCORE,
            Tag::MATE_MAPPING_QUALITY,
            Tag::new(b'm', b's'),
        ] {
            let integer = |r: &RecordBuf| r.data().get(&tag).and_then(|value| value.as_int());
            assert_eq!(integer(t), integer(r), "record {i}: {tag:?}");
        }
        assert_eq!(t.name(), r.name(), "record {i}: name");
        assert_eq!(
            t.flags(),
            r.flags(),
            "record {i}: flags\n{}\n{}",
            describe(t),
            describe(r)
        );
        assert_eq!(
            t.reference_sequence_id(),
            r.reference_sequence_id(),
            "record {i}: reference id"
        );
        assert_eq!(
            t.alignment_start(),
            r.alignment_start(),
            "record {i}: position"
        );
        assert_eq!(
            t.mapping_quality(),
            r.mapping_quality(),
            "record {i}: mapping quality"
        );
        assert_eq!(t.cigar(), r.cigar(), "record {i}: cigar");
        assert_eq!(
            t.mate_reference_sequence_id(),
            r.mate_reference_sequence_id(),
            "record {i}: mate reference id"
        );
        assert_eq!(
            t.mate_alignment_start(),
            r.mate_alignment_start(),
            "record {i}: mate position"
        );
        assert_eq!(
            t.template_length(),
            r.template_length(),
            "record {i}: template length"
        );
        assert_eq!(
            t.sequence().as_ref(),
            r.sequence().as_ref(),
            "record {i}: sequence"
        );
        assert_eq!(
            t.quality_scores().as_ref(),
            r.quality_scores().as_ref(),
            "record {i}: quality scores\n{}\n{}",
            describe(t),
            describe(r)
        );
    }
}

#[test]
fn unmapped_records_preserve_iupac_sequence() {
    use kira_ls_aligner::io::SamFormatter;
    use kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch;
    use kira_ls_aligner::types::ReadRecord;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ref.fa");
    std::fs::write(&path, b">chrT\nACGT\n").unwrap();
    let formatter = SamFormatter::new(read_reference(&path).unwrap().into());
    let mut read = ReadRecord::new_unpaired("iupac".to_string(), b"NNNN".to_vec(), None);
    read.original_seq = Some(b"RYKN".to_vec());
    let mut sam = Vec::new();
    formatter.append_unmapped(&mut sam, &read);
    let sam_seq = sam.split(|&b| b == b'\t').nth(9).unwrap();
    assert_eq!(sam_seq, b"RYKN");

    let mut records = Vec::new();
    append_batch(
        ScoredBatch {
            reads: vec![read],
            alignments: vec![Vec::new()],
            xa_has_alt: vec![false],
            unmapped_mate_info: vec![None],
            stats: Default::default(),
        },
        1,
        &mut records,
    )
    .unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].sequence().as_ref(), sam_seq);
}

#[test]
fn asymmetric_hard_clips_keep_oriented_bases_and_qualities() {
    use kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch;
    use kira_ls_aligner::types::{Alignment, AlignmentKind, CigarKind, CigarOp, ReadRecord};

    for (is_rev, sequence, qualities) in [
        (false, b"CGTT", [1, 2, 3, 4]),
        (true, b"GCAA", [6, 5, 4, 3]),
    ] {
        let read = ReadRecord::new_unpaired(
            "clipped".to_string(),
            b"ACGTTGCA".to_vec(),
            Some((33..41).collect()),
        );
        let alignment = Alignment {
            kind: AlignmentKind::DpAligned,
            ref_id: 0,
            ref_start: 0,
            ref_end: 4,
            read_start: 1,
            read_end: 5,
            cigar: vec![
                CigarOp {
                    len: 1,
                    op: CigarKind::SoftClip,
                },
                CigarOp {
                    len: 4,
                    op: CigarKind::Match,
                },
                CigarOp {
                    len: 3,
                    op: CigarKind::SoftClip,
                },
            ],
            score: 4,
            mapq: 60,
            is_rev,
            is_secondary: false,
            is_supplementary: true,
            nm: 0,
            md: "4".to_string(),
            as_score: 4,
            xs_score: None,
            xs_strand: None,
            mate: Default::default(),
        };
        let mut primary = alignment.clone();
        primary.is_supplementary = false;
        let mut bad_primary = primary.clone();
        bad_primary.cigar[1].len -= 1;
        let mut records = Vec::new();
        let error = append_batch(
            ScoredBatch {
                reads: vec![read.clone()],
                alignments: vec![vec![bad_primary]],
                xa_has_alt: vec![false],
                unmapped_mate_info: vec![None],
                stats: Default::default(),
            },
            1,
            &mut records,
        )
        .unwrap_err();
        assert!(format!("{error:#}").contains("CIGAR query length differs"));
        assert!(records.is_empty());
        append_batch(
            ScoredBatch {
                reads: vec![read],
                alignments: vec![vec![primary, alignment]],
                xa_has_alt: vec![false],
                unmapped_mate_info: vec![None],
                stats: Default::default(),
            },
            1,
            &mut records,
        )
        .unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[1].sequence().as_ref(), sequence);
        assert_eq!(records[1].quality_scores().as_ref(), qualities);
    }
}

/// The bridge deliberately drops tags nothing downstream reads, but `NM` feeds
/// the NM-aware quality weighting and must survive.
#[test]
fn nm_tag_is_preserved() {
    use noodles_sam::alignment::record::data::field::Tag;

    let dir = tempfile::tempdir().unwrap();
    let (ref_path, reads) = make_fixture(dir.path());
    let aligner = build_aligner(&ref_path);
    let index = Index::build(read_reference(&ref_path).unwrap(), IndexConfig::default());
    let mut recs: Vec<RecordBuf> = Vec::new();
    aligner
        .align_streaming(index, &reads, |batch| append_batch(batch, 1, &mut recs))
        .unwrap();

    let mapped: Vec<&RecordBuf> = recs
        .iter()
        .filter(|r| u16::from(r.flags()) & 0x4 == 0)
        .collect();
    assert!(!mapped.is_empty(), "no mapped records");
    assert!(
        mapped
            .iter()
            .all(|r| r.data().get(&Tag::EDIT_DISTANCE).is_some()),
        "every mapped record must carry NM"
    );
    // The fixture plants mismatches, so at least one NM must be non-zero —
    // otherwise a bridge that always wrote 0 would pass the check above.
    assert!(
        mapped.iter().any(|r| matches!(
            r.data().get(&Tag::EDIT_DISTANCE),
            Some(v) if v.as_int().unwrap_or(0) > 0
        )),
        "expected some non-zero NM values"
    );
}

#[test]
#[ignore = "requires samtools"]
fn solid_markdup_keeps_the_same_whole_template_as_samtools() {
    use std::fs::OpenOptions;
    use std::path::PathBuf;
    use std::process::{Command, Output};

    fn run(cmd: &mut Command) -> Output {
        let output = cmd.output().unwrap();
        assert!(
            output.status.success(),
            "{cmd:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        output
    }

    let dir = tempfile::tempdir().unwrap();
    let (reference_path, reads) = make_fixture(dir.path());
    let reference = dna(200_000, 0xC0FFEE);
    let r1 = std::str::from_utf8(&reference[70_000..70_150]).unwrap();
    let r2: Vec<u8> = reference[70_200..70_350]
        .iter()
        .rev()
        .map(|&base| complement(base))
        .collect();
    let r2 = std::str::from_utf8(&r2).unwrap();
    let mut f1 = OpenOptions::new().append(true).open(&reads[0]).unwrap();
    let mut f2 = OpenOptions::new().append(true).open(&reads[1]).unwrap();
    for (name, q1, q2) in [("dupA", "I", "5"), ("dupB", "?", "D")] {
        writeln!(f1, "@{name}/1\n{r1}\n+\n{}", q1.repeat(r1.len())).unwrap();
        writeln!(f2, "@{name}/2\n{r2}\n+\n{}", q2.repeat(r2.len())).unwrap();
    }
    drop((f1, f2));

    let dump = dir.path().join("solid.bam");
    let unmarked = dir.path().join("unmarked.bam");
    let run_solid = |bam: &std::path::Path, markdup: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_kira-bt"));
        cmd.args(["solid", "--aligner-ref"])
            .arg(&reference_path)
            .arg("--aligner-r1")
            .arg(&reads[0])
            .arg("--aligner-r2")
            .arg(&reads[1])
            .args(["--aligner-insert-size", "0,1000,350,50", "--threads", "2"])
            .arg("-o")
            .arg(dir.path().join("out.vcf"))
            .env("KIRA_SOLID_DUMP_BAM", bam)
            .env("KIRA_BT_NO_PROGRESS", "1");
        if markdup {
            cmd.arg("--bam-markdup");
        }
        run(&mut cmd);
    };
    run_solid(&dump, true);
    run_solid(&unmarked, false);

    let samtools = std::env::var_os("SAMTOOLS")
        .map(PathBuf::from)
        .unwrap_or_else(|| "samtools".into());
    let names = dir.path().join("names.bam");
    let mates = dir.path().join("mates.bam");
    let coords = dir.path().join("coords.bam");
    let expected = dir.path().join("expected.bam");
    run(Command::new(&samtools)
        .args(["sort", "-n", "-o"])
        .arg(&names)
        .arg(&unmarked));
    run(Command::new(&samtools)
        .args(["fixmate", "-m"])
        .arg(&names)
        .arg(&mates));
    run(Command::new(&samtools)
        .args(["sort", "-o"])
        .arg(&coords)
        .arg(&mates));
    run(Command::new(&samtools)
        .arg("markdup")
        .arg(&coords)
        .arg(&expected));

    let duplicate_flags = |bam: &std::path::Path| -> Vec<(String, bool, bool)> {
        let output = run(Command::new(&samtools).arg("view").arg(bam));
        let sam = String::from_utf8(output.stdout).unwrap();
        let mut flags: Vec<_> = sam
            .lines()
            .filter_map(|line| {
                let mut fields = line.split('\t');
                let name = fields.next()?;
                if name != "dupA" && name != "dupB" {
                    return None;
                }
                let bits: u16 = fields.next().unwrap().parse().unwrap();
                assert_eq!(bits & 4, 0);
                Some((name.to_owned(), bits & 64 != 0, bits & 1024 != 0))
            })
            .collect();
        flags.sort();
        flags
    };
    let oracle = duplicate_flags(&expected);
    assert_eq!(
        oracle,
        [
            ("dupA".to_string(), false, true),
            ("dupA".to_string(), true, true),
            ("dupB".to_string(), false, false),
            ("dupB".to_string(), true, false),
        ]
    );
    assert_eq!(duplicate_flags(&dump), oracle);
}

#[test]
fn invalid_scored_batch_does_not_append_any_records() {
    use kira_ls_aligner::pipeline::stage5_scoring::ScoredBatch;
    use kira_ls_aligner::types::ReadRecord;

    let mut records = vec![RecordBuf::default()];
    let bad = ScoredBatch {
        reads: vec![ReadRecord::new_unpaired(
            "missing".into(),
            b"ACGT".to_vec(),
            None,
        )],
        alignments: vec![],
        xa_has_alt: vec![false],
        unmapped_mate_info: vec![None],
        stats: Default::default(),
    };
    let error = append_batch(bad, 1, &mut records).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("inconsistent scored batch lengths")
    );
    assert_eq!(records.len(), 1);

    let bad = ScoredBatch {
        reads: vec![
            ReadRecord::new_unpaired("valid".into(), b"A".to_vec(), None),
            ReadRecord::new_unpaired("bad-qual".into(), b"ACGT".to_vec(), Some(vec![33])),
        ],
        alignments: vec![vec![], vec![]],
        xa_has_alt: vec![false; 2],
        unmapped_mate_info: vec![None; 2],
        stats: Default::default(),
    };
    let error = append_batch(bad, 1, &mut records).unwrap_err();
    assert!(error.to_string().contains("read bad-qual"));
    assert_eq!(records.len(), 1);
}
