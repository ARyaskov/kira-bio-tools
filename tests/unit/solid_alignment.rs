use std::fs::{self, File};
use std::io::{BufWriter, Write};

use super::*;
use crate::cli::commands::solid_records::append_batch_with_tags;
use kira_ls_aligner::cli::commands::mem::{FusedAlignerParams, build_short_pe_aligner};
use kira_ls_aligner::index::IndexConfig;
use kira_ls_aligner::io::read_reference;
use kira_ls_aligner::pipeline::insert_estimate::MIN_SAMPLES;
use kira_ls_aligner::seq::reverse_complement;
use noodles_sam::alignment::RecordBuf;

#[test]
fn calibrated_restart_matches_uninterrupted_alignment_records() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let reference = temp.path().join("ref.fa");
    let mut random = 1224_u64;
    let bases: Vec<_> = (0..4000)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(random >> 62) as usize]
        })
        .collect();
    fs::write(&reference, [b">chr1\n", bases.as_slice(), b"\n"].concat())?;
    let paths = [temp.path().join("r1.fq"), temp.path().join("r2.fq")];
    let mut r1 = BufWriter::new(File::create(&paths[0])?);
    let mut r2 = BufWriter::new(File::create(&paths[1])?);
    const LEN: usize = 80;
    const FRAGMENT: usize = 1400;
    const TAIL: usize = 3;
    for pair in 0..MIN_SAMPLES + TAIL {
        let start = 100 + pair % 80;
        let end = start + FRAGMENT;
        for (writer, seq) in [
            (&mut r1, bases[start..start + LEN].to_vec()),
            (&mut r2, reverse_complement(&bases[end - LEN..end])),
        ] {
            writeln!(writer, "@pair{pair}")?;
            writer.write_all(&seq)?;
            writer.write_all(b"\n+\n")?;
            writer.write_all(&[b'I'; LEN])?;
            writer.write_all(b"\n")?;
        }
    }
    drop((r1.into_inner()?, r2.into_inner()?));
    let batch_bases = (MIN_SAMPLES / 2) * (2 * LEN);
    let (aligner, _) = build_short_pe_aligner(&FusedAlignerParams {
        reference: reference.clone(),
        index: None,
        threads: 2,
        num_p_threads: None,
        num_e_threads: None,
        batch_bases,
        read_group: None,
        paired: true,
        interleaved: false,
        insert_size: None,
        insert_window: "0,1000,200,50".into(),
        n_read_files: 2,
    })?;
    let build_index = || -> Result<Index> {
        Ok(Index::build(
            read_reference(&reference)?,
            IndexConfig {
                short_w: 11,
                ..IndexConfig::default()
            },
        ))
    };
    let mut expected = Vec::<RecordBuf>::new();
    aligner.align_streaming(build_index()?, &paths, |scored| {
        append_batch_with_tags(scored, 1, true, None, false, &mut expected)
    })?;
    assert_eq!(expected.len(), 2 * (MIN_SAMPLES + TAIL));
    let mut observed = Vec::new();
    let mut stream = ReadStream::new_multi_with_mode(&paths, batch_bases, IngestMode::TwoFile)?;
    let mut calibration = BatchAligner::new(&aligner, build_index()?, None)?;
    let mut pilot = Vec::new();
    for batch_index in 0..2 {
        let reads = stream.next_batch()?.unwrap();
        calibration.align_reads(reads.clone())?;
        pilot.push(reads);

        if batch_index == 0 {
            assert_eq!(calibration.locked_model()?, None);
        }
    }
    let model = calibration
        .locked_model()?
        .expect("calibration must reach the sample threshold");
    assert_eq!(model.mean, FRAGMENT as u32);
    for reads in pilot {
        append_batch_with_tags(
            calibration.align_reads(reads)?,
            1,
            true,
            None,
            false,
            &mut observed,
        )?;
    }
    drop(calibration);
    let restored = serde_json::from_slice(&serde_json::to_vec(&model)?)?;
    let mut worker = BatchAligner::new(&aligner, build_index()?, Some(restored))?;
    let tail = stream.next_batch()?.unwrap();
    let mut uncalibrated = BatchAligner::new(&aligner, build_index()?, None)?;
    let mut wrong_tail = Vec::new();
    append_batch_with_tags(
        uncalibrated.align_reads(tail.clone())?,
        1,
        true,
        None,
        false,
        &mut wrong_tail,
    )?;
    append_batch_with_tags(
        worker.align_reads(tail)?,
        1,
        true,
        None,
        false,
        &mut observed,
    )?;
    assert!(stream.next_batch()?.is_none());
    let expected_tail = &expected[2 * MIN_SAMPLES..];
    assert!(
        expected_tail
            .iter()
            .all(|r| r.flags().is_properly_segmented())
    );
    assert_ne!(wrong_tail, expected_tail);
    assert_eq!(observed.len(), expected.len());
    for (i, (actual, normal)) in observed.iter().zip(&expected).enumerate() {
        assert_eq!(actual, normal, "alignment record {i}");
    }
    Ok(())
}
