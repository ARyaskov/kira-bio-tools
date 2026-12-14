use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};
use flate2::Compression;
use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;
use tempfile::TempDir;

const BUFFER_SIZE: usize = 256 * 1024;

pub(crate) struct FastqShard {
    pub(crate) paths: [PathBuf; 2],
    pub(crate) first_pair: u64,
    pub(crate) pair_count: u64,
    pub(crate) batch_count: usize,
    _directory: TempDir,
}

pub(crate) struct PairedFastqSharder {
    readers: [Box<dyn BufRead + Send>; 2],
    records: [Vec<u8>; 2],
    batch_bases: usize,
    next_pair: u64,
    eof: bool,
}

impl PairedFastqSharder {
    pub(crate) fn open(r1: &Path, r2: &Path, batch_bases: usize) -> Result<Self> {
        Ok(Self {
            readers: [open_reads(r1)?, open_reads(r2)?],
            records: [Vec::new(), Vec::new()],
            batch_bases,
            next_pair: 0,
            eof: false,
        })
    }

    pub(crate) fn next_shard(
        &mut self,
        scratch: &Path,
        max_batches: NonZeroUsize,
    ) -> Result<Option<FastqShard>> {
        self.shard(scratch, max_batches, self.batch_bases, u64::MAX)
    }

    pub(crate) fn pilot(&mut self, scratch: &Path) -> Result<Option<FastqShard>> {
        use kira_ls_aligner::pipeline::insert_estimate::{MIN_SAMPLES, PILOT_BASES};
        self.shard(scratch, NonZeroUsize::MIN, PILOT_BASES, MIN_SAMPLES as u64)
    }

    fn shard(
        &mut self,
        scratch: &Path,
        max_batches: NonZeroUsize,
        bases_limit: usize,
        pairs_limit: u64,
    ) -> Result<Option<FastqShard>> {
        if self.eof {
            return Ok(None);
        }
        let directory = tempfile::Builder::new()
            .prefix("fastq-shard-")
            .tempdir_in(scratch)
            .context("create FASTQ shard scratch directory")?;
        let paths = [
            directory.path().join("R1.fq.gz"),
            directory.path().join("R2.fq.gz"),
        ];
        let mut writers = [create_output(&paths[0])?, create_output(&paths[1])?];
        let first_pair = self.next_pair;
        let mut batch_count = 0;
        let mut batch_bases = 0;
        let mut pending_pairs = false;
        while batch_count < max_batches.get() {
            let r1 = read_record(&mut *self.readers[0], &mut self.records[0])
                .with_context(|| format!("read R1 at pair {}", self.next_pair + 1))?;
            let r2 = read_record(&mut *self.readers[1], &mut self.records[1])
                .with_context(|| format!("read R2 at pair {}", self.next_pair + 1))?;
            let (r1_bases, r2_bases) = match (r1, r2) {
                (Some(r1), Some(r2)) => (r1, r2),
                (None, None) => {
                    self.eof = true;
                    batch_count += usize::from(pending_pairs);
                    break;
                }
                _ => bail!(
                    "paired FASTQ inputs have unequal record counts at pair {}",
                    self.next_pair + 1
                ),
            };
            for (writer, record) in writers.iter_mut().zip(&self.records) {
                writer.write_all(record).context("write FASTQ shard")?;
            }
            self.next_pair += 1;
            batch_bases += r1_bases + r2_bases;
            pending_pairs = batch_bases < bases_limit && self.next_pair - first_pair < pairs_limit;
            if !pending_pairs {
                batch_bases = 0;
                batch_count += 1;
            }
        }
        if batch_count == 0 {
            return Ok(None);
        }
        for writer in writers {
            writer
                .into_inner()
                .map_err(|err| err.into_error())
                .context("flush FASTQ shard")?
                .finish()
                .context("finish gzip FASTQ shard")?
                .flush()
                .context("flush compressed FASTQ shard")?;
        }
        Ok(Some(FastqShard {
            paths,
            first_pair,
            pair_count: self.next_pair - first_pair,
            batch_count,
            _directory: directory,
        }))
    }
}

fn open_reads(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let file = File::open(path).with_context(|| format!("open FASTQ input {}", path.display()))?;
    let mut raw = BufReader::with_capacity(BUFFER_SIZE, file);
    let gzip = raw
        .fill_buf()
        .with_context(|| format!("read FASTQ input {}", path.display()))?
        .starts_with(&[0x1f, 0x8b]);
    if gzip {
        Ok(Box::new(BufReader::with_capacity(
            BUFFER_SIZE,
            MultiGzDecoder::new(raw),
        )))
    } else {
        Ok(Box::new(raw))
    }
}

type ShardWriter = BufWriter<GzEncoder<BufWriter<File>>>;

fn create_output(path: &Path) -> Result<ShardWriter> {
    let file =
        File::create(path).with_context(|| format!("create FASTQ shard {}", path.display()))?;
    Ok(BufWriter::with_capacity(
        BUFFER_SIZE,
        GzEncoder::new(
            BufWriter::with_capacity(BUFFER_SIZE, file),
            Compression::fast(),
        ),
    ))
}

fn read_record(reader: &mut dyn BufRead, record: &mut Vec<u8>) -> Result<Option<usize>> {
    loop {
        record.clear();
        if reader.read_until(b'\n', record)? == 0 {
            return Ok(None);
        }
        if !trim_line_end(record).is_empty() {
            break;
        }
    }
    ensure!(
        record.first() == Some(&b'@'),
        "FASTQ header must start with @"
    );
    let sequence_start = record.len();
    ensure!(
        reader.read_until(b'\n', record)? != 0,
        "missing FASTQ sequence"
    );
    let plus_start = record.len();
    ensure!(
        reader.read_until(b'\n', record)? != 0 && record[plus_start] == b'+',
        "FASTQ separator must start with +"
    );
    let quality_start = record.len();
    ensure!(
        reader.read_until(b'\n', record)? != 0,
        "missing FASTQ quality"
    );
    let bases = trim_line_end(&record[sequence_start..plus_start]).len();
    ensure!(
        bases == trim_line_end(&record[quality_start..]).len(),
        "FASTQ sequence and quality lengths disagree"
    );
    Ok(Some(bases))
}

fn trim_line_end(line: &[u8]) -> &[u8] {
    let line = line.strip_suffix(b"\n").unwrap_or(line);
    line.strip_suffix(b"\r").unwrap_or(line)
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::io::Read;

    use kira_ls_aligner::io::{IngestMode, ReadStream};

    use super::*;

    fn compress(bytes: &[u8]) -> Vec<u8> {
        let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
        gzip.write_all(bytes).unwrap();
        gzip.finish().unwrap()
    }

    fn decode(path: &Path) -> Vec<u8> {
        let mut output = Vec::new();
        MultiGzDecoder::new(BufReader::new(File::open(path).unwrap()))
            .read_to_end(&mut output)
            .unwrap();
        output
    }

    #[test]
    fn shard_bytes_and_batch_boundaries_match_continuous_input() {
        let directory = tempfile::tempdir().unwrap();
        let r1 = directory.path().join("R1");
        let r2 = directory.path().join("R2");
        let r1_first = b"@a/1 comment\r\nA\r\n+a/1\r\nI\r\n@b/1\nACG\n+\n!!!\n";
        let r1_middle = b"@c/1\nAAAA\n+\n####\n@d/1\nAC\n+\nII\n";
        let r1_last = b"@e/1\r\nT\r\n+\r\nX";
        let r2_first = b"@a/2 other\nGG\n+\nII\n@b/2\nA\n+\nI\n";
        let r2_middle = b"@c/2\nAAA\n+\nIII\n@d/2\nACGGG\n+\nIIIII\n";
        let r2_last = b"@e/2\nG\n+\nI\n";
        fs::write(&r1, [&r1_first[..], r1_middle, r1_last].concat()).unwrap();
        let r2_bytes = [&r2_first[..], r2_middle, r2_last].concat();
        fs::write(
            &r2,
            [compress(&r2_bytes[..20]), compress(&r2_bytes[20..])].concat(),
        )
        .unwrap();

        let batch_bases = 7;
        let mut sharder = PairedFastqSharder::open(&r1, &r2, batch_bases).unwrap();
        let mut continuous =
            ReadStream::new_multi_with_mode(&[r1, r2], batch_bases, IngestMode::TwoFile).unwrap();
        let cases: [(usize, u64, u64, usize, &[u8], &[u8]); 3] = [
            (1, 0, 2, 1, r1_first, r2_first),
            (2, 2, 2, 2, r1_middle, r2_middle),
            (2, 4, 1, 1, r1_last, r2_last),
        ];
        for (max_batches, first_pair, pair_count, batch_count, expected1, expected2) in cases {
            let shard = sharder
                .next_shard(directory.path(), NonZeroUsize::new(max_batches).unwrap())
                .unwrap()
                .unwrap();
            assert_eq!(shard.first_pair, first_pair);
            assert_eq!(shard.pair_count, pair_count);
            assert_eq!(shard.batch_count, batch_count);
            assert_eq!(decode(&shard.paths[0]), expected1);
            assert_eq!(decode(&shard.paths[1]), expected2);

            let mut restarted =
                ReadStream::new_multi_with_mode(&shard.paths, batch_bases, IngestMode::TwoFile)
                    .unwrap();
            for _ in 0..batch_count {
                let actual = restarted.next_batch().unwrap().unwrap();
                let expected = continuous.next_batch().unwrap().unwrap();
                assert_eq!(actual.len(), expected.len());
                for (actual, expected) in actual.iter().zip(expected) {
                    assert_eq!(actual.id, expected.id);
                    assert_eq!(actual.seq, expected.seq);
                    assert_eq!(actual.qual, expected.qual);
                }
            }
            assert!(restarted.next_batch().unwrap().is_none());
        }
        assert!(continuous.next_batch().unwrap().is_none());
        assert!(
            sharder
                .next_shard(directory.path(), NonZeroUsize::MIN)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn bad_input_cannot_publish_a_partial_shard() {
        let directory = tempfile::tempdir().unwrap();
        let scratch = directory.path().join("scratch");
        fs::create_dir(&scratch).unwrap();
        let r1 = directory.path().join("R1");
        let r2 = directory.path().join("R2");
        fs::write(&r1, b"@a/1\nA\n+\nI\n@b/1\nG\n+\nI\n").unwrap();
        for (bad_tail, error) in [
            (&b""[..], "unequal record counts"),
            (&b"@b/2\nG\n+\n"[..], "missing FASTQ quality"),
            (&b"@b/2\nGG\n+\nI\n"[..], "lengths disagree"),
        ] {
            fs::write(&r2, [&b"@a/2\nA\n+\nI\n"[..], bad_tail].concat()).unwrap();
            let mut sharder = PairedFastqSharder::open(&r1, &r2, 1000).unwrap();
            let result = sharder.next_shard(&scratch, NonZeroUsize::MIN);
            let Err(actual) = result else {
                panic!("invalid FASTQ passed sharding");
            };
            assert!(format!("{actual:#}").contains(error), "{actual:#}");
            assert_eq!(fs::read_dir(&scratch).unwrap().count(), 0);
        }
    }
}
