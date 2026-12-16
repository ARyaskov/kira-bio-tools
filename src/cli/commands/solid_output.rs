use crate::csi::{BinIndex, IndexKind, build_index};
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use tempfile::NamedTempFile;

use anyhow::{Context, Result, ensure};

use super::mpileup::{CallRow, PileupWriter};
use super::solid_report::{FinalSink, OutputStats};
use crate::bcf::{SiteRecord, SiteValue};
use crate::call::GvcfBlocker;
use crate::cli::args::SolidArgs;
use crate::vcf::sink::{OutputKind, StreamingVcfSink, parse_output_type};

pub(super) struct SolidOutput {
    sink: FinalSink,
    staged: Option<NamedTempFile>,
    blocks: Option<Blocks>,
    partial: Vec<u8>,
}

impl SolidOutput {
    pub(super) fn new(args: &SolidArgs, path: &Path) -> Result<Self> {
        let format = args.output_type.as_deref().unwrap_or("v");
        ensure!(
            matches!(format, "v" | "z" | "b" | "u"),
            "invalid SOLID output type"
        );
        let kind = parse_output_type(format)?;
        if let Some(index) = args.write_index.as_deref() {
            ensure!(
                path != Path::new("-"),
                "--write-index requires an output file"
            );
            ensure!(matches!(index, "tbi" | "csi"), "invalid index format");
            ensure!(
                matches!(format, "z" | "b"),
                "--write-index requires -Oz or -Ob"
            );
            ensure!(
                index != "tbi" || matches!(kind, OutputKind::VcfGz(_)),
                "TBI requires -Oz"
            );
        }
        let blocks = args
            .gvcf
            .as_deref()
            .map(GvcfBlocker::parse_bins)
            .transpose()?
            .map(|bins| Blocks {
                bins,
                ..Default::default()
            });
        Ok(Self {
            sink: FinalSink {
                writer: StreamingVcfSink::new(Some(path), kind),
                buffer: Vec::new(),
                stats: (args.aligner_report.is_some() || args.collect_metrics)
                    .then(OutputStats::default),
            },
            staged: None,
            blocks,
            partial: Vec::new(),
        })
    }

    pub(super) fn write_site(&mut self, chrom: &str, site: &SiteRecord) -> Result<()> {
        ensure!(self.partial.is_empty(), "incomplete SOLID VCF record");
        if let Some(blocks) = &mut self.blocks {
            blocks.push_typed(chrom, site, &mut self.sink)
        } else {
            self.sink.write_site(chrom, site)
        }
    }

    pub(super) fn finish(mut self) -> Result<Option<OutputStats>> {
        ensure!(self.partial.is_empty(), "incomplete SOLID VCF record");
        if let Some(blocks) = self.blocks {
            blocks.finish(&mut self.sink)?;
        }
        self.sink.writer.finish()?;
        Ok(self.sink.stats)
    }

    pub(super) fn temporary(path: &Path) -> Result<NamedTempFile> {
        Ok(NamedTempFile::new_in(directory(path))?)
    }

    pub(super) fn publication_lock(path: &Path) -> Result<fs::File> {
        #[cfg(unix)]
        let lock = fs::File::open(directory(path))?;
        #[cfg(not(unix))]
        let lock = fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(false)
            .open(with_suffix(path, "lock"))?;
        lock.lock().context("lock SOLID output for publication")?;
        Ok(lock)
    }

    pub(super) fn local(args: &SolidArgs) -> Result<Self> {
        let path = &args.output;
        if args.export_jobs.is_some() {
            return Self::new(args, path);
        }
        validate_paths(args)?;
        if path == Path::new("-") {
            return Self::new(args, path);
        }
        let temp = Self::temporary(path)?;
        let mut out = Self::new(args, temp.path())?;
        out.staged = Some(temp);
        Ok(out)
    }

    pub(super) fn finish_local(mut self, args: &SolidArgs) -> Result<Option<OutputStats>> {
        let staged = self.staged.take();
        let stats = self.finish()?;
        if let Some(temp) = staged {
            Self::publish(args, temp, &args.output, true)?;
        }
        Ok(stats)
    }

    pub(super) fn publish(
        args: &SolidArgs,
        temp: NamedTempFile,
        path: &Path,
        replace: bool,
    ) -> Result<()> {
        temp.as_file().sync_all()?;
        let index = stage_index(args, temp.path())?;
        let _lock = Self::publication_lock(path)?;
        check_target(path)?;
        let existing = path.try_exists()?;
        ensure!(
            replace || !existing,
            "output already exists: {}",
            path.display()
        );
        for sidecar in index_paths(path) {
            check_target(&sidecar)?;
            ensure!(
                existing || !sidecar.try_exists()?,
                "orphan index already exists: {}",
                sidecar.display()
            );
        }
        if existing {
            for sidecar in index_paths(path) {
                if sidecar.try_exists()? {
                    BinIndex::load(&sidecar).with_context(|| {
                        format!(
                            "refusing to remove unrecognized index {}",
                            sidecar.display()
                        )
                    })?;
                }
            }
            clear_indexes(path, None)?;
            temp.persist(path)?;
        } else {
            temp.persist_noclobber(path)?;
        }
        if let Some((file, ext)) = index {
            file.persist_noclobber(with_suffix(path, ext))?;
        }
        Ok(())
    }

    pub(super) fn index(args: &SolidArgs, path: &Path) -> Result<()> {
        check_target(path)?;
        if let Some((file, ext)) = stage_index(args, path)? {
            let dest = with_suffix(path, ext);
            check_target(&dest)?;
            clear_indexes(path, Some(&dest))?;
            file.persist(dest)?;
        }
        Ok(())
    }
}

fn directory(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(".");
    name.push(suffix);
    name.into()
}

fn index_paths(path: &Path) -> [PathBuf; 2] {
    [with_suffix(path, "csi"), with_suffix(path, "tbi")]
}

fn check_target(path: &Path) -> Result<()> {
    match fs::symlink_metadata(path) {
        Ok(meta) => {
            ensure!(
                meta.is_file(),
                "expected a regular output file: {}",
                path.display()
            );
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                ensure!(
                    meta.nlink() == 1,
                    "refusing a hard-linked output: {}",
                    path.display()
                );
            }
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    Ok(())
}

fn normalized(path: &Path) -> Result<PathBuf> {
    if path.try_exists()? {
        return Ok(path.canonicalize()?);
    }
    Ok(directory(path)
        .canonicalize()?
        .join(path.file_name().context("missing filename")?))
}

fn validate_paths(args: &SolidArgs) -> Result<()> {
    let mut targets = Vec::new();
    if args.output != Path::new("-") {
        targets.push(args.output.clone());
        targets.extend(index_paths(&args.output));
    }
    if args.window_mb == 0 {
        targets.extend(std::env::var_os("KIRA_SOLID_DUMP_BAM").map(PathBuf::from));
    }
    targets.extend(args.aligner_report.clone());
    if targets.is_empty() {
        return Ok(());
    }
    let fai = with_suffix(&args.aligner_ref, "fai");
    let inputs = [
        Some(&args.aligner_ref),
        Some(&fai),
        Some(&args.aligner_r1),
        args.aligner_r2.as_ref(),
        args.aligner_index.as_ref(),
        args.aligner_mapq_file.as_ref(),
        args.call_ploidy_file.as_ref(),
    ];
    let mut paths = std::collections::HashSet::new();
    for input in inputs.into_iter().flatten() {
        paths.insert(normalized(input)?);
    }
    for target in targets {
        check_target(&target)?;
        ensure!(
            paths.insert(normalized(&target)?),
            "SOLID input and output paths must be separate: {}",
            target.display()
        );
    }
    Ok(())
}

fn clear_indexes(path: &Path, keep: Option<&Path>) -> Result<()> {
    for index in index_paths(path) {
        if Some(index.as_path()) != keep && index.try_exists()? {
            check_target(&index)?;
            if keep.is_some() {
                BinIndex::load(&index)
                    .context("refusing to remove unrecognized alternate index")?;
            }
            fs::remove_file(index)?;
        }
    }
    Ok(())
}

fn stage_index<'a>(args: &'a SolidArgs, data: &Path) -> Result<Option<(NamedTempFile, &'a str)>> {
    let Some(ext) = args.write_index.as_deref() else {
        return Ok(None);
    };
    let kind = match ext {
        "csi" => IndexKind::Csi,
        "tbi" => IndexKind::Tbi,
        _ => anyhow::bail!("invalid index type"),
    };
    let index = NamedTempFile::new_in(directory(data))?;
    let built = build_index(data, index.path(), kind, None)?;
    index.as_file().sync_all()?;
    let loaded = BinIndex::load(index.path())?;
    ensure!(
        loaded.to_bytes() == built.to_bytes(),
        "SOLID index verification failed"
    );
    Ok(Some((index, ext)))
}

impl Write for SolidOutput {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let Some(blocks) = &mut self.blocks else {
            return self.sink.write(buf);
        };
        for part in buf.split_inclusive(|b| *b == b'\n') {
            self.partial.extend_from_slice(part);
            if part.ends_with(b"\n") {
                let line = std::str::from_utf8(&self.partial).map_err(io::Error::other)?;
                blocks
                    .push(line.trim_end(), &mut self.sink)
                    .map_err(io::Error::other)?;
                self.partial.clear();
            }
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.sink.flush()
    }
}

impl PileupWriter for SolidOutput {
    fn typed_blocks(&self) -> Option<u32> {
        self.blocks.as_ref().and_then(|b| b.bins.first().copied())
    }

    fn write_sites(&mut self, data: &[u8], rows: &[CallRow], contigs: &[String]) -> Result<()> {
        ensure!(
            data.is_empty() || rows.is_empty(),
            "mixed SOLID output records"
        );
        self.write_all(data)?;
        for row in rows {
            let chrom = contigs.get(row.ref_id).context("missing SOLID contig")?;
            self.write_site(chrom, &row.record)?;
        }
        Ok(())
    }
}

#[derive(Default)]
struct Blocks {
    bins: Vec<u32>,
    open: Option<Block>,
    pending: Option<Block>,
    variant_chrom: String,
    variant_end: u64,
}

enum Shallow {
    Site(SiteRecord),
    Line(String),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReferenceGt {
    Haploid,
    Diploid,
    Phased,
}

struct Block {
    chrom: String,
    start: u32,
    end: u32,
    base: u8,
    gt: ReferenceGt,
    depth: u32,
    bin: usize,
    shallow: Option<Shallow>,
}

impl Block {
    fn emit(self, sink: &mut FinalSink) -> Result<()> {
        match self.shallow {
            Some(Shallow::Site(site)) => return sink.write_site(&self.chrom, &site),
            Some(Shallow::Line(line)) => return writeln!(sink, "{line}").map_err(Into::into),
            None => {}
        }
        if !sink.writer.is_bcf() {
            let gt = match self.gt {
                ReferenceGt::Haploid => "0",
                ReferenceGt::Diploid => "0/0",
                ReferenceGt::Phased => "0|0",
            };
            return sink.write_reference_block(
                &self.chrom,
                self.start,
                self.end,
                self.base,
                gt,
                self.depth,
            );
        }
        let depth = i32::try_from(self.depth)?;
        let gt = match self.gt {
            ReferenceGt::Haploid => SiteValue::Genotype(vec![Some(0)]),
            ReferenceGt::Diploid => SiteValue::Genotype(vec![Some(0), Some(0)]),
            ReferenceGt::Phased => SiteValue::PhasedHomRef,
        };
        let site = SiteRecord {
            pos: self.start,
            alleles: vec![char::from(self.base).to_string(), "<NON_REF>".into()],
            qual: None,
            info: vec![
                ("END", SiteValue::Int(i32::try_from(self.end)?)),
                ("MIN_DP", SiteValue::Int(depth)),
            ],
            format: vec![("GT", gt), ("DP", SiteValue::Int(depth))],
        };
        sink.write_site(&self.chrom, &site)
    }
}

impl Blocks {
    fn advance(&mut self, sink: &mut FinalSink) -> Result<()> {
        if let Some(site) = self.pending.take() {
            if let Some(block) = &mut self.open
                && site.bin > 0
                && site.bin == block.bin
                && site.chrom == block.chrom
                && Some(site.start) == block.end.checked_add(1)
                && site.gt == block.gt
            {
                block.depth = block.depth.min(site.depth);
                block.end = site.start;
            } else if let Some(block) = self.open.replace(site) {
                block.emit(sink)?;
            }
        }
        Ok(())
    }

    fn finish(mut self, sink: &mut FinalSink) -> Result<()> {
        self.advance(sink)?;
        if let Some(block) = self.open {
            block.emit(sink)?;
        }
        Ok(())
    }

    fn start_site(
        &mut self,
        chrom: &str,
        pos: u32,
        reference: bool,
        sink: &mut FinalSink,
    ) -> Result<bool> {
        if self
            .pending
            .as_ref()
            .is_some_and(|s| s.chrom == chrom && s.start == pos)
        {
            if reference {
                return Ok(false);
            }
            self.pending = None;
        }
        self.advance(sink)?;
        Ok(!reference || self.variant_chrom != chrom || u64::from(pos) > self.variant_end)
    }

    fn finish_site(
        &mut self,
        chrom: &str,
        pos: u32,
        span: usize,
        reference: bool,
        sink: &mut FinalSink,
    ) -> Result<()> {
        if let Some(block) = self.open.take() {
            block.emit(sink)?;
        }
        if !reference {
            if self.variant_chrom != chrom {
                self.variant_chrom = chrom.to_owned();
                self.variant_end = 0;
            }
            self.variant_end = self.variant_end.max(u64::from(pos) + span as u64 - 1);
        }
        Ok(())
    }

    fn push_typed(&mut self, chrom: &str, site: &SiteRecord, sink: &mut FinalSink) -> Result<()> {
        let pos = site.pos;
        let reference = site
            .alleles
            .first()
            .context("missing SOLID reference allele")?;
        ensure!(
            pos > 0 && !reference.is_empty() && reference.is_ascii(),
            "invalid SOLID coordinate or REF"
        );
        let is_reference = site.alleles.len() == 1
            || (site.alleles.len() == 2
                && matches!(site.alleles[1].as_str(), "." | "<*>" | "<NON_REF>"));
        if !self.start_site(chrom, pos, is_reference, sink)? {
            return Ok(());
        }
        let field = |key: &str| {
            site.format
                .iter()
                .find(|(tag, _)| *tag == key)
                .map(|(_, v)| v)
        };
        let genotype = match field("GT") {
            Some(SiteValue::PhasedHomRef) => Some(ReferenceGt::Phased),
            Some(SiteValue::Genotype(alleles)) => match alleles.as_slice() {
                [Some(0)] => Some(ReferenceGt::Haploid),
                [Some(0), Some(0)] => Some(ReferenceGt::Diploid),
                _ => None,
            },
            _ => None,
        };
        if is_reference && let Some(gt) = genotype {
            let Some(SiteValue::Int(dp)) = field("DP") else {
                anyhow::bail!("missing FORMAT/DP for gVCF");
            };
            let depth = u32::try_from(*dp).context("negative FORMAT/DP for gVCF")?;
            let bin = self.bins.partition_point(|&limit| limit <= depth);
            let shallow = (bin == 0).then(|| {
                let mut record = site.clone();
                record.info.push(("MIN_DP", SiteValue::Int(*dp)));
                Shallow::Site(record)
            });
            self.pending = Some(Block {
                chrom: chrom.to_owned(),
                start: pos,
                end: pos,
                base: reference.as_bytes()[0],
                gt,
                depth,
                bin,
                shallow,
            });
        } else {
            self.finish_site(chrom, pos, reference.len(), is_reference, sink)?;
            sink.write_site(chrom, site)?;
        }
        Ok(())
    }

    fn push(&mut self, line: &str, sink: &mut FinalSink) -> Result<()> {
        if line.starts_with('#') {
            if line.starts_with("#CHROM\t") {
                writeln!(
                    sink,
                    "##ALT=<ID=NON_REF,Description=\"Any non-reference allele\">"
                )?;
                writeln!(
                    sink,
                    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the reference block\">"
                )?;
                writeln!(
                    sink,
                    "##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum depth in the reference block\">"
                )?;
            }
            writeln!(sink, "{line}")?;
            return Ok(());
        }
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(fields.len() == 10, "expected a single-sample SOLID record");
        let chrom = fields[0];
        let pos = fields[1].parse::<u32>()?;
        ensure!(
            pos > 0 && !fields[3].is_empty() && fields[3].is_ascii(),
            "invalid SOLID coordinate or REF"
        );
        let reference = matches!(fields[4], "." | "<*>" | "<NON_REF>");
        if !self.start_site(chrom, pos, reference, sink)? {
            return Ok(());
        }
        let sample = |key| {
            fields[8]
                .split(':')
                .zip(fields[9].split(':'))
                .find_map(|(name, value)| (name == key).then_some(value))
        };
        let genotype = match sample("GT") {
            Some("0") => Some(ReferenceGt::Haploid),
            Some("0/0") => Some(ReferenceGt::Diploid),
            Some("0|0") => Some(ReferenceGt::Phased),
            _ => None,
        };
        if reference && let Some(gt) = genotype {
            let depth = sample("DP")
                .context("missing FORMAT/DP for gVCF")?
                .parse()?;
            let bin = self.bins.partition_point(|&limit| limit <= depth);
            let shallow = (bin == 0).then(|| {
                let info = if fields[7] == "." {
                    format!("MIN_DP={depth}")
                } else {
                    format!("{};MIN_DP={depth}", fields[7])
                };
                let mut row = fields.clone();
                row[7] = &info;
                Shallow::Line(row.join("\t"))
            });
            self.pending = Some(Block {
                chrom: chrom.to_owned(),
                start: pos,
                end: pos,
                base: fields[3].as_bytes()[0],
                gt,
                depth,
                bin,
                shallow,
            });
        } else {
            self.finish_site(chrom, pos, fields[3].len(), reference, sink)?;
            writeln!(sink, "{line}")?;
        }
        Ok(())
    }
}
