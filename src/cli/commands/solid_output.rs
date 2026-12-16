use crate::csi::{BinIndex, IndexKind, build_index};
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use tempfile::NamedTempFile;

use anyhow::{Context, Result, ensure};

use crate::call::GvcfBlocker;
use crate::cli::args::SolidArgs;
use crate::vcf::sink::{OutputKind, StreamingVcfSink, parse_output_type};

pub(super) struct SolidOutput {
    sink: StreamingVcfSink,
    staged: Option<NamedTempFile>,
    blocks: Option<Blocks>,
    partial: Vec<u8>,
}

impl SolidOutput {
    pub(super) fn new(args: &SolidArgs, path: &Path) -> Result<Self> {
        let format = args.output_type.as_deref().unwrap_or("v");
        ensure!(
            matches!(format, "v" | "z" | "b"),
            "invalid SOLID output type"
        );
        let kind = parse_output_type(format)?;
        if let Some(index) = args.write_index.as_deref() {
            ensure!(
                path != Path::new("-"),
                "--write-index requires an output file"
            );
            ensure!(matches!(index, "tbi" | "csi"), "invalid index format");
            ensure!(kind != OutputKind::Vcf, "--write-index requires -Oz or -Ob");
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
            sink: StreamingVcfSink::new(Some(path), kind),
            staged: None,
            blocks,
            partial: Vec::new(),
        })
    }

    pub(super) fn finish(mut self) -> Result<()> {
        ensure!(self.partial.is_empty(), "incomplete SOLID VCF record");
        if let Some(blocks) = self.blocks {
            blocks.finish(&mut self.sink)?;
        }
        self.sink.finish()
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

    pub(super) fn finish_local(mut self, args: &SolidArgs) -> Result<()> {
        let staged = self.staged.take();
        self.finish()?;
        if let Some(temp) = staged {
            Self::publish(args, temp, &args.output, true)?;
        }
        Ok(())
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

#[derive(Default)]
struct Blocks {
    bins: Vec<u32>,
    open: Option<Block>,
    pending: Option<Block>,
    variant_chrom: String,
    variant_end: u64,
}

struct Block {
    chrom: String,
    start: u64,
    end: u64,
    base: String,
    gt: String,
    depth: u32,
    bin: usize,
    shallow: Option<String>,
}

impl Block {
    fn emit(&self, sink: &mut impl Write) -> Result<()> {
        if let Some(line) = &self.shallow {
            writeln!(sink, "{line}")?;
            return Ok(());
        }
        writeln!(
            sink,
            "{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={};MIN_DP={}\tGT:DP\t{}:{}",
            self.chrom, self.start, self.base, self.end, self.depth, self.gt, self.depth
        )?;
        Ok(())
    }
}

impl Blocks {
    fn advance(&mut self, sink: &mut impl Write) -> Result<()> {
        if let Some(site) = self.pending.take() {
            if let Some(block) = &mut self.open
                && site.bin > 0
                && site.bin == block.bin
                && site.chrom == block.chrom
                && site.start == block.end + 1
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

    fn finish(mut self, sink: &mut impl Write) -> Result<()> {
        self.advance(sink)?;
        if let Some(block) = self.open {
            block.emit(sink)?;
        }
        Ok(())
    }

    fn push(&mut self, line: &str, sink: &mut impl Write) -> Result<()> {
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
        let pos = fields[1].parse::<u32>()? as u64;
        ensure!(
            pos > 0 && !fields[3].is_empty() && fields[3].is_ascii(),
            "invalid SOLID coordinate or REF"
        );
        let reference = matches!(fields[4], "." | "<*>" | "<NON_REF>");
        if self
            .pending
            .as_ref()
            .is_some_and(|s| s.chrom == chrom && s.start == pos)
        {
            if reference {
                return Ok(());
            }
            self.pending = None;
        }
        self.advance(sink)?;
        if reference && self.variant_chrom == chrom && pos <= self.variant_end {
            return Ok(());
        }
        let sample = |key| {
            fields[8]
                .split(':')
                .zip(fields[9].split(':'))
                .find_map(|(name, value)| (name == key).then_some(value))
        };
        let gt = sample("GT").unwrap_or(".");
        if reference && matches!(gt, "0" | "0/0" | "0|0") {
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
                row.join("\t")
            });
            self.pending = Some(Block {
                chrom: chrom.to_owned(),
                start: pos,
                end: pos,
                base: fields[3][..1].to_owned(),
                gt: gt.to_owned(),
                depth,
                bin,
                shallow,
            });
        } else {
            if let Some(block) = self.open.take() {
                block.emit(sink)?;
            }
            if !reference {
                if self.variant_chrom != chrom {
                    self.variant_chrom = chrom.to_owned();
                    self.variant_end = 0;
                }
                self.variant_end = self.variant_end.max(pos + fields[3].len() as u64 - 1);
            }
            writeln!(sink, "{line}")?;
        }
        Ok(())
    }
}
