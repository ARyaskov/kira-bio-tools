use std::io::{self, Write};
use std::path::Path;

use anyhow::{Context, Result, ensure};

use crate::call::GvcfBlocker;
use crate::cli::args::SolidArgs;
use crate::vcf::sink::{OutputKind, StreamingVcfSink, parse_output_type, write_output_index};

pub(super) struct SolidOutput {
    sink: StreamingVcfSink,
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

    pub(super) fn index(args: &SolidArgs, path: &Path) -> Result<()> {
        if let Some(format) = &args.write_index {
            write_output_index(Some(path), format)?;
        }
        Ok(())
    }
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
