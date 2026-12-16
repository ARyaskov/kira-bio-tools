//! Record-level variant calling, usable without a VCF on disk.

use std::collections::{BTreeSet, HashMap};
use std::fs;
use std::io::{self, Write};
use std::path::PathBuf;

use anyhow::{Context, Result, bail, ensure};

use crate::vcf::structs::VcfRecord;

use super::mcall::{Caller, CallerOpts, ConstrainMode, SampleGroup, TrioFamily};
use super::pedigree::{PloidyRegion, PriorFreqsSpec, ploidy_at_site};
use crate::vcf::header::HeaderInfo;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CallMode {
    Consensus,
    Multiallelic,
}

/// Everything the caller needs that is not a record.
#[derive(Clone, Debug)]
pub struct CallConfig {
    pub mode: CallMode,
    /// Emit only sites with a non-reference call (`-v`).
    pub variants_only: bool,
    pub keep_alts: bool,
    pub consensus_threshold: f64,
    pub emit_gq: bool,
    pub emit_gp: bool,
    pub hide_pl: bool,
    /// Mutation rate prior (`-P`).
    pub theta: f64,
    /// Ploidy applied to every sample unless `ploidy_regions` overrides it.
    pub ploidy: u8,
    /// `--ploidy-file` regions; empty means uniform [`CallConfig::ploidy`].
    pub ploidy_regions: Vec<PloidyRegion>,
    /// Sample → sex, needed to resolve `ploidy_regions`.
    pub sex_map: HashMap<String, String>,
    /// `-s` sample selection.
    pub samples: Option<String>,
    /// `-S` sample selection file.
    pub samples_file: Option<PathBuf>,
    /// `-F`/`--prior-af`: site-specific allele frequencies from INFO tags.
    pub prior_freqs: Option<PriorFreqsSpec>,
    /// `-C trio|alleles`.
    pub constrain: ConstrainMode,
    /// PED file the trios come from (`-S` with `-C trio`).
    pub ped_path: Option<PathBuf>,
    /// `-X`: de-novo rates for SNPs, deletions, insertions.
    pub novel_rate: [f64; 3],
    /// `-G`: sample-group file (`-` puts every sample in its own group).
    pub groups_path: Option<PathBuf>,
    /// `--group-samples-tag`: per-sample allele counts the group frequencies come from.
    pub group_tag: String,
    /// `-g`: gVCF depth thresholds; reference sites are collapsed into blocks.
    pub gvcf: Option<Vec<u32>>,
}

impl Default for CallConfig {
    fn default() -> Self {
        Self {
            mode: CallMode::Multiallelic,
            variants_only: false,
            keep_alts: false,
            consensus_threshold: 0.5,
            emit_gq: false,
            emit_gp: false,
            hide_pl: false,
            theta: 1.1e-3,
            ploidy: 2,
            ploidy_regions: Vec::new(),
            sex_map: HashMap::new(),
            samples: None,
            samples_file: None,
            prior_freqs: None,
            constrain: ConstrainMode::None,
            ped_path: None,
            novel_rate: [1e-8, 1e-9, 1e-9],
            groups_path: None,
            group_tag: "AD".to_string(),
            gvcf: None,
        }
    }
}

impl CallConfig {
    /// Reject ploidy the callers cannot honour, rather than silently calling diploid.
    pub fn validate(&self) -> Result<()> {
        if !self.theta.is_finite() || self.theta < 0.0 {
            bail!("call: prior must be finite and non-negative");
        }
        if !self.consensus_threshold.is_finite() || !(0.0..=1.0).contains(&self.consensus_threshold)
        {
            bail!("call: --pval-threshold must be between 0 and 1");
        }
        if self.mode == CallMode::Consensus && self.emit_gp {
            bail!("call: GP is not supported with the consensus caller");
        }
        let non_diploid = self.ploidy != 2 || self.ploidy_regions.iter().any(|r| r.ploidy != 2);
        if non_diploid && self.mode == CallMode::Consensus {
            bail!(
                "call: the consensus caller (-c) models diploid samples only; use the multiallelic caller (-m) for ploidy != 2"
            );
        }
        if self.ploidy > 2 {
            bail!("call: --ploidy must be 0, 1 or 2 (got {})", self.ploidy);
        }
        if self.gvcf.is_some() {
            if self.variants_only {
                bail!("call: the two options cannot be combined: --variants-only and --gvcf");
            }
            if self.mode == CallMode::Consensus {
                bail!("call: gvcf -g option not functional with -c calling mode");
            }
        }
        for r in &self.ploidy_regions {
            if r.ploidy > 2 {
                bail!(
                    "call: --ploidy-file ploidy must be 0, 1 or 2 (got {} for {}:{}-{})",
                    r.ploidy,
                    r.chrom,
                    r.beg,
                    r.end
                );
            }
        }
        Ok(())
    }
}

/// Per-record caller over a stream of [`VcfRecord`]s; `write_header` first.
pub struct CallStream<W: Write> {
    cfg: CallConfig,
    out: W,
    /// Selected sample indices into the input record's sample columns.
    selected: Vec<usize>,
    /// Names of the selected samples, in output order.
    selected_names: Vec<String>,
    /// Trios over selected-sample indices (`-C trio`).
    families: Vec<TrioFamily>,
    /// Sample groups over selected-sample indices (`-G`).
    groups: Option<Vec<SampleGroup>>,
    uniform_caller: Option<Caller>,
    /// Open gVCF block (`-g`).
    gvcf_block: Option<GvcfBlock>,
    /// Header field numbers, for subsetting A/R/G tags to the kept alleles.
    hdr: HeaderInfo,
    header_written: bool,
    n_written: u64,
}

impl<W: Write> CallStream<W> {
    pub fn new(out: W, cfg: CallConfig) -> Result<Self> {
        cfg.validate()?;
        Ok(Self {
            cfg,
            out,
            selected: Vec::new(),
            selected_names: Vec::new(),
            families: Vec::new(),
            groups: None,
            uniform_caller: None,
            gvcf_block: None,
            hdr: HeaderInfo::parse(&Vec::<String>::new()),
            header_written: false,
            n_written: 0,
        })
    }

    /// Consume the input header lines and emit the output header.
    pub fn write_header(&mut self, headers: &[String]) -> Result<()> {
        let all_samples = extract_samples_from_header(headers)?;
        self.selected = select_samples(
            &all_samples,
            self.cfg.samples.as_deref(),
            self.cfg.samples_file.as_ref(),
        )?;
        self.selected_names = self
            .selected
            .iter()
            .filter_map(|&i| all_samples.get(i).cloned())
            .collect();
        self.hdr = HeaderInfo::parse(headers);
        if self.cfg.constrain == ConstrainMode::Trio {
            let Some(ped) = &self.cfg.ped_path else {
                bail!("call: -C trio needs the trios from a PED file given with -S");
            };
            self.families = crate::call::pedigree::parse_ped(ped, &self.selected_names)
                .map_err(|e| anyhow::anyhow!("read PED {}: {e}", ped.display()))?;
            if self.families.is_empty() {
                bail!(
                    "call: -C trio: no complete trio among the selected samples in {}",
                    ped.display()
                );
            }
        }
        self.groups = match &self.cfg.groups_path {
            None => None,
            Some(p) if p.as_os_str() == "-" => Some(
                self.selected_names
                    .iter()
                    .enumerate()
                    .map(|(i, n)| SampleGroup {
                        name: n.clone(),
                        sample_idxs: vec![i],
                    })
                    .collect(),
            ),
            Some(p) => {
                let mut g = crate::call::pedigree::parse_groups(p, &self.selected_names)
                    .map_err(|e| anyhow::anyhow!("read groups {}: {e}", p.display()))?;
                if g.is_empty() {
                    bail!(
                        "call: -G {}: none of the selected samples belongs to a group",
                        p.display()
                    );
                }
                g.sort_by_key(|x| x.sample_idxs.iter().copied().min().unwrap_or(usize::MAX));
                Some(g)
            }
        };
        self.uniform_caller = (self.cfg.mode == CallMode::Multiallelic
            && self.cfg.ploidy_regions.is_empty())
        .then(|| {
            make_caller(
                &self.cfg,
                self.selected.len(),
                None,
                self.groups.as_deref(),
                &self.families,
            )
        });
        write_headers(
            &mut self.out,
            headers,
            &all_samples,
            &self.selected,
            &self.cfg,
        )?;
        self.header_written = true;
        Ok(())
    }

    /// Call one site; `false` when the caller's filters dropped it.
    pub fn push(&mut self, rec: &VcfRecord) -> Result<bool> {
        if !self.header_written {
            bail!("CallStream::push before write_header");
        }
        let ploidies = self.ploidies_at(&rec.chrom, rec.pos);
        let site = SiteCtx {
            families: &self.families,
            groups: self.groups.as_deref(),
            uniform_caller: self.uniform_caller.as_ref(),
            hdr: &self.hdr,
        };
        let Some((line, is_ref)) =
            call_record(rec, &self.selected, &self.cfg, ploidies.as_deref(), &site)?
        else {
            return Ok(false);
        };
        if let Some(ranges) = self.cfg.gvcf.clone() {
            return self.push_gvcf(line, is_ref, &ranges);
        }
        writeln!(self.out, "{line}")?;
        self.n_written += 1;
        Ok(true)
    }

    /// bcftools `gvcf_write`: reference sites whose minimum sample depth
    /// reaches the first `-g` threshold extend the open block (same
    /// contig, contiguous, same depth bin); anything else flushes it and
    /// is written as is, shallow reference sites with `MIN_DP` added.
    fn push_gvcf(&mut self, line: String, is_ref: bool, ranges: &[u32]) -> Result<bool> {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 9 {
            bail!("call: malformed record for gVCF blocking");
        }
        let chrom = cols[0];
        let pos: u64 = cols[1]
            .parse()
            .map_err(|_| anyhow::anyhow!("call: bad POS {:?}", cols[1]))?;
        let mut can_collapse = is_ref;
        let mut needs_flush = !can_collapse;
        let mut dp_range = 0usize;
        let mut min_dp = 0u32;
        let mut dps: Vec<u32> = Vec::new();
        if can_collapse {
            match per_sample_dp(&cols) {
                Some(v) => {
                    min_dp = v.iter().copied().min().unwrap_or(0);
                    dp_range = ranges
                        .iter()
                        .position(|&t| min_dp < t)
                        .unwrap_or(ranges.len());
                    dps = v;
                    if dp_range == 0 {
                        needs_flush = true;
                        can_collapse = false;
                    }
                }
                None => {
                    needs_flush = true;
                    can_collapse = false;
                }
            }
        }
        if let Some(b) = &self.gvcf_block
            && (b.dp_range != dp_range || b.chrom != chrom || pos > b.end + 1)
        {
            needs_flush = true;
        }
        if needs_flush && let Some(mut b) = self.gvcf_block.take() {
            // An indel record at the block's last position keeps that
            // position out of the block.
            if b.chrom == chrom && pos == b.end {
                b.end -= 1;
            }
            self.write_gvcf_block(&b)?;
        }
        if can_collapse {
            match &mut self.gvcf_block {
                Some(b) => {
                    b.min_dp = b.min_dp.min(min_dp);
                    for (d, nd) in b.dps.iter_mut().zip(&dps) {
                        *d = (*d).min(*nd);
                    }
                    b.end = pos;
                }
                None => {
                    let gts: Vec<String> = cols[9..]
                        .iter()
                        .map(|s| s.split(':').next().unwrap_or(".").to_string())
                        .collect();
                    self.gvcf_block = Some(GvcfBlock {
                        chrom: chrom.to_string(),
                        start: pos,
                        end: pos,
                        dp_range,
                        min_dp,
                        dps,
                        ref_allele: cols[3].to_string(),
                        alt: cols[4].to_string(),
                        gts,
                    });
                }
            }
            return Ok(true);
        }
        let patched = (is_ref && min_dp > 0).then(|| {
            let mut c: Vec<String> = cols.iter().map(|s| s.to_string()).collect();
            c[7] = if c[7] == "." {
                format!("MIN_DP={min_dp}")
            } else {
                format!("{};MIN_DP={min_dp}", c[7])
            };
            c.join("\t")
        });
        let line = patched.unwrap_or(line);
        writeln!(self.out, "{line}")?;
        self.n_written += 1;
        Ok(true)
    }

    fn write_gvcf_block(&mut self, b: &GvcfBlock) -> Result<()> {
        let mut info = String::new();
        if b.start < b.end {
            info.push_str(&format!("END={};", b.end));
        }
        info.push_str(&format!("MIN_DP={}", b.min_dp));
        let mut s = format!(
            "{}\t{}\t.\t{}\t{}\t.\t.\t{}\tGT:DP",
            b.chrom, b.start, b.ref_allele, b.alt, info
        );
        for (gt, dp) in b.gts.iter().zip(&b.dps) {
            s.push('\t');
            s.push_str(gt);
            s.push(':');
            s.push_str(&dp.to_string());
        }
        writeln!(self.out, "{s}")?;
        self.n_written += 1;
        Ok(())
    }

    /// Flush the open gVCF block; call once the input is exhausted.
    pub fn finish(&mut self) -> Result<()> {
        if let Some(b) = self.gvcf_block.take() {
            self.write_gvcf_block(&b)?;
        }
        Ok(())
    }

    fn ploidies_at(&self, chrom: &str, pos: u32) -> Option<Vec<u8>> {
        if self.cfg.ploidy_regions.is_empty() {
            return None;
        }
        Some(ploidy_at_site(
            chrom,
            pos,
            &self.selected_names,
            &self.cfg.sex_map,
            &self.cfg.ploidy_regions,
            self.cfg.ploidy,
        ))
    }

    pub fn records_written(&self) -> u64 {
        self.n_written
    }

    pub fn into_inner(self) -> W {
        self.out
    }
}

pub(crate) struct ConsensusCall {
    pub(crate) kept: usize,
    pub(crate) qual: f32,
    pub(crate) gt: Option<(u32, u32)>,
    pub(crate) gq: i32,
    pub(crate) af1: Option<f32>,
    pub(crate) g3: Option<[f32; 3]>,
    pub(crate) hwe: Option<f32>,
    pub(crate) ac1: i32,
    pub(crate) fq: f32,
}

impl CallStream<Vec<u8>> {
    pub(crate) fn first_ploidy_at(&self, chrom: &str, pos: u32) -> u8 {
        sample_ploidy(&self.cfg, self.ploidies_at(chrom, pos).as_deref(), 0)
    }

    pub(crate) fn take_header(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.out)
    }

    pub(crate) fn call_evidence(
        &self,
        chrom: &str,
        pos: u32,
        mut evidence: super::mcall::CallSite,
    ) -> (super::mcall::CallResult, u8) {
        let ploidies = self.ploidies_at(chrom, pos);
        let ploidy = sample_ploidy(&self.cfg, ploidies.as_deref(), 0);
        let caller;
        let active = if let Some(uniform) = self.uniform_caller.as_ref() {
            uniform
        } else {
            caller = make_caller(
                &self.cfg,
                self.selected.len(),
                ploidies.as_deref(),
                self.groups.as_deref(),
                &self.families,
            );
            &caller
        };
        (active.call_site(&mut evidence), ploidy)
    }

    pub(crate) fn call_consensus_evidence(
        &self,
        alleles: &[&str],
        pls: &[i32],
    ) -> Result<Option<ConsensusCall>> {
        ensure!(
            self.selected.len() == 1,
            "SOLID consensus requires one sample"
        );
        super::consensus::call_evidence(alleles, pls, &self.cfg)
    }
}

/// Call every record against `headers`, writing VCF to `out`; returns sites emitted.
pub fn call_stream<I, W>(records: I, headers: &[String], cfg: CallConfig, out: W) -> Result<u64>
where
    I: IntoIterator<Item = VcfRecord>,
    W: Write,
{
    let mut stream = CallStream::new(out, cfg)?;
    stream.write_header(headers)?;
    for rec in records {
        stream.push(&rec)?;
    }
    stream.finish()?;
    Ok(stream.records_written())
}

/// A gVCF block under construction (1-based inclusive coordinates).
struct GvcfBlock {
    chrom: String,
    start: u64,
    end: u64,
    dp_range: usize,
    min_dp: u32,
    dps: Vec<u32>,
    ref_allele: String,
    alt: String,
    gts: Vec<String>,
}

/// FORMAT/DP of every sample column, `None` when any is absent.
fn per_sample_dp(cols: &[&str]) -> Option<Vec<u32>> {
    let idx = cols[8].split(':').position(|k| k == "DP")?;
    cols[9..]
        .iter()
        .map(|s| s.split(':').nth(idx).and_then(|v| v.parse::<u32>().ok()))
        .collect()
}

/// [`io::Write`] adapter feeding a [`CallStream`] line by line, so a VCF writer
/// can be piped into the caller without an intermediate file.
pub struct CallSink<W: Write> {
    inner: CallStream<W>,
    /// Line under assembly; writes may split anywhere.
    partial: Vec<u8>,
    header: Vec<String>,
    header_done: bool,
}

impl<W: Write> CallSink<W> {
    pub fn new(out: W, cfg: CallConfig) -> Result<Self> {
        Ok(Self {
            inner: CallStream::new(out, cfg)?,
            partial: Vec::new(),
            header: Vec::new(),
            header_done: false,
        })
    }

    /// Flush any unterminated final line and return the underlying writer.
    pub fn finish(mut self) -> Result<W> {
        if !self.partial.is_empty() {
            let line = std::mem::take(&mut self.partial);
            self.feed_line(&line)?;
        }
        if !self.header_done {
            // No data line ever arrived, so nothing flushed the header.
            self.flush_header()?;
        }
        self.inner.finish()?;
        Ok(self.inner.into_inner())
    }

    pub fn records_written(&self) -> u64 {
        self.inner.records_written()
    }

    fn flush_header(&mut self) -> Result<()> {
        let headers = std::mem::take(&mut self.header);
        self.inner.write_header(&headers)?;
        self.header_done = true;
        Ok(())
    }

    fn feed_line(&mut self, line: &[u8]) -> Result<()> {
        let line = std::str::from_utf8(line)
            .map_err(|_| anyhow::anyhow!("call: non-UTF-8 VCF line"))?
            .trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            return Ok(());
        }
        if line.starts_with('#') {
            if self.header_done {
                bail!("call: header line after data");
            }
            self.header.push(line.to_string());
            // `#CHROM` closes the header and carries the sample names.
            if line.starts_with("#CHROM") {
                self.flush_header()?;
            }
            return Ok(());
        }
        if !self.header_done {
            self.flush_header()?;
        }
        if let Some(rec) = crate::vcf::parse_vcf_line(line) {
            self.inner.push(&rec)?;
        }
        Ok(())
    }
}

impl<W: Write> Write for CallSink<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut rest = buf;
        while let Some(nl) = memchr::memchr(b'\n', rest) {
            let (head, tail) = rest.split_at(nl + 1);
            let line: Vec<u8> = if self.partial.is_empty() {
                head.to_vec()
            } else {
                let mut v = std::mem::take(&mut self.partial);
                v.extend_from_slice(head);
                v
            };
            self.feed_line(&line).map_err(io::Error::other)?;
            rest = tail;
        }
        self.partial.extend_from_slice(rest);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Render one sample's genotype. Ploidy 0 has no call, 1 is a single allele.
fn render_gt(a: &str, b: &str, ploidy: u8) -> String {
    match ploidy {
        0 => ".".to_string(),
        1 => a.to_string(),
        _ => format!("{a}/{b}"),
    }
}

fn sample_ploidy(cfg: &CallConfig, ploidies: Option<&[u8]>, i: usize) -> u8 {
    ploidies
        .and_then(|p| p.get(i).copied())
        .unwrap_or(cfg.ploidy)
}

fn extract_samples_from_header(headers: &[String]) -> Result<Vec<String>> {
    Ok(crate::vcf::header::extract_samples(headers))
}

/// `-s`/`-S` sample subset in the order given, as `bcftools call` orders
/// its output (`^` excludes and keeps the header order).
fn select_samples(
    names: &[String],
    sample_arg: Option<&str>,
    sample_file: Option<&PathBuf>,
) -> Result<Vec<usize>> {
    let idx_of = |n: &str| names.iter().position(|x| x == n);
    let ordered = |listed: &[String], keep: &[usize]| -> Vec<usize> {
        let mut out = Vec::new();
        for n in listed {
            if let Some(i) = idx_of(n)
                && keep.contains(&i)
                && !out.contains(&i)
            {
                out.push(i);
            }
        }
        out
    };
    let mut out = (0..names.len()).collect::<Vec<_>>();

    if let Some(s) = sample_arg {
        let invert = s.starts_with('^');
        let list: Vec<String> = s
            .trim_start_matches('^')
            .split(',')
            .map(str::trim)
            .filter(|x| !x.is_empty())
            .map(|x| x.to_string())
            .collect();
        if !list.is_empty() {
            if invert {
                let set: BTreeSet<&str> = list.iter().map(String::as_str).collect();
                out.retain(|i| !set.contains(names[*i].as_str()));
            } else {
                out = ordered(&list, &out);
            }
        }
    }

    if let Some(path) = sample_file {
        if path.as_os_str() == "-" {
            return Ok(out);
        }
        if path.exists() {
            let txt = fs::read_to_string(path)?;
            let listed: Vec<String> = txt
                .lines()
                .map(str::trim)
                .filter(|x| !x.is_empty() && !x.starts_with('#'))
                .filter_map(sample_name_in_line)
                .collect();
            if !listed.is_empty() {
                out = ordered(&listed, &out);
            }
        }
    }

    Ok(out)
}

fn sample_name_in_line(line: &str) -> Option<String> {
    let parts: Vec<&str> = line.split_whitespace().collect();
    let name = if parts.len() >= 5 {
        parts.get(1)
    } else {
        parts.first()
    };
    name.filter(|n| !n.is_empty()).map(|n| n.to_string())
}

fn write_headers<W: Write>(
    w: &mut W,
    headers: &[String],
    all_samples: &[String],
    selected: &[usize],
    cfg: &CallConfig,
) -> Result<()> {
    let mut has_gt = false;
    let mut has_ac = false;
    let mut has_an = false;
    let mut has_gq = false;
    let mut has_gp = false;

    for h in headers {
        if h.starts_with("#CHROM\t") {
            continue;
        }
        if h.starts_with("##INFO=<ID=I16,") || h.starts_with("##INFO=<ID=QS,") {
            continue;
        }
        if h.starts_with("##FORMAT=<ID=GT,") {
            has_gt = true;
        }
        if h.starts_with("##FORMAT=<ID=GQ,") {
            if !cfg.emit_gq {
                continue;
            }
            has_gq = true;
        }
        if h.starts_with("##FORMAT=<ID=GP,") {
            if !cfg.emit_gp {
                continue;
            }
            has_gp = true;
        }
        if cfg.hide_pl && h.starts_with("##FORMAT=<ID=PL,") {
            continue;
        }
        if h.starts_with("##INFO=<ID=AC,") {
            has_ac = true;
        }
        if h.starts_with("##INFO=<ID=AN,") {
            has_an = true;
        }
        writeln!(w, "{h}")?;
    }

    if cfg.gvcf.is_some() {
        for (tag, definition) in [
            (
                "END",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">",
            ),
            (
                "MIN_DP",
                "##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum per-sample depth in this gVCF block\">",
            ),
        ] {
            if !headers
                .iter()
                .any(|header| header.starts_with(&format!("##INFO=<ID={tag},")))
            {
                writeln!(w, "{definition}")?;
            }
        }
    }
    if !has_gt {
        writeln!(
            w,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        )?;
    }
    if cfg.emit_gq && !has_gq {
        let description = if cfg.mode == CallMode::Consensus {
            "Genotype Quality"
        } else {
            "Phred-scaled Genotype Quality"
        };
        writeln!(
            w,
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"{description}\">"
        )?;
    }
    if cfg.emit_gp && !has_gp {
        writeln!(
            w,
            "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior probabilities in the range 0 to 1\">"
        )?;
    }
    if cfg.mode == CallMode::Consensus {
        for definition in super::consensus::header_lines() {
            let tag = definition
                .split("ID=")
                .nth(1)
                .unwrap()
                .split(',')
                .next()
                .unwrap();
            if !headers
                .iter()
                .any(|header| header.starts_with(&format!("##INFO=<ID={tag},")))
            {
                writeln!(w, "{definition}")?;
            }
        }
    }
    if !has_ac && cfg.mode == CallMode::Multiallelic {
        writeln!(
            w,
            "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes for each ALT allele, in the same order as listed\">"
        )?;
    }
    if !has_an && cfg.mode == CallMode::Multiallelic {
        writeln!(
            w,
            "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">"
        )?;
    }

    if cfg.mode == CallMode::Multiallelic {
        for (tag, definition) in [
            (
                "DP4",
                "##INFO=<ID=DP4,Number=4,Type=Integer,Description=\"Number of high-quality ref-forward , ref-reverse, alt-forward and alt-reverse bases\">",
            ),
            (
                "MQ",
                "##INFO=<ID=MQ,Number=1,Type=Integer,Description=\"Average mapping quality\">",
            ),
        ] {
            if !headers
                .iter()
                .any(|h| h.starts_with(&format!("##INFO=<ID={tag},")))
            {
                writeln!(w, "{definition}")?;
            }
        }
    }

    let samples = selected
        .iter()
        .filter_map(|&i| all_samples.get(i).cloned())
        .collect::<Vec<_>>();

    if samples.is_empty() {
        writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    } else {
        writeln!(
            w,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
            samples.join("\t")
        )?;
    }
    Ok(())
}

/// Per-stream state the multiallelic caller needs besides the record.
struct SiteCtx<'a> {
    families: &'a [TrioFamily],
    groups: Option<&'a [SampleGroup]>,
    uniform_caller: Option<&'a Caller>,
    hdr: &'a HeaderInfo,
}

/// One output line and whether the site was called reference (collapsible
/// into a gVCF block).
fn call_record(
    rec: &VcfRecord,
    selected: &[usize],
    cfg: &CallConfig,
    ploidies: Option<&[u8]>,
    site: &SiteCtx<'_>,
) -> Result<Option<(String, bool)>> {
    if cfg.mode == CallMode::Multiallelic {
        return call_record_mcall(rec, selected, cfg, ploidies, site);
    }
    legacy_out(super::consensus::call_record(rec, selected, cfg, site.hdr))
}

fn make_caller(
    cfg: &CallConfig,
    n_smpl: usize,
    ploidies: Option<&[u8]>,
    groups: Option<&[SampleGroup]>,
    families: &[TrioFamily],
) -> Caller {
    // bcftools sizes the Watterson prior as if every sample had the ploidy
    // file's maximum ploidy.
    let max_ploidy = cfg
        .ploidy_regions
        .iter()
        .map(|r| r.ploidy)
        .fold(cfg.ploidy, u8::max) as usize;
    let opts = CallerOpts {
        theta: cfg.theta,
        indel_theta: cfg.theta,
        keep_alts: cfg.keep_alts,
        variants_only: cfg.variants_only,
        min_ac: 0,
        ploidy: cfg.ploidy,
        // Indexed by selected-sample order, which is what `call_site` iterates.
        per_sample_ploidy: ploidies.map(|p| p.to_vec()),
        prior_alleles: Some(n_smpl * max_ploidy),
        groups: groups.map(<[SampleGroup]>::to_vec),
        constrain: cfg.constrain,
        families: families.to_vec(),
        novel_rate: cfg.novel_rate,
        ..CallerOpts::default()
    };
    Caller::new(opts, n_smpl)
}

fn call_record_mcall(
    rec: &VcfRecord,
    selected: &[usize],
    cfg: &CallConfig,
    ploidies: Option<&[u8]>,
    site_ctx: &SiteCtx<'_>,
) -> Result<Option<(String, bool)>> {
    use crate::call::mcall::{CallResult, CallSite, PL_MISSING, PL_VECTOR_END};
    use crate::vcf::alleles::{AlleleMap, split_info};
    use crate::vcf::header::FieldNumber;

    // Every ALT takes part in the likelihoods; a trailing `<*>` is the unseen
    // allele, which bcftools never emits.
    let raw_alts: Vec<&str> = rec
        .alt
        .split(',')
        .map(str::trim)
        .filter(|a| !a.is_empty() && *a != ".")
        .collect();
    let n_als = 1 + raw_alts.len();
    let format_keys: Vec<&str> = rec.format.as_deref().unwrap_or("").split(':').collect();
    let n_smpl = selected.len();
    ensure!(n_smpl != 0, "call -m requires samples");
    ensure!(
        n_als <= u32::BITS as usize,
        "call -m: {}:{} has too many alleles ({n_als})",
        rec.chrom,
        rec.pos
    );
    let mut site = {
        let n_gt = n_als * (n_als + 1) / 2;
        let unseen = raw_alts
            .iter()
            .position(|a| is_unseen_allele(a))
            .map(|i| i + 1);

        let pl_idx = format_keys
            .iter()
            .position(|k| *k == "PL")
            .with_context(|| format!("call -m requires FORMAT/PL at {}:{}", rec.chrom, rec.pos))?;
        let mut pls = vec![PL_VECTOR_END; n_smpl * n_gt];
        for (out_i, &si) in selected.iter().enumerate() {
            let row = &mut pls[out_i * n_gt..(out_i + 1) * n_gt];
            let ploidy = sample_ploidy(cfg, ploidies, out_i);
            let value = rec
                .samples
                .get(si)
                .and_then(|s| s.split(':').nth(pl_idx))
                .unwrap_or(".");
            if value == "." {
                row.fill(PL_MISSING);
                continue;
            }
            let parsed: Vec<i32> = value
                .split(',')
                .map(|value| {
                    if value == "." {
                        return Ok(PL_MISSING);
                    }
                    let pl = value.parse::<i32>().ok().filter(|&pl| pl >= 0);
                    pl.with_context(|| {
                        format!(
                            "call -m: invalid PL value {value:?} at {}:{} (sample {})",
                            rec.chrom,
                            rec.pos,
                            si + 1
                        )
                    })
                })
                .collect::<Result<_>>()?;
            if ploidy == 0 && parsed.len() != n_gt {
                row.fill(PL_MISSING);
            } else if ploidy == 1 && parsed.len() == n_als {
                row.fill(255);
                for (a, v) in parsed.into_iter().enumerate() {
                    row[crate::call::math::gt_index(a, a)] = v;
                }
            } else {
                ensure!(
                    parsed.len() == n_gt,
                    "call -m: invalid PL cardinality at {}:{} (sample {}): expected {n_gt}, found {}",
                    rec.chrom,
                    rec.pos,
                    si + 1,
                    parsed.len()
                );
                row.copy_from_slice(&parsed);
            }
        }

        let is_indel = rec.ref_allele.len() > 1
            || raw_alts
                .iter()
                .any(|a| !a.starts_with('<') && a.len() != rec.ref_allele.len());
        let info_items = split_info(&rec.info);
        // QS is a Float tag: single precision, like bcftools' qsum.
        let qs = info_value(&info_items, "QS").map(|v| {
            v.split(',')
                .map(|s| s.trim().parse::<f32>().unwrap_or(0.0) as f64)
                .collect::<Vec<f64>>()
        });
        let prior_an_ac = cfg
            .prior_freqs
            .as_ref()
            .and_then(|spec| prior_counts(spec, &info_items, n_als, n_smpl));
        let sample_af = site_ctx
            .groups
            .map(|_| group_fractions(rec, selected, &format_keys, &cfg.group_tag, n_als));
        CallSite {
            n_samples: n_smpl,
            n_alleles: n_als,
            pls,
            is_indel,
            depths: None,
            qs,
            unseen,
            sample_af,
            prior_an_ac,
        }
    };
    let caller;
    let active = if let Some(uniform) = site_ctx.uniform_caller {
        uniform
    } else {
        caller = make_caller(cfg, n_smpl, ploidies, site_ctx.groups, site_ctx.families);
        &caller
    };
    let result = active.call_site(&mut site);
    match result {
        CallResult::Skip => Ok(None),
        CallResult::Called {
            alleles_kept,
            is_variant,
            qual,
            gts,
            gqs,
            gps,
            pls: pls_sub,
            ac,
            an,
        } => {
            let out_alts: Vec<&str> = alleles_kept
                .iter()
                .skip(1)
                .filter_map(|&i| raw_alts.get((i - 1) as usize).cloned())
                .collect();
            let alt_field = if out_alts.is_empty() {
                ".".to_string()
            } else {
                out_alts.join(",")
            };
            let n_new = alleles_kept.len();
            let map_vec: Vec<Option<usize>> = (0..n_als)
                .map(|a| alleles_kept.iter().position(|&k| k as usize == a))
                .collect();
            let map: &AlleleMap = &map_vec;

            let info_remapped = trim_call_info(&rec.info, site_ctx.hdr, n_new, map, cfg);
            let info = rebuild_info(&info_remapped, &ac, an);

            let keep_pl = !cfg.hide_pl && pls_sub.iter().any(|p| !p.is_empty());
            let mut fmt_keys: Vec<&str> = vec!["GT"];
            for &key in &format_keys {
                let keep = match key {
                    "GT" | "" | "." => false,
                    "PL" => keep_pl,
                    "GQ" => cfg.emit_gq,
                    "GP" => cfg.emit_gp,
                    _ => true,
                };
                if keep && !fmt_keys.contains(&key) {
                    fmt_keys.push(key);
                }
            }
            // Appended in mcall's order: GP, then GQ.
            if cfg.emit_gp && !fmt_keys.contains(&"GP") {
                fmt_keys.push("GP");
            }
            if cfg.emit_gq && !fmt_keys.contains(&"GQ") {
                fmt_keys.push("GQ");
            }
            let numbers: Vec<FieldNumber> = format_keys
                .iter()
                .map(|k| site_ctx.hdr.format_number(k))
                .collect();

            let mut sample_out: Vec<String> = Vec::with_capacity(n_smpl);
            for (i, gt) in gts.iter().enumerate() {
                let sval = rec
                    .samples
                    .get(selected[i])
                    .map(|s| s.as_str())
                    .unwrap_or(".");
                let parts: Vec<&str> = sval.split(':').collect();
                let ploidy = sample_ploidy(cfg, ploidies, i);
                let gt_field = match gt {
                    Some((a, b)) => {
                        let pa = alleles_kept
                            .iter()
                            .position(|x| x == a)
                            .map(|p| p.to_string())
                            .unwrap_or_else(|| ".".into());
                        let pb = alleles_kept
                            .iter()
                            .position(|x| x == b)
                            .map(|p| p.to_string())
                            .unwrap_or_else(|| ".".into());
                        // Haploid samples get one allele, not a collapsed homozygote.
                        render_gt(&pa, &pb, ploidy)
                    }
                    None => {
                        if ploidy == 2 {
                            "./.".to_string()
                        } else {
                            ".".to_string()
                        }
                    }
                };
                let mut fields = vec![gt_field];
                for key in fmt_keys.iter().skip(1) {
                    let v = match *key {
                        "PL" => pls_sub[i]
                            .iter()
                            .map(|&p| {
                                if p == PL_MISSING {
                                    ".".to_string()
                                } else {
                                    p.to_string()
                                }
                            })
                            .collect::<Vec<_>>()
                            .join(","),
                        "GQ" if !gps[i].is_empty() => gqs[i].to_string(),
                        "GQ" => ".".to_string(),
                        "GP" => gps[i]
                            .iter()
                            .map(|p| crate::util::fmt_g(*p as f32 as f64))
                            .collect::<Vec<_>>()
                            .join(","),
                        _ => {
                            let idx = format_keys.iter().position(|k| k == key);
                            let raw = idx.and_then(|j| parts.get(j).copied()).unwrap_or(".");
                            let number = idx.map_or(FieldNumber::Dot, |j| numbers[j]);
                            trim_call_sample(raw, number, ploidy, n_new, map)
                        }
                    };
                    fields.push(if v.is_empty() { ".".to_string() } else { v });
                }
                sample_out.push(fields.join(":"));
            }

            // QUAL is a float in the record, so bcftools prints the value
            // rounded to single precision.
            let qual_s = match qual {
                Some(q) => crate::util::fmt_g(q as f32 as f64),
                None => ".".to_string(),
            };
            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                rec.chrom,
                rec.pos,
                rec.id,
                rec.ref_allele,
                alt_field,
                qual_s,
                rec.filter,
                info,
                fmt_keys.join(":"),
                sample_out.join("\t")
            );
            Ok(Some((line, !is_variant)))
        }
    }
}

/// The legacy callers report a reference site through an empty ALT.
fn legacy_out(r: Result<Option<String>>) -> Result<Option<(String, bool)>> {
    Ok(r?.map(|line| {
        let is_ref = line.split('\t').nth(4).is_none_or(|alt| alt == ".");
        (line, is_ref)
    }))
}

pub(super) fn trim_call_sample(
    raw: &str,
    number: crate::vcf::header::FieldNumber,
    ploidy: u8,
    n_new: usize,
    map: &crate::vcf::alleles::AlleleMap,
) -> String {
    use crate::vcf::alleles::{diploid_gt_index, n_diploid_genotypes, remap_value};
    use crate::vcf::header::FieldNumber;

    if raw == "." || raw.is_empty() {
        return ".".to_string();
    }
    if !number.is_per_allele() {
        return raw.to_string();
    }
    let n_old = map.len();
    if number == FieldNumber::G {
        let len = raw.split(',').count();
        match ploidy {
            1 if len == n_diploid_genotypes(n_old) && len != n_old => {
                let values: Vec<&str> = raw.split(',').collect();
                let mut haploid = vec!["."; n_new];
                for (old, new) in map.iter().enumerate() {
                    if let Some(new) = new {
                        haploid[*new] = values[diploid_gt_index(old, old)];
                    }
                }
                return haploid.join(",");
            }
            1 if len == n_old => {}
            2 if len == n_diploid_genotypes(n_old) => {}
            _ => return ".".to_string(),
        }
    }
    remap_value(raw, number, n_old, n_new, map)
        .filter(|value| !value.is_empty())
        .unwrap_or_else(|| ".".to_string())
}

pub(super) fn trim_call_info(
    info: &str,
    hdr: &HeaderInfo,
    n_new: usize,
    map: &crate::vcf::alleles::AlleleMap,
    cfg: &CallConfig,
) -> String {
    use crate::vcf::alleles::{remap_value, split_info};
    use crate::vcf::header::FieldNumber;

    if info == "." || info.is_empty() {
        return ".".to_string();
    }
    let mut parts = Vec::new();
    for (key, value) in split_info(info) {
        let number = hdr.info_number(key);
        if number == FieldNumber::A {
            if cfg.mode == CallMode::Multiallelic
                && (key == "AC_POP"
                    || matches!(&cfg.prior_freqs, Some(PriorFreqsSpec::AnAc { ac, .. }) if ac == key))
                && let Some(counts) = value
            {
                parts.push(format!("{key}={counts}"));
                continue;
            }
            if n_new == 1 {
                continue;
            }
        }
        match value {
            Some(value) if number.is_per_allele() => {
                let value = remap_value(value, number, map.len(), n_new, map)
                    .filter(|v| !v.is_empty())
                    .unwrap_or_else(|| ".".to_string());
                parts.push(format!("{key}={value}"));
            }
            Some(value) => parts.push(format!("{key}={value}")),
            None => parts.push(key.to_string()),
        }
    }
    if parts.is_empty() {
        ".".to_string()
    } else {
        parts.join(";")
    }
}

/// bcftools' placeholder for "any other allele": `<*>`, the older `<X>`
/// and bare `X`, or GATK's `<NON_REF>`.
fn is_unseen_allele(a: &str) -> bool {
    a.starts_with('X') || matches!(a, "<*>" | "<X>" | "<NON_REF>")
}

fn info_value<'a>(items: &[(&'a str, Option<&'a str>)], key: &str) -> Option<&'a str> {
    items.iter().find(|(k, _)| *k == key).and_then(|(_, v)| *v)
}

/// `-F AN,AC` panel counts. A plain AF tag (`--prior-af`) is turned into
/// counts over as many pseudo-alleles as the call set carries, so the
/// panel weighs as much as the data.
fn prior_counts(
    spec: &PriorFreqsSpec,
    items: &[(&str, Option<&str>)],
    n_als: usize,
    n_smpl: usize,
) -> Option<(f64, Vec<f64>)> {
    let floats = |v: &str| -> Vec<f64> {
        v.split(',')
            .map(|s| s.trim().parse::<f64>().unwrap_or(0.0))
            .collect()
    };
    match spec {
        PriorFreqsSpec::AnAc { an, ac } => {
            let an = info_value(items, an)?.trim().parse::<f64>().ok()?;
            let ac = floats(info_value(items, ac)?);
            (an > 0.0 && ac.len() == n_als - 1).then_some((an, ac))
        }
        PriorFreqsSpec::Af(tag) => {
            let af = floats(info_value(items, tag)?);
            if af.len() != n_als - 1 {
                return None;
            }
            let an = (2 * n_smpl.max(1)) as f64;
            Some((an, af.iter().map(|f| f.clamp(0.0, 1.0) * an).collect()))
        }
    }
}

/// Per selected sample: allele fractions from the group tag (FORMAT/AD by
/// default), zeros when the tag is missing or empty.
fn group_fractions(
    rec: &VcfRecord,
    selected: &[usize],
    format_keys: &[&str],
    tag: &str,
    n_als: usize,
) -> Vec<Vec<f64>> {
    let idx = format_keys.iter().position(|k| *k == tag);
    selected
        .iter()
        .map(|&si| {
            let mut af = vec![0.0f64; n_als];
            let Some(j) = idx else { return af };
            let sval = rec.samples.get(si).map(|s| s.as_str()).unwrap_or(".");
            let Some(raw) = sval.split(':').nth(j) else {
                return af;
            };
            // Integer counts over a float sum, as in mcall.c.
            let vals: Vec<f32> = raw
                .split(',')
                .map(|s| s.trim().parse::<f32>().unwrap_or(0.0))
                .collect();
            let sum: f32 = vals.iter().sum();
            if sum > 0.0 {
                for (a, v) in vals.iter().enumerate().take(n_als) {
                    af[a] = (v / sum) as f64;
                }
            }
            af
        })
        .collect()
}

/// INFO as `mcall()` leaves it: input order kept, I16 and QS removed, AC
/// (variant sites only) and AN updated in place or appended, then DP4 and
/// MQ derived from I16.
fn rebuild_info(info: &str, ac: &[u32], an: u32) -> String {
    use crate::vcf::alleles::split_info;
    let ac_s = (ac.len() > 1).then(|| {
        ac[1..]
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(",")
    });
    let mut parts: Vec<String> = Vec::new();
    let mut i16: Option<Vec<f64>> = None;
    let (mut had_ac, mut had_an) = (false, false);
    for (k, v) in split_info(info) {
        match k {
            "I16" => {
                i16 = v.map(|v| {
                    v.split(',')
                        .map(|s| s.trim().parse::<f64>().unwrap_or(0.0))
                        .collect()
                })
            }
            "QS" => {}
            "AC" => {
                if let Some(s) = &ac_s {
                    parts.push(format!("AC={s}"));
                    had_ac = true;
                }
            }
            "AN" => {
                parts.push(format!("AN={an}"));
                had_an = true;
            }
            _ => parts.push(match v {
                Some(v) => format!("{k}={v}"),
                None => k.to_string(),
            }),
        }
    }
    if let (Some(s), false) = (&ac_s, had_ac) {
        parts.push(format!("AC={s}"));
    }
    if !had_an {
        parts.push(format!("AN={an}"));
    }
    if let Some(v) = i16.filter(|v| v.len() >= 11) {
        parts.push(format!(
            "DP4={},{},{},{}",
            v[0] as i64, v[1] as i64, v[2] as i64, v[3] as i64
        ));
        let n = v[0] + v[1] + v[2] + v[3];
        let mq = if n > 0.0 {
            ((v[8] + v[10]) / n) as i64
        } else {
            0
        };
        parts.push(format!("MQ={mq}"));
    }
    if parts.is_empty() {
        ".".to_string()
    } else {
        parts.join(";")
    }
}

#[cfg(test)]
#[path = "../../tests/unit/call_stream.rs"]
mod tests;
