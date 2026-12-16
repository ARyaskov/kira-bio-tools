use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use super::solid_jobs::{fingerprint_file, hex_digest};
use super::solid_read_stats::ReadStats;
use crate::bcf::{SiteRecord, SiteValue};
use crate::cli::args::{SiteCounts, SolidArgs};
use crate::vcf::sink::StreamingVcfSink;

#[derive(Default)]
pub(super) struct OutputStats {
    partial: Vec<u8>,
    records: u64,
    variants: u64,
    qual: BTreeMap<u32, u64>,
    gq: BTreeMap<u32, u64>,
    ploidy: BTreeMap<usize, u64>,
}

fn score(value: Option<f64>, bins: &mut BTreeMap<u32, u64>) {
    if let Some(q) = value
        && q.is_finite()
        && q >= 0.0
    {
        *bins.entry(q.floor() as u32).or_default() += 1;
    }
}

fn displayed_quality(value: f32) -> f64 {
    let q = f64::from(value);
    if !(0.1..1_000_000.).contains(&q) {
        return q;
    }
    let scale = 10.0_f64.powi(5 - q.log10().floor() as i32);
    (q * scale).round_ties_even() / scale
}

impl OutputStats {
    fn observe_site(&mut self, site: &SiteRecord) {
        self.records += 1;
        if !site
            .alleles
            .iter()
            .skip(1)
            .any(|alt| !matches!(alt.as_str(), "." | "<*>" | "<NON_REF>"))
        {
            return;
        }
        self.variants += 1;
        score(site.qual.map(displayed_quality), &mut self.qual);
        for (key, value) in &site.format {
            match (*key, value) {
                ("GT", SiteValue::Genotype(gt)) if !gt.is_empty() && gt.as_slice() != [None] => {
                    *self.ploidy.entry(gt.len()).or_default() += 1;
                }
                ("GQ", SiteValue::Int(q)) => score(Some(f64::from(*q)), &mut self.gq),
                _ => {}
            }
        }
    }

    fn observe(&mut self, bytes: &[u8]) -> io::Result<()> {
        for part in bytes.split_inclusive(|&b| b == b'\n') {
            self.partial.extend_from_slice(part);
            if !part.ends_with(b"\n") {
                continue;
            }
            let line = std::str::from_utf8(&self.partial)
                .map_err(io::Error::other)?
                .trim_end();
            if !line.starts_with('#') && !line.is_empty() {
                self.records += 1;
                let mut fields = line.split('\t');
                let alt = fields.nth(4).unwrap_or(".");
                if alt
                    .split(',')
                    .any(|a| !matches!(a, "." | "<*>" | "<NON_REF>"))
                {
                    self.variants += 1;
                    score(fields.next().and_then(|v| v.parse().ok()), &mut self.qual);
                    if let Some(keys) = fields.nth(2) {
                        for sample in fields {
                            for (key, value) in keys.split(':').zip(sample.split(':')) {
                                match key {
                                    "GT" if value != "." => {
                                        *self
                                            .ploidy
                                            .entry(value.split(['|', '/']).count())
                                            .or_default() += 1
                                    }
                                    "GQ" => score(value.parse().ok(), &mut self.gq),
                                    _ => {}
                                }
                            }
                        }
                    }
                }
            }
            self.partial.clear();
        }
        Ok(())
    }
}

pub(super) struct FinalSink {
    pub writer: StreamingVcfSink,
    pub buffer: Vec<u8>,
    pub stats: Option<OutputStats>,
}

impl FinalSink {
    pub(super) fn write_reference_block(
        &mut self,
        chrom: &str,
        start: u32,
        end: u32,
        base: u8,
        gt: &str,
        depth: u32,
    ) -> Result<()> {
        self.buffer.clear();
        writeln!(
            &mut self.buffer,
            "{chrom}\t{start}\t.\t{}\t<NON_REF>\t.\t.\tEND={end};MIN_DP={depth}\tGT:DP\t{gt}:{depth}",
            char::from(base)
        )?;
        self.writer.write_rendered_site(&self.buffer)?;
        if let Some(stats) = &mut self.stats {
            stats.records += 1;
        }
        Ok(())
    }

    pub(super) fn write_site(&mut self, chrom: &str, site: &SiteRecord) -> Result<()> {
        if self.writer.is_bcf() {
            self.writer.write_site(chrom, site)?;
        } else {
            self.buffer.clear();
            super::mpileup::write_vcf_site(&mut self.buffer, chrom, site)?;
            self.writer.write_rendered_site(&self.buffer)?;
        }
        if let Some(stats) = &mut self.stats {
            stats.observe_site(site);
        }
        Ok(())
    }
}

impl Write for FinalSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.writer.write(buf)?;
        if let Some(stats) = &mut self.stats {
            stats.observe(&buf[..n])?;
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}

#[derive(Serialize, Deserialize)]
pub(super) struct Report {
    pub path: PathBuf,
    pub data: Value,
    pub reads: ReadStats,
}

const PLAN: &str = "report-plan.json";

impl Report {
    pub fn check_destination(&self, path: &Path, args: &SolidArgs) -> Result<()> {
        let absolute = std::path::absolute(path)?;
        ensure!(self.path != absolute, "report and output paths must differ");
        if let Some(ext) = &args.write_index {
            let mut index = absolute.into_os_string();
            index.push(".");
            index.push(ext);
            ensure!(
                self.path != Path::new(&index),
                "report and index paths must differ"
            );
        }
        Ok(())
    }

    pub fn save(&self, root: &Path) -> Result<()> {
        serde_json::to_writer(File::create_new(root.join(PLAN))?, self)?;
        Ok(())
    }

    pub fn load(root: &Path) -> Result<Self> {
        Ok(serde_json::from_reader(
            File::open(root.join(PLAN)).context("read coordinator report plan")?,
        )?)
    }

    pub fn stage(&mut self, name: &str, started: std::time::Instant) {
        self.data["execution"]["stage_ms"][name] = (started.elapsed().as_secs_f64() * 1000.).into();
    }

    pub fn finish(
        mut self,
        args: &SolidArgs,
        output: &Path,
        sites: SiteCounts,
        stats: OutputStats,
    ) -> Result<()> {
        sites.validate()?;
        ensure!(
            self.reads.valid(),
            "inconsistent alignment counts in report"
        );
        let digest = |file: &Path| fingerprint_file(File::open(file)?);
        let data = &mut self.data;
        data["schema_version"] = 1.into();
        data["alignment_records"] = self.reads.records.into();
        let summary = self.reads.summary(args.mpileup_min_mq as u8);
        data["alignment"] = summary["alignment"].clone();
        data["observations"] = json!({
            "after_read_filters":sites.raw, "usable_bases":sites.usable,
            "discarded_low_quality_or_ambiguous":sites.raw-sites.usable
        });
        data["filtering"] = summary["filtering"].clone();
        data["filtering"]["discarded_low_quality_or_ambiguous"] = (sites.raw - sites.usable).into();
        data["coverage"] =
            json!({"depth_histogram":sites.depths,"scope":"observed_positions_after_read_filters"});
        data["calling"] = json!({"candidates":sites.candidates,"variants":stats.variants,"records":stats.records});
        data["genotyping"] = json!({"scope":"variant_records","quality_bins":"floor","gq":stats.gq,"qual":stats.qual,"ploidy":stats.ploidy});
        data["settings_sha256"] =
            hex_digest(&Sha256::digest(serde_json::to_vec(&data["settings"])?))?.into();
        data["provenance"] = json!({"settings_sha256":data["settings_sha256"],"input_sha256":data["settings"]["input_sha256"],"kira_bt":env!("CARGO_PKG_VERSION"),"kira_ls_aligner":kira_ls_aligner::VERSION});
        let mut integrity = json!({"output_sha256":null,"index_sha256":null});
        if output != Path::new("-") {
            integrity["output_sha256"] = digest(output)?.into();
            if let Some(ext) = &args.write_index {
                let mut name = output.as_os_str().to_owned();
                name.push(".");
                name.push(ext);
                integrity["index_sha256"] = digest(Path::new(&name))?.into();
            }
        }
        data["integrity"] = integrity;
        if self.path.try_exists()? {
            let previous: Value = serde_json::from_slice(&fs::read(&self.path)?)?;
            ensure!(
                args.collect_metrics
                    && previous["integrity"] == data["integrity"]
                    && previous["settings_sha256"] == data["settings_sha256"]
                    && [
                        "alignment",
                        "observations",
                        "filtering",
                        "calling",
                        "coverage",
                        "genotyping"
                    ]
                    .iter()
                    .all(|&k| previous[k] == data[k]),
                "report already exists for different results"
            );
            return Ok(());
        }
        let mut file = super::solid_output::SolidOutput::temporary(&self.path)?;
        serde_json::to_writer_pretty(&mut file, data)?;
        file.flush()?;
        file.persist_noclobber(self.path)?;
        Ok(())
    }
}

pub(super) fn snapshot(mp: &crate::cli::args::MpileupArgs) -> Option<SiteCounts> {
    mp.observations
        .as_ref()
        .map(|counts| std::mem::take(&mut *counts.sites.lock().unwrap()))
}

#[cfg(test)]
#[path = "../../../tests/unit/solid_report.rs"]
mod tests;
