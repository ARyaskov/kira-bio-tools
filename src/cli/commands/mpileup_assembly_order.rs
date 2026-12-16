use std::collections::BTreeMap;
use std::io::Write;

use anyhow::{Context, Result};

use super::asm_cfg;
use crate::call::GvcfBlocker;
use crate::fx::FxHashMap;

type Position = (usize, u64);

#[derive(Default)]
struct SiteRows {
    ordinary: Vec<Vec<u8>>,
    assembled: BTreeMap<(String, String), Vec<u8>>,
}

pub(super) struct AssemblyOrder<'a> {
    ids: FxHashMap<&'a str, usize>,
    rows: BTreeMap<Position, SiteRows>,
    pub(super) output: Vec<u8>,
}

impl<'a> AssemblyOrder<'a> {
    pub(super) fn new(ref_names: &'a [String]) -> Self {
        Self {
            ids: ref_names
                .iter()
                .enumerate()
                .map(|(id, name)| (name.as_str(), id))
                .collect(),
            rows: BTreeMap::new(),
            output: Vec::new(),
        }
    }

    fn ingest(&mut self) -> Result<()> {
        let output = std::str::from_utf8(&self.output)?;
        for record in output.split_inclusive('\n') {
            let mut fields = record.trim_end_matches('\n').split('\t');
            let chrom = fields.next().context("missing mpileup chromosome")?;
            let id = *self.ids.get(chrom).context("unknown mpileup chromosome")?;
            let pos = fields.next().context("missing mpileup position")?.parse()?;
            let reference = fields.nth(1).context("missing mpileup REF")?;
            let alternate = fields.next().context("missing mpileup ALT")?;
            let info = fields.nth(2).context("missing mpileup INFO")?;
            let site = self.rows.entry((id, pos)).or_default();
            if info.split(';').any(|tag| tag == "ASSEMBLED") {
                site.assembled
                    .entry((reference.to_owned(), alternate.to_owned()))
                    .or_insert_with(|| record.as_bytes().to_vec());
            } else {
                site.ordinary.push(record.as_bytes().to_vec());
            }
        }
        self.output.clear();
        Ok(())
    }

    pub(super) fn advance(
        &mut self,
        next_ref: usize,
        next_pos: u32,
        gvcf: Option<&GvcfBlocker>,
        out: &mut impl Write,
    ) -> Result<()> {
        self.ingest()?;
        let mut before = (
            next_ref,
            u64::from(next_pos.saturating_sub(asm_cfg().up)) + 1,
        );
        if let Some((chrom, pos)) = gvcf.and_then(GvcfBlocker::open_ref_start) {
            let id = *self.ids.get(chrom).context("unknown gVCF chromosome")?;
            before = before.min((id, pos));
        }
        while self
            .rows
            .first_key_value()
            .is_some_and(|(key, _)| *key < before)
        {
            let (_, site) = self
                .rows
                .pop_first()
                .context("missing pending mpileup site")?;
            Self::write_site(site, out)?;
        }
        Ok(())
    }

    fn write_site(site: SiteRows, out: &mut impl Write) -> Result<()> {
        for row in site.ordinary {
            out.write_all(&row)?;
        }
        for row in site.assembled.into_values() {
            out.write_all(&row)?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self, out: &mut impl Write) -> Result<()> {
        self.ingest()?;
        for site in self.rows.into_values() {
            Self::write_site(site, out)?;
        }
        Ok(())
    }
}
