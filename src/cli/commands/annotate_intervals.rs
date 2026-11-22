use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;
use std::path::Path;

use anyhow::{Context, Result, anyhow, bail};

use crate::annotate::cpu_v2::vcmp::{diff_refs, find_allele};
use crate::annotate::postproc::{OutputKind, PostProcessor};
use crate::annotate::structs::ani::{IntervalEntry, IntervalIndex};
use crate::annotate::structs::annotate_mode::AnnotateMode;
use crate::annotate::structs::tab::TabSchema;
use crate::cli::args::AnnotateArgs;
use crate::vcf::alleles::split_info;
use crate::vcf::{FieldType, HeaderInfo, RecordCanon, UnifiedVcfReader, VcfSink};

type ColumnsFile = (Vec<String>, Vec<Option<String>>);

#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum Method {
    #[default]
    First,
    Append,
    AppendMissing,
    Unique,
    Sum,
    Avg,
    Min,
    Max,
}

impl Method {
    fn parse(value: &str) -> Result<Self> {
        Ok(match value.trim().to_ascii_lowercase().as_str() {
            "first" => Self::First,
            "append" => Self::Append,
            "append-missing" => Self::AppendMissing,
            "unique" => Self::Unique,
            "sum" => Self::Sum,
            "avg" => Self::Avg,
            "min" => Self::Min,
            "max" => Self::Max,
            _ => bail!("unknown --merge-logic method {value:?}"),
        })
    }
}

struct Column {
    index: usize,
    destination: String,
    mode: AnnotateMode,
    method: Method,
    ty: FieldType,
}

struct SourceRecord {
    alleles: Option<Alleles>,
    values: Vec<Box<str>>,
}

struct Alleles {
    pos: u32,
    reference: Box<str>,
    alternate: Box<str>,
}

impl Alleles {
    fn target_index(&self, pos: u32, reference: &[u8], alternates: &[&[u8]]) -> Option<usize> {
        if self.pos != pos {
            return None;
        }
        let diff = diff_refs(reference, self.reference.as_bytes())?;
        self.alternate
            .split(',')
            .find_map(|alt| find_allele(alternates, alt.as_bytes(), &diff))
    }
}

impl Column {
    fn merged(
        &self,
        records: &[SourceRecord],
        matches: &[Option<usize>],
        destination: Option<&str>,
    ) -> Result<Option<String>> {
        let row = matches.iter().filter_map(|index| match *index {
            Some(i) => Some(&*records[i].values[self.index]),
            None if self.method == Method::AppendMissing => Some("."),
            None => None,
        });
        let keep_missing = self.method == Method::AppendMissing || self.mode.carry_over_missing;
        let values = row.filter(|value| !value.is_empty() && (*value != "." || keep_missing));
        let result = match self.method {
            Method::First if self.ty == FieldType::Flag => {
                values.into_iter().next().map(str::to_owned)
            }
            Method::First => {
                if let Some(value) = values.into_iter().next() {
                    if matches!(self.ty, FieldType::Integer | FieldType::Float) {
                        let filtered = value.split(',').filter(|&part| part != "." || keep_missing);
                        let result: Vec<_> = filtered
                            .map(|v| self.normalized(v))
                            .collect::<Result<_>>()?;
                        (!result.is_empty()).then(|| result.join(","))
                    } else {
                        Some(escape_info(value))
                    }
                } else {
                    None
                }
            }
            Method::Append | Method::AppendMissing | Method::Unique => {
                let initial = destination.filter(|value| {
                    self.mode.set_or_append && (*value != "." || self.mode.carry_over_missing)
                });
                let mut output = initial.map_or_else(String::new, str::to_owned);
                let mut seen = HashSet::new();
                for value in values {
                    if matches!(self.ty, FieldType::Integer | FieldType::Float) {
                        for value in value
                            .split(',')
                            .filter(|&value| value != "." || keep_missing)
                        {
                            append_value(&mut output, &self.normalized(value)?);
                        }
                    } else if self.method != Method::Unique || seen.insert(value) {
                        append_value(&mut output, &escape_info(value));
                    }
                }
                (!output.is_empty()).then_some(output)
            }
            _ => {
                let mut combined = Vec::<f64>::new();
                let mut count = 0;
                for value in values {
                    let numbers: Vec<_> = value
                        .split(',')
                        .filter(|&value| value != ".")
                        .map(|value| self.number(value))
                        .collect::<Result<_>>()?;
                    if numbers.is_empty() {
                        continue;
                    }
                    if count == 0 {
                        combined = numbers;
                    } else {
                        if combined.len() != numbers.len() {
                            bail!("cannot merge unequal vectors for INFO/{}", self.destination);
                        }
                        for (acc, number) in combined.iter_mut().zip(numbers) {
                            *acc = match self.method {
                                Method::Sum | Method::Avg => *acc + number,
                                Method::Min => acc.min(number),
                                Method::Max => acc.max(number),
                                _ => unreachable!(),
                            };
                        }
                    }
                    count += 1;
                }
                if count == 0 {
                    None
                } else {
                    if self.method == Method::Avg {
                        for value in &mut combined {
                            *value /= f64::from(count);
                        }
                    }
                    let values: Vec<_> = combined
                        .into_iter()
                        .map(|value| self.format_num(value))
                        .collect::<Result<_>>()?;
                    Some(values.join(","))
                }
            }
        };
        Ok(result.filter(|value| {
            self.mode.should_transfer(
                value == "." && self.method != Method::AppendMissing,
                destination.is_some(),
                destination == Some("."),
            )
        }))
    }

    fn number(&self, value: &str) -> Result<f64> {
        match self.ty {
            FieldType::Integer => value
                .parse::<i32>()
                .map(f64::from)
                .map_err(anyhow::Error::from),
            FieldType::Float => value
                .parse::<f32>()
                .map(f64::from)
                .map_err(anyhow::Error::from),
            _ => unreachable!(),
        }
        .with_context(|| format!("invalid value {value:?} for INFO/{}", self.destination))
    }

    fn normalized(&self, value: &str) -> Result<String> {
        if value == "." {
            return Ok(value.to_owned());
        }
        self.format_num(self.number(value)?)
    }

    fn format_num(&self, value: f64) -> Result<String> {
        if self.ty == FieldType::Integer {
            let value = value.trunc();
            if !(f64::from(i32::MIN + 8)..=f64::from(i32::MAX)).contains(&value) {
                bail!("integer out of range for INFO/{}", self.destination);
            }
            Ok((value as i32).to_string())
        } else {
            Ok(crate::vcf::canonical_float(&(value as f32).to_string()).into_owned())
        }
    }
}

fn append_value(output: &mut String, value: &str) {
    if !output.is_empty() {
        output.push(',');
    }
    output.push_str(value);
}

fn escape_info(value: &str) -> String {
    value.replace(';', "%3B").replace('=', "%3D")
}

fn method_map(values: impl IntoIterator<Item = String>) -> Result<HashMap<String, Method>> {
    let mut methods = HashMap::new();
    for item in values {
        for spec in item.split(',') {
            let (tag, method) = spec
                .rsplit_once(':')
                .ok_or_else(|| anyhow!("expected TAG:METHOD in --merge-logic, got {spec:?}"))?;
            let tag = tag.trim().strip_prefix("INFO/").unwrap_or(tag.trim());
            methods.insert(tag.to_owned(), Method::parse(method)?);
        }
    }
    Ok(methods)
}

pub(super) fn annotate_intervals(
    args: &AnnotateArgs,
    input: &Path,
    output: &Path,
    output_kind: OutputKind,
    mut postproc: PostProcessor,
    file_columns: Option<ColumnsFile>,
) -> Result<()> {
    if args.gpu || args.mmap_output || args.ram_output {
        bail!("--merge-logic requires streaming CPU output");
    }
    let source = args
        .annotations
        .as_deref()
        .ok_or_else(|| anyhow!("--merge-logic requires a TAB or BED source via --annotations"))?;
    let lower = source.to_string_lossy().to_ascii_lowercase();
    let is_bed = [".bed", ".bed.gz", ".bed.bgz"]
        .iter()
        .any(|suffix| lower.ends_with(suffix));
    if ![".tab", ".tab.gz", ".tab.bgz", ".tsv", ".tsv.gz", ".tsv.bgz"]
        .iter()
        .any(|suffix| lower.ends_with(suffix))
        && !is_bed
    {
        bail!("--merge-logic requires a TAB or BED source");
    }
    let mut specs = args.columns.as_deref().map_or_else(Vec::new, |columns| {
        columns.split(',').map(str::to_owned).collect()
    });
    let mut methods = args.merge_logic.clone();
    if let Some((names, types)) = file_columns {
        for (name, ty) in names.into_iter().zip(types) {
            if let Some(ty) = ty {
                let (_, column) = AnnotateMode::parse(&name);
                let destination = column.split_once(":=").map_or(column, |(dst, _)| dst);
                methods.push(format!("{destination}:{ty}"));
            }
            specs.push(name);
        }
    }
    let spec = specs.join(",");
    let schema = TabSchema::parse(source, Some(&spec))?;
    let allele_columns = schema.ref_idx.zip(schema.alt_idx);
    if allele_columns.is_some_and(|_| schema.to_idx.is_some() || is_bed) {
        bail!(
            "REF,ALT matching with --merge-logic requires a TAB source with POS and no TO column"
        );
    }
    if schema.to_idx.is_none() && allele_columns.is_none() {
        bail!("--merge-logic requires FROM,TO interval columns or POS,REF,ALT columns");
    }
    if schema.ref_idx.is_some() != schema.alt_idx.is_some()
        || schema.info_start.is_some()
        || schema.id_idx.is_some()
        || schema.qual_idx.is_some()
        || schema.filter_idx.is_some()
        || specs.iter().any(|spec| {
            let (_, tag) = AnnotateMode::parse(spec);
            tag.starts_with("FORMAT/") || tag.starts_with("FMT/") || spec.starts_with('~')
        })
    {
        bail!("--merge-logic supports named INFO annotation columns");
    }

    let mut reader = UnifiedVcfReader::open(input)?;
    let headers = reader.header()?;
    let mut definitions = HeaderInfo::parse(&headers);
    definitions
        .info
        .extend(HeaderInfo::parse(&postproc.extra_header_lines).info);
    let mut methods = method_map(methods)?;
    let mut columns = Vec::with_capacity(schema.info_cols.len());
    for tag in schema.info_cols {
        let definition = definitions.info.get(&tag.dst_key).ok_or_else(|| {
            anyhow!(
                "INFO/{} is not defined in the VCF header; add its definition with -h",
                tag.dst_key
            )
        })?;
        let mut method = methods.remove(&tag.dst_key).unwrap_or_default();
        let numeric = matches!(definition.ty, FieldType::Integer | FieldType::Float);
        if tag.mode.set_or_append {
            method = if numeric {
                Method::Append
            } else {
                Method::Unique
            };
        }
        let unsupported = definition.number.is_per_allele()
            || (definition.ty == FieldType::Flag && method != Method::First)
            || (numeric && method == Method::Unique)
            || (!numeric
                && matches!(
                    method,
                    Method::Sum | Method::Avg | Method::Min | Method::Max
                ));
        if unsupported {
            bail!(
                "INFO/{} has incompatible Type or Number for --merge-logic",
                tag.dst_key
            );
        }
        if matches!(method, Method::Append | Method::AppendMissing)
            && definition.number != crate::vcf::FieldNumber::Dot
            && !tag.mode.set_or_append
        {
            bail!(
                "--merge-logic append requires Number=. for INFO/{}",
                tag.dst_key
            );
        }
        let index = tag.index;
        columns.push(Column {
            index,
            destination: tag.dst_key,
            mode: tag.mode,
            method,
            ty: definition.ty,
        });
    }
    if let Some(tag) = methods.keys().next() {
        bail!("INFO/{tag} is not an annotation column");
    }

    let mut positions = HashMap::<String, Vec<IntervalEntry>>::new();
    let mut records = Vec::new();
    let mut line = String::new();
    let mut source_reader = crate::util::open_text_maybe_gz(source)?;
    let mut line_no = 0;
    while source_reader.read_line(&mut line)? != 0 {
        line_no += 1;
        if !line.starts_with('#') && !line.trim().is_empty() {
            let parts: Vec<_> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
            let col = |index| {
                parts.get(index).copied().ok_or_else(|| {
                    anyhow!(
                        "missing column {} in {} line {line_no}",
                        index + 1,
                        source.display()
                    )
                })
            };
            let chrom = col(schema.chrom_idx)?;
            let start = col(schema.pos_idx)?
                .parse::<u32>()
                .context("invalid annotation interval start")?;
            let start = if is_bed {
                start.checked_add(1).context("annotation start overflows")?
            } else {
                start
            };
            let end = schema.to_idx.map_or(Ok(start), |end_col| {
                col(end_col)?
                    .parse::<u32>()
                    .context("invalid annotation interval end")
            })?;
            if is_bed && start == end.saturating_add(1) {
                line.clear();
                continue;
            }
            if start == 0 || end < start {
                bail!(
                    "invalid annotation interval in {} line {line_no}",
                    source.display()
                );
            }
            positions
                .entry(chrom.to_owned())
                .or_default()
                .push(IntervalEntry {
                    start,
                    end,
                    entry_idx: records.len(),
                });
            let alleles = allele_columns
                .map(|(reference, alternate)| -> Result<_> {
                    Ok(Alleles {
                        pos: start,
                        reference: col(reference)?.into(),
                        alternate: col(alternate)?.into(),
                    })
                })
                .transpose()?;
            records.push(SourceRecord {
                alleles,
                values: columns
                    .iter()
                    .map(|column| col(column.index).map(Box::<str>::from))
                    .collect::<Result<Vec<_>>>()?,
            });
        }
        line.clear();
    }
    let positions: HashMap<_, _> = positions
        .into_iter()
        .map(|(chrom, mut entries)| {
            entries.sort_by_key(|entry| (entry.start, Reverse(entry.end)));
            (chrom, IntervalIndex::new(entries))
        })
        .collect();
    for (index, column) in columns.iter_mut().enumerate() {
        column.index = index;
    }

    postproc.match_tags = columns
        .iter()
        .map(|column| column.destination.clone())
        .collect();
    let headers = super::prepare_postproc_headers(headers, args, &mut postproc)?;
    let mut output_sink = VcfSink::open(Some(output), output_kind, &headers)?;
    output_sink.write_header(&headers)?;
    let mut canon = RecordCanon::from_headers(&headers);
    let mut overlaps = Vec::new();
    let mut matches = Vec::new();
    let append_missing_by_alt = columns
        .iter()
        .any(|column| column.method == Method::AppendMissing);
    while let Some(line) = reader.read_line()? {
        if line.is_empty() {
            continue;
        }
        overlaps.clear();
        matches.clear();
        let (chrom, start, end) =
            crate::csi::vcf_line_interval(&line).context("invalid VCF interval")?;
        let pos = u32::try_from(start + 1).context("VCF start out of range")?;
        if let Some(index) = positions.get(chrom) {
            index.overlapping(
                pos,
                if allele_columns.is_some() {
                    pos
                } else {
                    u32::try_from(end).context("VCF end out of range")?
                },
                &mut overlaps,
            );
        }
        if allele_columns.is_some() && !overlaps.is_empty() {
            let mut vcf_columns = line.split('\t');
            let reference = vcf_columns.nth(3).context("missing VCF REF")?;
            let alternate = vcf_columns.next().context("missing VCF ALT")?;
            match_allele_rows(
                &records,
                &overlaps,
                &mut matches,
                pos,
                reference,
                alternate,
                append_missing_by_alt,
            );
        } else {
            matches.extend(overlaps.iter().copied().map(Some));
        }
        let updated = if allele_columns.is_some() && matches.is_empty() {
            None
        } else {
            annotate_line(&line, &columns, &records, &matches)?
        };
        super::write_processed_line(
            &mut output_sink,
            updated.as_deref().unwrap_or(&line),
            &postproc,
            &mut canon,
        )?;
    }
    output_sink.finish()?;
    if let Some(format) = args.write_index.as_deref() {
        crate::vcf::sink::write_output_index(Some(output), format)?;
    }
    Ok(())
}

fn match_allele_rows(
    records: &[SourceRecord],
    overlaps: &[usize],
    matches: &mut Vec<Option<usize>>,
    pos: u32,
    reference: &str,
    alternate: &str,
    append_missing: bool,
) {
    let alternates: Vec<_> = alternate.split(',').map(str::as_bytes).collect();
    if append_missing {
        matches.resize(alternates.len(), None);
    }
    for &index in overlaps {
        if let Some(alt) = records[index]
            .alleles
            .as_ref()
            .and_then(|alleles| alleles.target_index(pos, reference.as_bytes(), &alternates))
        {
            if append_missing {
                matches[alt].get_or_insert(index);
            } else {
                matches.push(Some(index));
            }
        }
    }
    if matches.iter().all(Option::is_none) {
        matches.clear();
    }
}

fn annotate_line(
    line: &str,
    columns: &[Column],
    records: &[SourceRecord],
    matches: &[Option<usize>],
) -> Result<Option<String>> {
    let mut fields: Vec<_> = line.splitn(9, '\t').collect();
    let raw_info = *fields.get(7).context("incomplete VCF record")?;
    let mut info: Vec<_> = split_info(raw_info)
        .into_iter()
        .map(|(key, value)| (key.to_owned(), value.map(str::to_owned)))
        .collect();
    let mut changed = false;
    let in_output_order = columns
        .iter()
        .filter(|column| column.method == Method::First)
        .chain(
            columns
                .iter()
                .filter(|column| column.method != Method::First),
        );
    for column in in_output_order {
        let existing = info.iter().position(|(key, _)| key == &column.destination);
        let destination = existing.map(|index| info[index].1.as_deref().unwrap_or("1"));
        let Some(value) = column.merged(records, matches, destination)? else {
            if let Some(index) = existing
                && column.method != Method::First
                && matches!(column.ty, FieldType::Integer | FieldType::Float)
                && column
                    .mode
                    .should_transfer(false, true, destination == Some("."))
            {
                info.remove(index);
                changed = true;
            }
            continue;
        };
        changed = true;
        let value = if column.ty == FieldType::Flag {
            match value.as_str() {
                "1" => None,
                "0" => {
                    if let Some(index) = existing {
                        info.remove(index);
                    }
                    continue;
                }
                _ => bail!("expected 0 or 1 for INFO/{}", column.destination),
            }
        } else {
            Some(value)
        };
        if let Some(index) = existing {
            info[index].1 = value;
        } else {
            info.push((column.destination.clone(), value));
        }
    }
    if !changed {
        return Ok(None);
    }
    let serialized = crate::vcf::alleles::join_info(&info);
    fields[7] = &serialized;
    Ok(Some(fields.join("\t")))
}
