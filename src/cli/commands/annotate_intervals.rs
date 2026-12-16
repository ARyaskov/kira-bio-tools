use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::csi::{IndexedVcfReader, TBX_GENERIC, TBX_UCSC, find_index_for};

use anyhow::{Context, Result, anyhow, bail};

use crate::annotate::cpu_v2::vcmp::{diff_refs, find_allele};
use crate::annotate::postproc::{OutputKind, PostProcessor};
use crate::annotate::structs::ani::{IntervalEntry, IntervalIndex};
use crate::annotate::structs::annotate_mode::AnnotateMode;
use crate::annotate::structs::tab::TabSchema;
use crate::cli::args::AnnotateArgs;
use crate::vcf::alleles::split_info;
use crate::vcf::{ContigDict, FieldType, HeaderInfo, RecordCanon, UnifiedVcfReader, VcfSink};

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

struct SourceParser<'a> {
    path: &'a Path,
    is_bed: bool,
    schema: &'a TabSchema,
    value_columns: Vec<usize>,
}

struct Row<'a> {
    chrom: &'a str,
    start: u32,
    end: u32,
    parts: Vec<&'a str>,
}

impl SourceParser<'_> {
    fn parse<'a>(&self, line: &'a str) -> Result<Option<Row<'a>>> {
        if line.starts_with('#') || line.trim().is_empty() {
            return Ok(None);
        }
        let parts: Vec<_> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
        let col = |index| {
            parts
                .get(index)
                .copied()
                .ok_or_else(|| anyhow!("missing column {} in {}", index + 1, self.path.display()))
        };
        let chrom = col(self.schema.chrom_idx)?;
        let start = col(self.schema.pos_idx)?
            .parse::<u32>()
            .context("invalid annotation interval start")?;
        let start = if self.is_bed {
            start.checked_add(1).context("annotation start overflows")?
        } else {
            start
        };
        let end = self.schema.to_idx.map_or(Ok(start), |end_col| {
            col(end_col)?
                .parse::<u32>()
                .context("invalid annotation interval end")
        })?;
        if self.is_bed && start == end.saturating_add(1) {
            return Ok(None);
        }
        if start == 0 || end < start {
            bail!("invalid annotation interval");
        }
        for index in self
            .value_columns
            .iter()
            .copied()
            .chain(self.schema.ref_idx)
            .chain(self.schema.alt_idx)
        {
            col(index)?;
        }
        Ok(Some(Row {
            chrom,
            start,
            end,
            parts,
        }))
    }

    fn record(&self, row: &Row<'_>) -> SourceRecord {
        SourceRecord {
            alleles: self
                .schema
                .ref_idx
                .zip(self.schema.alt_idx)
                .map(|(reference, alternate)| Alleles {
                    pos: row.start,
                    reference: row.parts[reference].into(),
                    alternate: row.parts[alternate].into(),
                }),
            values: self
                .value_columns
                .iter()
                .map(|&column| row.parts[column].into())
                .collect(),
        }
    }

    fn indexed(&self) -> Result<Option<IndexedVcfReader>> {
        let Some(path) = find_index_for(self.path) else {
            return Ok(None);
        };
        let index = IndexedVcfReader::open_with_index(self.path, &path)?;
        let expected_format = if self.is_bed { TBX_UCSC } else { TBX_GENERIC };
        let matches = index.index().tabix_header().is_some_and(|header| {
            let end_matches = if let Some(end) = self.schema.to_idx {
                usize::try_from(header.col_end).ok() == Some(end + 1)
            } else {
                header.col_end == 0 || header.col_end == header.col_beg
            };
            header.format == expected_format
                && usize::try_from(header.col_seq).ok() == Some(self.schema.chrom_idx + 1)
                && usize::try_from(header.col_beg).ok() == Some(self.schema.pos_idx + 1)
                && end_matches
                && header.skip == 0
                && header.meta == i32::from(b'#')
        });
        Ok(matches.then_some(index))
    }

    fn reader(&self) -> Result<Box<dyn BufRead>> {
        let mut file = std::fs::File::open(self.path)
            .with_context(|| format!("open {}", self.path.display()))?;
        let mut prefix = Vec::with_capacity(2);
        (&mut file).take(2).read_to_end(&mut prefix)?;
        let gzip = prefix == [0x1f, 0x8b];
        let input = io::Cursor::new(prefix).chain(file);
        if gzip {
            Ok(Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(
                input,
            ))))
        } else {
            Ok(Box::new(BufReader::new(input)))
        }
    }

    fn visit<F>(&self, mut f: F) -> Result<()>
    where
        F: FnMut(Row<'_>) -> bool,
    {
        let mut input = self.reader()?;
        let mut line = String::new();
        let mut line_no = 0;
        while input.read_line(&mut line)? != 0 {
            line_no += 1;
            let row = self
                .parse(&line)
                .with_context(|| format!("{} line {line_no}", self.path.display()))?;
            if let Some(row) = row
                && !f(row)
            {
                break;
            }
            line.clear();
        }
        Ok(())
    }
}

type ContigRanks = HashMap<Box<str>, usize>;

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum ContigKey {
    Rank(usize),
    Name(Box<str>),
}

enum ContigOrder {
    Discovered(ContigRanks),
    Declared(Box<ContigDict>),
}

impl ContigOrder {
    fn key(&self, chrom: &str) -> Option<ContigKey> {
        match self {
            Self::Discovered(ranks) => ranks.get(chrom).copied().map(ContigKey::Rank),
            Self::Declared(contigs) => Some(contigs.id(chrom).map_or_else(
                || ContigKey::Name(chrom.into()),
                |rank| ContigKey::Rank(rank as usize),
            )),
        }
    }
}

struct Located {
    start: u32,
    end: u32,
    record: SourceRecord,
}

impl Located {
    fn new(parser: &SourceParser<'_>, row: &Row<'_>) -> Self {
        Self {
            start: row.start,
            end: row.end,
            record: parser.record(row),
        }
    }

    fn order(&self) -> (u32, Reverse<u32>) {
        (self.start, Reverse(self.end))
    }
}

struct Sweep {
    order: ContigOrder,
    reader: Box<dyn BufRead>,
    line: String,
    line_no: usize,
    finished: bool,
    pending: Option<(ContigKey, Located)>,
    active: Vec<Located>,
    last: Option<(ContigKey, u32)>,
    last_source: Option<(ContigKey, u32)>,
}

impl Sweep {
    fn open(parser: &SourceParser<'_>) -> Result<Option<Self>> {
        let mut ranks = ContigRanks::new();
        let mut previous = None;
        let mut sorted = true;
        parser.visit(|row| {
            let next = ranks.len();
            let rank = match ranks.get(row.chrom) {
                Some(&rank) => rank,
                None => {
                    ranks.insert(row.chrom.into(), next);
                    next
                }
            };
            let key = (rank, row.start);
            sorted = previous.is_none_or(|last| last <= key);
            previous = Some(key);
            sorted
        })?;
        if !sorted {
            return Ok(None);
        }
        Self::with_order(parser, ContigOrder::Discovered(ranks)).map(Some)
    }

    fn with_order(parser: &SourceParser<'_>, order: ContigOrder) -> Result<Self> {
        Ok(Self {
            order,
            reader: parser.reader()?,
            line: String::new(),
            line_no: 0,
            finished: false,
            pending: None,
            active: Vec::new(),
            last: None,
            last_source: None,
        })
    }

    fn advance(&mut self, parser: &SourceParser<'_>, retain: bool) -> Result<bool> {
        if self.finished {
            return Ok(false);
        }
        self.line.clear();
        while self.reader.read_line(&mut self.line)? != 0 {
            self.line_no += 1;
            if let Some(row) = parser
                .parse(&self.line)
                .with_context(|| format!("{} line {}", parser.path.display(), self.line_no))?
            {
                let key = self
                    .order
                    .key(row.chrom)
                    .context("annotation source changed while reading sorted intervals")?;
                if matches!(self.order, ContigOrder::Declared(_)) {
                    let position = (key.clone(), row.start);
                    if self
                        .last_source
                        .as_ref()
                        .is_some_and(|last| *last > position)
                    {
                        bail!(
                            "unsorted annotation source {} line {} at {}:{}",
                            parser.path.display(),
                            self.line_no,
                            row.chrom,
                            row.start
                        );
                    }
                    self.last_source = Some(position);
                }
                if retain {
                    self.pending = Some((key, Located::new(parser, &row)));
                    return Ok(true);
                }
            }
            self.line.clear();
        }
        self.finished = true;
        Ok(false)
    }

    fn search(
        &mut self,
        parser: &SourceParser<'_>,
        key: ContigKey,
        start: u32,
        end: u32,
    ) -> Result<()> {
        if self.last.as_ref().is_some_and(|(last, _)| *last != key) {
            self.active.clear();
        }
        self.last = Some((key.clone(), start));
        self.active.retain(|row| row.end >= start);
        let previous = self.active.len();
        loop {
            if self.pending.is_none() && !self.advance(parser, true)? {
                break;
            }
            let Some((row_rank, row)) = &self.pending else {
                break;
            };
            if *row_rank > key || (*row_rank == key && row.start > end) {
                break;
            }
            let (row_rank, row) = self.pending.take().unwrap();
            if row_rank == key && row.end >= start {
                self.active.push(row);
            }
        }
        self.active[previous..].sort_by_key(Located::order);
        Ok(())
    }
}

enum Lookup {
    Indexed {
        reader: Box<IndexedVcfReader>,
        chrom: String,
        first: u32,
        last: u32,
        rows: Vec<Located>,
        positions: Option<IntervalIndex>,
    },
    Sweep(Sweep),
    Loaded {
        positions: HashMap<String, IntervalIndex>,
        records: Vec<SourceRecord>,
    },
}

impl Lookup {
    fn open(parser: &SourceParser<'_>, declared: Option<ContigDict>) -> Result<Self> {
        if let Some(contigs) = declared {
            return Ok(Self::Sweep(Sweep::with_order(
                parser,
                ContigOrder::Declared(Box::new(contigs)),
            )?));
        }
        if let Some(reader) = parser.indexed()? {
            return Ok(Self::Indexed {
                reader: Box::new(reader),
                chrom: String::new(),
                first: 0,
                last: 0,
                rows: Vec::new(),
                positions: None,
            });
        }
        if let Some(sweep) = Sweep::open(parser)? {
            return Ok(Self::Sweep(sweep));
        }
        Self::load(parser)
    }

    fn load(parser: &SourceParser<'_>) -> Result<Self> {
        let mut positions = HashMap::<String, Vec<IntervalEntry>>::new();
        let mut records = Vec::new();
        parser.visit(|row| {
            positions
                .entry(row.chrom.to_owned())
                .or_default()
                .push(IntervalEntry {
                    start: row.start,
                    end: row.end,
                    entry_idx: records.len(),
                });
            records.push(parser.record(&row));
            true
        })?;
        let positions = positions
            .into_iter()
            .map(|(chrom, mut entries)| {
                entries.sort_by_key(|entry| (entry.start, Reverse(entry.end)));
                (chrom, IntervalIndex::new(entries))
            })
            .collect();
        Ok(Self::Loaded { positions, records })
    }

    fn overlapping<'a>(
        &'a mut self,
        parser: &SourceParser<'_>,
        chrom: &str,
        start: u32,
        end: u32,
        indices: &mut Vec<usize>,
    ) -> Result<Vec<&'a SourceRecord>> {
        let key = if let Self::Sweep(sweep) = &*self {
            let Some(key) = sweep.order.key(chrom) else {
                return Ok(Vec::new());
            };
            if sweep
                .last
                .as_ref()
                .is_some_and(|(last, pos)| (&key, start) < (last, *pos))
            {
                if matches!(sweep.order, ContigOrder::Declared(_)) {
                    bail!("unsorted input VCF at {chrom}:{start}");
                }
                *self = Self::load(parser)?;
            }
            Some(key)
        } else {
            None
        };
        let rows = match self {
            Self::Indexed {
                reader,
                chrom: cached_chrom,
                first,
                last,
                rows,
                positions,
            } => {
                if cached_chrom != chrom || start < *first || end > *last {
                    rows.clear();
                    *first = start;
                    *last = end.max(start.saturating_add(16_383));
                    cached_chrom.clear();
                    cached_chrom.push_str(chrom);
                    reader.query(chrom, *first, *last, |line| {
                        if let Some(row) = parser.parse(line)? {
                            rows.push(Located::new(parser, &row));
                        }
                        Ok(true)
                    })?;
                    rows.sort_by_key(Located::order);
                    *positions = Some(IntervalIndex::new(
                        rows.iter()
                            .enumerate()
                            .map(|(entry_idx, row)| IntervalEntry {
                                start: row.start,
                                end: row.end,
                                entry_idx,
                            })
                            .collect(),
                    ));
                }
                if let Some(index) = positions {
                    index.overlapping(start, end, indices);
                }
                return Ok(indices.iter().map(|&index| &rows[index].record).collect());
            }
            Self::Sweep(sweep) => {
                sweep.search(parser, key.unwrap(), start, end)?;
                &sweep.active
            }
            Self::Loaded { positions, records } => {
                if let Some(index) = positions.get(chrom) {
                    index.overlapping(start, end, indices);
                }
                return Ok(indices.iter().map(|&index| &records[index]).collect());
            }
        };
        Ok(rows
            .iter()
            .take_while(|row| row.start <= end)
            .filter(|row| row.end >= start)
            .map(|row| &row.record)
            .collect())
    }

    fn finish(&mut self, parser: &SourceParser<'_>) -> Result<()> {
        if let Self::Sweep(sweep) = self
            && matches!(sweep.order, ContigOrder::Declared(_))
        {
            sweep.pending = None;
            sweep.advance(parser, false)?;
        }
        Ok(())
    }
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
        matches: &[Option<&SourceRecord>],
        destination: Option<&str>,
    ) -> Result<Option<String>> {
        let row = matches.iter().filter_map(|record| match *record {
            Some(record) => Some(&*record.values[self.index]),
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
    let option = if args.sorted_annotations {
        "--sorted-annotations"
    } else {
        "--merge-logic"
    };
    if args.gpu || args.mmap_output || args.ram_output {
        bail!("{option} requires streaming CPU output");
    }
    let source = args
        .annotations
        .as_deref()
        .ok_or_else(|| anyhow!("{option} requires a TAB or BED source via --annotations"))?;
    let lower = source.to_string_lossy().to_ascii_lowercase();
    let is_bed = [".bed", ".bed.gz", ".bed.bgz"]
        .iter()
        .any(|suffix| lower.ends_with(suffix));
    if ![".tab", ".tab.gz", ".tab.bgz", ".tsv", ".tsv.gz", ".tsv.bgz"]
        .iter()
        .any(|suffix| lower.ends_with(suffix))
        && !is_bed
    {
        bail!("{option} requires a TAB or BED source");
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
        bail!("REF,ALT matching with {option} requires a TAB source with POS and no TO column");
    }
    if schema.to_idx.is_none() && allele_columns.is_none() {
        bail!("{option} requires FROM,TO interval columns or POS,REF,ALT columns");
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
        bail!("{option} supports named INFO annotation columns");
    }

    let mut reader = UnifiedVcfReader::open(input)?;
    let headers = reader.header()?;
    let mut definitions = HeaderInfo::parse(&headers);
    definitions
        .info
        .extend(HeaderInfo::parse(&postproc.extra_header_lines).info);
    let mut methods = method_map(methods)?;
    let mut columns = Vec::with_capacity(schema.info_cols.len());
    for tag in &schema.info_cols {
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
            destination: tag.dst_key.clone(),
            mode: tag.mode,
            method,
            ty: definition.ty,
        });
    }
    if let Some(tag) = methods.keys().next() {
        bail!("INFO/{tag} is not an annotation column");
    }

    let parser = SourceParser {
        path: source,
        is_bed,
        schema: &schema,
        value_columns: columns.iter().map(|column| column.index).collect(),
    };
    let mut lookup = Lookup::open(
        &parser,
        args.sorted_annotations.then_some(definitions.contigs),
    )?;
    for (index, column) in columns.iter_mut().enumerate() {
        column.index = index;
    }

    postproc.match_tags = columns
        .iter()
        .map(|column| column.destination.clone())
        .collect();
    let headers = super::prepare_postproc_headers(headers, args, &mut postproc)?;
    let staged = if args.sorted_annotations {
        Some(if output == Path::new("-") {
            tempfile::NamedTempFile::new()?
        } else {
            let parent = output
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            tempfile::NamedTempFile::new_in(parent)?
        })
    } else {
        None
    };
    let mut output_sink = VcfSink::open(
        Some(staged.as_ref().map_or(output, |file| file.path())),
        output_kind,
        &headers,
    )?;
    output_sink.write_header(&headers)?;
    let mut canon = RecordCanon::from_headers(&headers);
    let mut indices = Vec::new();
    let append_missing_by_alt = columns
        .iter()
        .any(|column| column.method == Method::AppendMissing);
    while let Some(line) = reader.read_line()? {
        if line.is_empty() {
            continue;
        }
        indices.clear();
        let (chrom, start, end) =
            crate::csi::vcf_line_interval(&line).context("invalid VCF interval")?;
        let pos = u32::try_from(start + 1).context("VCF start out of range")?;
        let last = if allele_columns.is_some() {
            pos
        } else {
            u32::try_from(end).context("VCF end out of range")?
        };
        let overlaps = lookup.overlapping(&parser, chrom, pos, last, &mut indices)?;
        let matches = if allele_columns.is_some() && !overlaps.is_empty() {
            let mut vcf_columns = line.split('\t');
            let reference = vcf_columns.nth(3).context("missing VCF REF")?;
            let alternate = vcf_columns.next().context("missing VCF ALT")?;
            match_allele_rows(overlaps, pos, reference, alternate, append_missing_by_alt)
        } else {
            overlaps.into_iter().map(Some).collect()
        };
        let updated = if allele_columns.is_some() && matches.is_empty() {
            None
        } else {
            annotate_line(&line, &columns, &matches)?
        };
        super::write_processed_line(
            &mut output_sink,
            updated.as_deref().unwrap_or(&line),
            &postproc,
            &mut canon,
        )?;
    }
    lookup.finish(&parser)?;
    output_sink.finish()?;
    if let Some(staged) = staged {
        if output == Path::new("-") {
            io::copy(&mut staged.reopen()?, &mut io::stdout().lock())?;
        } else {
            staged.persist(output)?;
        }
    }
    if let Some(format) = args.write_index.as_deref() {
        crate::vcf::sink::write_output_index(Some(output), format)?;
    }
    Ok(())
}

fn match_allele_rows<'a>(
    overlaps: Vec<&'a SourceRecord>,
    pos: u32,
    reference: &str,
    alternate: &str,
    append_missing: bool,
) -> Vec<Option<&'a SourceRecord>> {
    let mut matches = Vec::new();
    let alternates: Vec<_> = alternate.split(',').map(str::as_bytes).collect();
    if append_missing {
        matches.resize(alternates.len(), None);
    }
    for record in overlaps {
        if let Some(alt) = record
            .alleles
            .as_ref()
            .and_then(|alleles| alleles.target_index(pos, reference.as_bytes(), &alternates))
        {
            if append_missing {
                matches[alt].get_or_insert(record);
            } else {
                matches.push(Some(record));
            }
        }
    }
    if matches.iter().all(Option::is_none) {
        matches.clear();
    }
    matches
}

fn annotate_line(
    line: &str,
    columns: &[Column],
    matches: &[Option<&SourceRecord>],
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
        let Some(value) = column.merged(matches, destination)? else {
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
