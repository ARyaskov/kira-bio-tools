mod caller_math;
mod genomic_key;
pub use caller_math::{erfc, fmt_g, push_g};
pub use genomic_key::{ChrId, GenomicKey};

use memmap2::MmapMut;
use std::fs::OpenOptions;
use std::path::Path;
use std::time::{Duration, Instant};

/// Canonical human chromosome number (1-22, X=23, Y=24, MT=25). Only used by
/// the annotation engine as a fallback key space; everything else resolves
/// contigs through the header dictionary.
pub fn chr_name_to_id(name: &str) -> Option<u8> {
    let n = name.trim().trim_start_matches("chr");

    match n {
        "1" => Some(1),
        "2" => Some(2),
        "3" => Some(3),
        "4" => Some(4),
        "5" => Some(5),
        "6" => Some(6),
        "7" => Some(7),
        "8" => Some(8),
        "9" => Some(9),
        "10" => Some(10),
        "11" => Some(11),
        "12" => Some(12),
        "13" => Some(13),
        "14" => Some(14),
        "15" => Some(15),
        "16" => Some(16),
        "17" => Some(17),
        "18" => Some(18),
        "19" => Some(19),
        "20" => Some(20),
        "21" => Some(21),
        "22" => Some(22),
        "X" => Some(23),
        "Y" => Some(24),
        "MT" | "M" => Some(25),
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VcfFormat {
    Plain,
    Gzip,
    Bgzf,
}

pub fn detect_format<P: AsRef<Path>>(path: P) -> std::io::Result<VcfFormat> {
    use std::fs::File;
    use std::io::Read;

    let mut file = File::open(path)?;
    let mut header = [0u8; 18];
    let n = file.read(&mut header)?;

    if n < 2 {
        return Ok(VcfFormat::Plain);
    }

    if header[0] == 0x1f && header[1] == 0x8b {
        if n >= 18 && header[12] == b'B' && header[13] == b'C' {
            return Ok(VcfFormat::Bgzf);
        }
        return Ok(VcfFormat::Gzip);
    }

    Ok(VcfFormat::Plain)
}

pub struct Timer {
    start: Instant,
    label: String,
}

impl Timer {
    pub fn new(label: &str) -> Self {
        Self {
            start: Instant::now(),
            label: label.to_string(),
        }
    }

    pub fn elapsed(&self) -> Duration {
        self.start.elapsed()
    }

    pub fn print_elapsed(&self) {
        let elapsed = self.elapsed();
        if elapsed.as_secs() > 0 {
            eprintln!("{}: {:.2}s", self.label, elapsed.as_secs_f64());
        } else {
            eprintln!("{}: {:.2}ms", self.label, elapsed.as_secs_f64() * 1000.0);
        }
    }
}

impl Drop for Timer {
    fn drop(&mut self) {
        self.print_elapsed();
    }
}

pub fn format_size(bytes: u64) -> String {
    const KB: u64 = 1024;
    const MB: u64 = KB * 1024;
    const GB: u64 = MB * 1024;

    if bytes >= GB {
        format!("{:.2} GB", bytes as f64 / GB as f64)
    } else if bytes >= MB {
        format!("{:.2} MB", bytes as f64 / MB as f64)
    } else if bytes >= KB {
        format!("{:.2} KB", bytes as f64 / KB as f64)
    } else {
        format!("{} B", bytes)
    }
}

/// A genomic region, 1-based inclusive. `start`/`end` are `None` when the
/// region names a whole contig.
#[derive(Debug, Clone)]
pub struct Region {
    pub chr: String,
    pub start: Option<u32>,
    pub end: Option<u32>,
}

/// Parse a decimal that may contain thousands separators (`1,000,000`) or an
/// SI suffix (`1k`, `2M`, `3G`), as htslib does.
pub fn parse_coordinate(s: &str) -> Option<u32> {
    let s = s.trim();
    if s.is_empty() {
        return None;
    }
    let (num, mult): (&str, u64) = match s.as_bytes()[s.len() - 1].to_ascii_lowercase() {
        b'k' => (&s[..s.len() - 1], 1_000),
        b'm' => (&s[..s.len() - 1], 1_000_000),
        b'g' => (&s[..s.len() - 1], 1_000_000_000),
        _ => (s, 1),
    };
    let cleaned: String = num.chars().filter(|c| *c != ',').collect();
    if cleaned.is_empty() || !cleaned.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let v: u64 = cleaned.parse().ok()?;
    u32::try_from(v.checked_mul(mult)?).ok()
}

impl Region {
    /// Parse `chr`, `chr:beg-end`, `chr:beg-` or `chr:pos`. With
    /// `one_coord`, `chr:pos` is a single position (bcftools); otherwise it
    /// runs to the end of the contig (tabix/samtools).
    pub fn parse_with(s: &str, one_coord: bool) -> Option<Self> {
        let s = s.trim();
        if s.is_empty() {
            return None;
        }
        // The last ':' separates the range so contig names may contain ':'.
        let Some(colon) = s.rfind(':') else {
            return Some(Region {
                chr: s.to_string(),
                start: None,
                end: None,
            });
        };
        let (chr, range) = (&s[..colon], &s[colon + 1..]);
        if chr.is_empty() {
            return None;
        }
        if range.is_empty() {
            return Some(Region {
                chr: chr.to_string(),
                start: None,
                end: None,
            });
        }
        match range.split_once('-') {
            Some((b, e)) => {
                let start = if b.is_empty() {
                    1
                } else {
                    parse_coordinate(b)?
                };
                let end = if e.is_empty() {
                    u32::MAX
                } else {
                    parse_coordinate(e)?
                };
                Some(Region {
                    chr: chr.to_string(),
                    start: Some(start.max(1)),
                    end: Some(end),
                })
            }
            None => {
                let pos = parse_coordinate(range)?;
                let end = if one_coord { pos } else { u32::MAX };
                Some(Region {
                    chr: chr.to_string(),
                    start: Some(pos.max(1)),
                    end: Some(end),
                })
            }
        }
    }

    /// bcftools semantics (`chr:pos` is one position).
    pub fn parse(s: &str) -> Option<Self> {
        Self::parse_with(s, true)
    }

    /// 1-based inclusive bounds, `1..=u32::MAX` for a whole contig.
    pub fn bounds(&self) -> (u32, u32) {
        (self.start.unwrap_or(1), self.end.unwrap_or(u32::MAX))
    }
}

pub fn url_encode_info_value(val: &str) -> String {
    let mut result = String::with_capacity(val.len() + 10);
    for ch in val.chars() {
        match ch {
            ' ' => result.push_str("%20"),
            ';' => result.push_str("%3B"),
            '=' => result.push_str("%3D"),
            '%' => result.push_str("%25"),
            ',' => result.push_str("%2C"),
            '\r' => result.push_str("%0D"),
            '\n' => result.push_str("%0A"),
            '\t' => result.push_str("%09"),
            _ => result.push(ch),
        }
    }
    result
}

pub fn url_decode_info_value(val: &str) -> String {
    let mut result = String::with_capacity(val.len());
    let mut chars = val.chars().peekable();

    while let Some(c) = chars.next() {
        if c == '%' {
            let hex1 = chars.next();
            let hex2 = chars.next();

            if let (Some(h1), Some(h2)) = (hex1, hex2) {
                let hex_str = format!("{}{}", h1, h2);
                if let Ok(byte) = u8::from_str_radix(&hex_str, 16) {
                    result.push(byte as char);
                    continue;
                }
            }

            result.push(c);
        } else {
            result.push(c);
        }
    }

    result
}

pub fn append_cstr(pool: &mut Vec<u8>, s: &str) -> usize {
    let ofs = pool.len();
    pool.extend_from_slice(s.as_bytes());
    pool.push(0);
    ofs
}

pub fn clean_info_values(val: &str) -> String {
    let v: Vec<&str> = val.split(',').filter(|s| *s != ".").collect();

    let v = match v.len() {
        0 => return String::new(),
        1 => {
            if v[0] == "." {
                return String::new();
            }
            v
        }
        _ => {
            let mut v = v;
            while v.last() == Some(&".") {
                v.pop();
            }
            v
        }
    };

    if v.is_empty() || v.iter().all(|s| s == &".") {
        return String::new();
    }

    v.join(",")
}

pub fn read_cstring(pool: &[u8], offset: usize) -> &str {
    if offset >= pool.len() {
        return "";
    }
    let end = pool[offset..]
        .iter()
        .position(|&b| b == 0)
        .map(|p| offset + p)
        .unwrap_or(pool.len());
    std::str::from_utf8(&pool[offset..end]).unwrap_or("")
}

use crate::annotate::structs::bundle::FieldNumber;
use crate::fx::hash64;

#[inline]
pub fn fast_hash64(bytes: &[u8]) -> u64 {
    hash64(bytes)
}

pub fn extract_info_key(line: &str) -> Option<String> {
    if let Some(start) = line.find("ID=") {
        let rest = &line[start + 3..];
        if let Some(end) = rest.find(',') {
            return Some(rest[..end].to_string());
        }
    }
    None
}

pub fn extract_info_number(line: &str) -> Option<FieldNumber> {
    if let Some(start) = line.find("Number=") {
        let rest = &line[start + 7..];
        if let Some(end) = rest.find(',') {
            let num_str = &rest[..end];
            return match num_str {
                "0" => Some(FieldNumber::Zero),
                "1" => Some(FieldNumber::One),
                "." => Some(FieldNumber::Many),
                "A" => Some(FieldNumber::A),
                "R" => Some(FieldNumber::R),
                "G" => Some(FieldNumber::G),
                _ => Some(FieldNumber::Many),
            };
        }
    }
    None
}

pub fn choose_best_number(numbers: &[FieldNumber]) -> FieldNumber {
    use FieldNumber::*;

    let mut has_r = false;
    let mut has_a = false;
    let mut has_many = false;
    let mut has_one = false;

    for n in numbers {
        match n {
            R => has_r = true,
            A => has_a = true,
            Many => has_many = true,
            One => has_one = true,
            _ => {}
        }
    }

    if has_r {
        return R;
    }
    if has_a {
        return A;
    }
    if has_many {
        return Many;
    }
    if has_one {
        return One;
    }

    One
}

pub struct MmapWriter {
    file: std::fs::File,
    map: Option<MmapMut>,
    map_size: usize,
    grow_step: usize,
    offset: usize,
}

impl MmapWriter {
    pub fn create(path: &Path, initial_size: usize) -> std::io::Result<Self> {
        let size = initial_size.max(1);
        let file = OpenOptions::new()
            .create(true)
            .read(true)
            .write(true)
            .truncate(true)
            .open(path)?;
        file.set_len(size as u64)?;
        // SAFETY: the file was just created and sized by this process; no other
        // mapping or writer touches it while the map is alive.
        let map = unsafe { MmapMut::map_mut(&file)? };
        Ok(Self {
            file,
            map: Some(map),
            map_size: size,
            grow_step: size,
            offset: 0,
        })
    }

    pub fn write_all(&mut self, data: &[u8]) -> std::io::Result<()> {
        let start = self.offset;
        let end = start
            .checked_add(data.len())
            .ok_or_else(|| std::io::Error::other("mapped output size overflow"))?;
        self.ensure_capacity(end)?[start..end].copy_from_slice(data);
        self.offset = end;
        Ok(())
    }

    pub fn flush(&mut self) -> std::io::Result<()> {
        self.map
            .as_ref()
            .ok_or_else(|| std::io::Error::other("output is not mapped"))?
            .flush()
    }

    pub fn finish(mut self, flush: bool) -> std::io::Result<()> {
        if flush {
            self.flush()?;
        }
        drop(self.map.take());
        self.file.set_len(self.offset as u64)?;
        Ok(())
    }

    fn ensure_capacity(&mut self, needed: usize) -> std::io::Result<&mut MmapMut> {
        if needed > self.map_size || self.map.is_none() {
            let new_size = needed
                .max(self.map_size)
                .checked_next_multiple_of(self.grow_step)
                .ok_or_else(|| std::io::Error::other("mapped output capacity overflow"))?;
            if let Some(map) = &self.map {
                map.flush()?;
            }
            drop(self.map.take());
            self.file.set_len(new_size as u64)?;
            // SAFETY: the writer owns the file and has unmapped its previous view.
            self.map = Some(unsafe { MmapMut::map_mut(&self.file)? });
            self.map_size = new_size;
        }
        self.map
            .as_mut()
            .ok_or_else(|| std::io::Error::other("output is not mapped"))
    }
}

#[cfg(test)]
#[path = "../tests/unit/util.rs"]
mod tests;

/// Current UTC time in `ctime` layout (`Tue Sep 16 12:00:00 2026`), for
/// `##…Command=…; Date=` header lines.
pub fn now_string() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    let (h, m, s) = (rem / 3600, rem % 3600 / 60, rem % 60);
    // Civil-from-days (Howard Hinnant), proleptic Gregorian calendar.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mo = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if mo <= 2 { y + 1 } else { y };
    const WD: [&str; 7] = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"];
    const MON: [&str; 12] = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    format!(
        "{} {} {:2} {:02}:{:02}:{:02} {}",
        WD[days.rem_euclid(7) as usize],
        MON[(mo - 1) as usize],
        d,
        h,
        m,
        s,
        y
    )
}

/// bcftools `phred_score`: `-4.3429 * ln(prob)`, capped at 99.
pub fn phred_score(prob: f64) -> f64 {
    if prob == 0.0 {
        return 99.0;
    }
    let p = -4.3429 * prob.ln();
    if p > 99.0 { 99.0 } else { p }
}

/// C `%.*e`: mantissa with `prec` decimals and a signed two-digit exponent.
pub fn fmt_e(v: f64, prec: usize) -> String {
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let s = format!("{:.*e}", prec, v);
    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = exp.parse().unwrap_or(0);
    format!("{}e{}{:02}", mant, if e < 0 { '-' } else { '+' }, e.abs())
}

/// Line reader over a plain or gzip/BGZF-compressed text file.
pub fn open_text_maybe_gz(path: &Path) -> anyhow::Result<Box<dyn std::io::BufRead>> {
    use anyhow::Context as _;
    use std::io::Read as _;
    let mut f =
        std::fs::File::open(path).with_context(|| format!("Failed to read {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    let f = std::fs::File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(std::io::BufReader::new(
            flate2::read::MultiGzDecoder::new(f),
        )))
    } else {
        Ok(Box::new(std::io::BufReader::new(f)))
    }
}
