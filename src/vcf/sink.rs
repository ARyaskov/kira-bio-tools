//! Output sink shared by every VCF-writing command: plain VCF, BGZF VCF or
//! BCF, to a file or to standard output. `finish` finalizes the stream; a
//! sink dropped early still flushes what it has (BGZF finalizes on Drop) but
//! only `finish` reports errors. Text records pass through [`RecordCanon`],
//! so floats print as bcftools prints them; BCF records are re-rendered by
//! the decoder anyway.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use flate2::Compression;

pub use crate::annotate::postproc::{OutputKind, parse_output_type};
use crate::bcf::{BcfWriter, SiteRecord};
use crate::bgzf::{BgzfWriter, FILE_BUFFER_SIZE, STREAM_BUFFER_SIZE};
use crate::vcf::canon::RecordCanon;

enum Out {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Bgzf(BgzfWriter),
    Bcf(BcfWriter),
}

pub struct VcfSink {
    out: Out,
    canon: Option<RecordCanon>,
    /// Bytes of an unterminated line received through `Write`.
    partial: Vec<u8>,
}

fn is_stdout(path: Option<&Path>) -> bool {
    path.is_none_or(|p| p == Path::new("-"))
}

impl VcfSink {
    /// Open a sink. `path == None` or `-` means standard output. `headers` is
    /// needed for BCF (its dictionary is built from the header) and for the
    /// Float tags a text sink re-renders.
    pub fn open(path: Option<&Path>, kind: OutputKind, headers: &[String]) -> Result<Self> {
        Self::open_with_level(path, kind, None, headers)
    }

    /// Like [`Self::open`] with an explicit compression level overriding the one
    /// embedded in `kind` (`-l`).
    pub fn open_with_level(
        path: Option<&Path>,
        kind: OutputKind,
        level: Option<u32>,
        headers: &[String],
    ) -> Result<Self> {
        let streaming = is_stdout(path);
        let raw: Box<dyn Write + Send> = if streaming {
            Box::new(io::stdout())
        } else {
            let p = path.unwrap();
            Box::new(File::create(p).with_context(|| format!("create {}", p.display()))?)
        };
        let out = match kind {
            OutputKind::Vcf => Out::Plain(BufWriter::with_capacity(1 << 20, raw)),
            OutputKind::VcfGz(l) => {
                let lvl = level.unwrap_or(l).min(9);
                let buf = if streaming {
                    STREAM_BUFFER_SIZE
                } else {
                    FILE_BUFFER_SIZE
                };
                Out::Bgzf(BgzfWriter::from_writer_buffered(
                    raw,
                    Compression::new(lvl),
                    buf,
                )?)
            }
            OutputKind::Bcf(l) => {
                let lvl = level.unwrap_or(l).min(9);
                Out::Bcf(BcfWriter::from_writer(
                    raw,
                    lvl > 0,
                    lvl,
                    headers,
                    streaming,
                )?)
            }
        };
        let canon = if matches!(out, Out::Bcf(_)) {
            None
        } else {
            Some(RecordCanon::from_headers(headers))
        };
        Ok(Self {
            out,
            canon,
            partial: Vec::new(),
        })
    }

    pub fn is_bcf(&self) -> bool {
        matches!(self.out, Out::Bcf(_))
    }

    /// The BCF writer's dictionary, for raw passthrough checks.
    pub fn bcf_dict(&self) -> Option<&crate::bcf::BcfHeaderDict> {
        match &self.out {
            Out::Bcf(writer) => Some(&writer.dict),
            _ => None,
        }
    }

    /// Copy an encoded BCF record verbatim (BCF sinks only).
    pub fn write_raw_bcf(&mut self, shared: &[u8], indiv: &[u8]) -> Result<()> {
        match &mut self.out {
            Out::Bcf(writer) => writer.write_raw(shared, indiv),
            _ => anyhow::bail!("raw BCF records can only be written to a BCF sink"),
        }
    }

    /// Write header lines (no-op for BCF, whose header was written at open).
    pub fn write_header(&mut self, headers: &[String]) -> Result<()> {
        if self.is_bcf() {
            return Ok(());
        }
        let pass = headers
            .iter()
            .find(|h| h.starts_with("##FILTER=<ID=PASS,"))
            .map(String::as_str)
            .unwrap_or("##FILTER=<ID=PASS,Description=\"All filters passed\">");
        let mut emitted_pass = false;
        for h in headers {
            if h.starts_with("##FILTER=<ID=PASS,") {
                continue;
            }
            self.write_line(h)?;
            if h.starts_with("##fileformat=") && !emitted_pass {
                self.write_line(pass)?;
                emitted_pass = true;
            }
        }
        Ok(())
    }

    /// Write one line (without trailing newline).
    pub fn write_line(&mut self, line: &str) -> Result<()> {
        self.put_line(line, true).map_err(Into::into)
    }

    fn put_line(&mut self, line: &str, newline: bool) -> io::Result<()> {
        match &mut self.out {
            Out::Bcf(writer) => {
                if !line.is_empty() && line.as_bytes()[0] != b'#' {
                    writer.write_vcf_line(line).map_err(io::Error::other)?;
                }
                Ok(())
            }
            out => {
                let canon = self.canon.as_mut().and_then(|c| c.canon_line(line));
                let bytes = canon.as_deref().unwrap_or(line).as_bytes();
                let w: &mut dyn Write = match out {
                    Out::Plain(w) => w,
                    Out::Bgzf(w) => w,
                    Out::Bcf(_) => unreachable!(),
                };
                w.write_all(bytes)?;
                if newline {
                    w.write_all(b"\n")?;
                }
                Ok(())
            }
        }
    }

    fn put_bytes_line(&mut self, bytes: &[u8], newline: bool) -> io::Result<()> {
        let s = std::str::from_utf8(bytes)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF-8 VCF line"))?;
        let s = s.trim_end_matches(['\r', '\n']);
        if self.is_bcf() && s.is_empty() {
            return Ok(());
        }
        self.put_line(s, newline)
    }

    pub fn finish(mut self) -> Result<()> {
        if !self.partial.is_empty() {
            let partial = std::mem::take(&mut self.partial);
            self.put_bytes_line(&partial, false)?;
        }
        match self.out {
            Out::Plain(mut w) => w.flush().context("flush output"),
            Out::Bgzf(w) => w.finish().context("finalize BGZF output"),
            Out::Bcf(writer) => writer.finish(),
        }
    }
}

impl Write for VcfSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut rest = buf;
        while let Some(nl) = memchr::memchr(b'\n', rest) {
            let (head, tail) = rest.split_at(nl + 1);
            if self.partial.is_empty() {
                self.put_bytes_line(head, true)?;
            } else {
                let mut v = std::mem::take(&mut self.partial);
                v.extend_from_slice(head);
                self.put_bytes_line(&v, true)?;
            }
            rest = tail;
        }
        self.partial.extend_from_slice(rest);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.out {
            Out::Plain(w) => w.flush(),
            Out::Bgzf(w) => w.flush(),
            Out::Bcf(_) => Ok(()),
        }
    }
}

pub struct StreamingVcfSink {
    path: Option<PathBuf>,
    kind: OutputKind,
    headers: Vec<String>,
    partial: Vec<u8>,
    inner: Option<VcfSink>,
}

impl StreamingVcfSink {
    pub fn new(path: Option<&Path>, kind: OutputKind) -> Self {
        Self {
            path: path.map(Path::to_path_buf),
            kind,
            headers: Vec::new(),
            partial: Vec::new(),
            inner: None,
        }
    }

    pub fn is_bcf(&self) -> bool {
        matches!(self.kind, OutputKind::Bcf(_))
    }

    fn site_output(&mut self) -> Result<&mut Out> {
        let inner = self.inner.as_mut().context("site precedes #CHROM")?;
        anyhow::ensure!(inner.partial.is_empty(), "site follows a partial VCF line");
        Ok(&mut inner.out)
    }

    pub fn write_site(&mut self, chrom: &str, site: &SiteRecord) -> Result<()> {
        match self.site_output()? {
            Out::Bcf(writer) => writer.write_site(chrom, site),
            _ => anyhow::bail!("typed BCF sites require a BCF sink"),
        }
    }

    pub fn write_rendered_site(&mut self, bytes: &[u8]) -> Result<()> {
        anyhow::ensure!(bytes.ends_with(b"\n"), "unterminated VCF site");
        match self.site_output()? {
            Out::Plain(writer) => writer.write_all(bytes)?,
            Out::Bgzf(writer) => writer.write_all(bytes)?,
            Out::Bcf(_) => anyhow::bail!("rendered VCF sites require a text sink"),
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        if !self.partial.is_empty() {
            self.write_all(b"\n")?;
        }
        self.inner
            .ok_or_else(|| anyhow::anyhow!("VCF output has no #CHROM header"))?
            .finish()
    }
}

impl Write for StreamingVcfSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if let Some(inner) = self.inner.as_mut() {
            return inner.write(buf);
        }
        let mut rest = buf;
        while let Some(nl) = memchr::memchr(b'\n', rest) {
            self.partial.extend_from_slice(&rest[..nl]);
            let line = std::str::from_utf8(&self.partial)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?
                .trim_end_matches('\r');
            if !line.starts_with('#') {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "VCF record precedes #CHROM",
                ));
            }
            let ready = line.starts_with("#CHROM\t");
            self.headers.push(line.to_string());
            self.partial.clear();
            rest = &rest[nl + 1..];
            if ready {
                let mut inner = VcfSink::open(self.path.as_deref(), self.kind, &self.headers)
                    .map_err(io::Error::other)?;
                inner
                    .write_header(&self.headers)
                    .map_err(io::Error::other)?;
                inner.write_all(rest)?;
                self.headers.clear();
                self.inner = Some(inner);
                return Ok(buf.len());
            }
        }
        self.partial.extend_from_slice(rest);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        match self.inner.as_mut() {
            Some(inner) => inner.flush(),
            None => Ok(()),
        }
    }
}

pub fn write_output_index(path: Option<&Path>, format: &str) -> Result<()> {
    let path = path
        .filter(|p| *p != Path::new("-"))
        .ok_or_else(|| anyhow::anyhow!("--write-index requires an output file"))?;
    let kind = match format {
        "csi" => crate::csi::IndexKind::Csi,
        "tbi" => crate::csi::IndexKind::Tbi,
        _ => anyhow::bail!("index format must be csi or tbi"),
    };
    let output = PathBuf::from(format!("{}.{}", path.display(), format));
    crate::csi::build_index(path, &output, kind, None)?;
    Ok(())
}

#[cfg(test)]
#[path = "../../tests/unit/vcf_sink.rs"]
mod tests;
