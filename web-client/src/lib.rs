#![cfg(any(target_arch = "wasm32", test))]

#[cfg(target_arch = "wasm32")]
use sha2::{Digest, Sha256};
use std::io::{Cursor, Write};

#[path = "../../src/util/caller_math.rs"]
#[allow(dead_code)]
mod caller_math;
#[path = "../../src/util/genomic_key.rs"]
#[allow(dead_code)]
mod genomic_key;
mod util {
    pub use crate::caller_math::{erfc, fmt_g};
    pub use crate::genomic_key::{ChrId, GenomicKey};
}
#[path = "../../src/bam/fisher.rs"]
mod fisher;
mod bam {
    pub(crate) use crate::fisher;
}
#[allow(dead_code)]
mod call;
#[path = "../../src/fx.rs"]
#[allow(dead_code)]
mod fx;
#[allow(dead_code, unused_imports)]
mod vcf;

use call::stream::{CallConfig, CallMode, CallSink};

#[cfg(target_arch = "wasm32")]
const CHUNK_LIMIT: usize = 1024 * 1024;
#[cfg(target_arch = "wasm32")]
const VCF_LIMIT: usize = 4 * 1024 * 1024;
#[cfg(target_arch = "wasm32")]
static mut INPUT: [u8; CHUNK_LIMIT] = [0; CHUNK_LIMIT];
#[cfg(target_arch = "wasm32")]
static mut OUTPUT: [u8; 32] = [0; 32];
#[cfg(target_arch = "wasm32")]
static mut VCF: [u8; VCF_LIMIT] = [0; VCF_LIMIT];
#[cfg(target_arch = "wasm32")]
static mut VCF_LENGTH: usize = 0;

#[cfg(target_arch = "wasm32")]
#[unsafe(no_mangle)]
pub extern "C" fn input_ptr() -> *mut u8 {
    (&raw mut INPUT).cast()
}

#[cfg(target_arch = "wasm32")]
#[unsafe(no_mangle)]
pub extern "C" fn input_limit() -> usize {
    CHUNK_LIMIT
}

#[cfg(target_arch = "wasm32")]
#[unsafe(no_mangle)]
pub extern "C" fn sha256(length: usize) -> *const u8 {
    if length > CHUNK_LIMIT {
        return std::ptr::null();
    }
    let bytes = unsafe { std::slice::from_raw_parts(input_ptr(), length) };
    let digest: [u8; 32] = Sha256::digest(bytes).into();
    unsafe { (&raw mut OUTPUT).write(digest) };
    (&raw const OUTPUT).cast()
}

fn call_vcf(
    input: &[u8],
    output: &mut [u8],
    flags: u8,
    theta: f64,
    ploidy: u8,
) -> anyhow::Result<usize> {
    anyhow::ensure!(
        flags & !0x1f == 0 && theta.is_finite(),
        "invalid SOLID call options"
    );
    let mut cfg = CallConfig {
        mode: if flags & 1 == 0 {
            CallMode::Multiallelic
        } else {
            CallMode::Consensus
        },
        variants_only: flags & 2 != 0,
        emit_gq: flags & 4 != 0,
        emit_gp: flags & 8 != 0,
        hide_pl: flags & 16 != 0,
        theta,
        ploidy,
        ..CallConfig::default()
    };
    let mut input = input;
    while let Some(rest) = input.strip_prefix(b"KIRA_PLOIDY\t") {
        let Some(end) = rest.iter().position(|&b| b == b'\n') else {
            anyhow::bail!("truncated SOLID ploidy interval");
        };
        let mut fields = std::str::from_utf8(&rest[..end])?.split('\t');
        let mut next = || {
            fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("missing ploidy field"))
        };
        let beg = next()?.parse()?;
        let end_pos = next()?.parse()?;
        let value = next()?.parse()?;
        anyhow::ensure!(
            beg > 0 && beg <= end_pos && value <= 2 && fields.next().is_none(),
            "invalid SOLID ploidy interval"
        );
        cfg.ploidy_regions.push(call::pedigree::PloidyRegion {
            chrom: "*".into(),
            beg,
            end: end_pos,
            sex: "*".into(),
            ploidy: value,
        });
        input = &rest[end + 1..];
    }
    let mut sink = CallSink::new(Cursor::new(output), cfg)?;
    sink.write_all(input)?;
    Ok(sink.finish()?.position() as usize)
}

#[cfg(target_arch = "wasm32")]
#[unsafe(no_mangle)]
pub extern "C" fn call_window(length: usize, flags: u8, theta: f64, ploidy: u8) -> *const u8 {
    unsafe { (&raw mut VCF_LENGTH).write(0) };
    if length == 0 || length > CHUNK_LIMIT {
        return std::ptr::null();
    }
    let input = unsafe { std::slice::from_raw_parts(input_ptr(), length) };
    let output = unsafe { &mut *(&raw mut VCF) };
    match call_vcf(input, output, flags, theta, ploidy) {
        Ok(length) => {
            unsafe { (&raw mut VCF_LENGTH).write(length) };
            (&raw const VCF).cast()
        }
        Err(_) => std::ptr::null(),
    }
}

#[cfg(target_arch = "wasm32")]
#[unsafe(no_mangle)]
pub extern "C" fn call_output_len() -> usize {
    unsafe { (&raw const VCF_LENGTH).read() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orders_solid_call_options_and_bounds_the_output() {
        let input = concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled likelihoods\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
            "chr1\t100\t.\tA\tG\t.\t.\tDP=30\tGT:PL\t0/0:255,255,0\n",
        );
        let mut output = [0; 4096];
        let size = call_vcf(input.as_bytes(), &mut output, 0b0110, 0.0011, 2).unwrap();
        let called = std::str::from_utf8(&output[..size]).unwrap();
        assert!(called.contains("##FORMAT=<ID=GQ,"));
        let site = called.lines().find(|line| !line.starts_with('#')).unwrap();
        assert!(site.ends_with("1/1:255,255,0:127"), "{site}");
        assert!(call_vcf(input.as_bytes(), &mut output[..1], 0, 0.0011, 2).is_err());
        let size = call_vcf(input.as_bytes(), &mut output, 0b10110, 0.0011, 2).unwrap();
        let hidden = std::str::from_utf8(&output[..size]).unwrap();
        assert!(!hidden.contains("##FORMAT=<ID=PL,"));
        assert!(
            hidden.lines().last().unwrap().ends_with("GT:GQ\t1/1:127"),
            "{hidden}"
        );
        let regional = format!("KIRA_PLOIDY\t100\t100\t1\nKIRA_PLOIDY\t1\t1000\t2\n{input}");
        let size = call_vcf(regional.as_bytes(), &mut output, 2, 0.0011, 2).unwrap();
        let result = std::str::from_utf8(&output[..size]).unwrap();
        assert!(!result.contains("KIRA_PLOIDY"));
        assert!(
            result.lines().last().unwrap().ends_with("GT:PL\t1:255,0"),
            "{result}"
        );
        assert!(call_vcf(b"KIRA_PLOIDY\t200\t100\t2\n", &mut output, 2, 0.0011, 2).is_err());
        assert!(call_vcf(input.as_bytes(), &mut output, 32, 0.0011, 2).is_err());
        assert!(call_vcf(input.as_bytes(), &mut output, 0, f64::NAN, 2).is_err());
    }
}
