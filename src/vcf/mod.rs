pub mod alleles;
pub mod canon;
mod fetch;
pub mod header;
mod mmap;
mod parser;
mod reader;
pub mod simd;
pub mod sink;
pub(crate) mod span;
pub mod structs;
mod text;
mod unified_reader;
pub mod variant_type;

pub use canon::{RecordCanon, canonical_float, canonical_floats};
pub use fetch::{LineFetcher, fetch_line};
pub use header::{ContigDict, FieldNumber, FieldType, HeaderInfo};
pub use mmap::MmapVcfParser;
pub use parser::{InfoParser, VcfParser, extract_contig_id, parse_vcf_full_line};
pub use reader::VcfReader;
pub use sink::VcfSink;
pub use structs::{Result, VcfError, VcfFields, VcfParsedRecord, VcfRecord, VcfRecordRef};
pub use text::{parse_vcf_line, parse_vcf_record};
pub use unified_reader::UnifiedVcfReader;

use crate::bgzf::BgzfError;

impl From<BgzfError> for VcfError {
    fn from(error: BgzfError) -> Self {
        match error {
            BgzfError::Io(e) => VcfError::Io(e),
            _ => VcfError::InvalidFormat,
        }
    }
}
