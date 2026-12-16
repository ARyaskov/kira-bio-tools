//! BCF 2.2 binary I/O. Supports -O u (uncompressed BCF) and -O b (BGZF-BCF).

pub mod header;
pub mod reader;
pub mod record;
mod site;
pub mod typed;
pub mod writer;

pub use header::{BcfHeaderDict, HdrField, parse_header_to_dict};
pub use reader::{BcfInput, BcfReader};
pub use site::{SiteRecord, SiteValue};
pub use writer::BcfWriter;

pub const BCF_MAGIC: &[u8] = b"BCF\x02\x02";
