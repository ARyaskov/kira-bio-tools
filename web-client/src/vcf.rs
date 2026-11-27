#[path = "../../src/vcf/alleles.rs"]
pub mod alleles;
#[path = "../../src/vcf/header.rs"]
pub mod header;
#[path = "../../src/vcf/structs/mod.rs"]
pub mod structs;
#[path = "../../src/vcf/text.rs"]
mod text;

pub use structs::VcfRecord;
pub use text::parse_vcf_line;
