#[path = "../../src/call/consensus.rs"]
mod consensus;
#[path = "../../src/call/gvcf.rs"]
mod gvcf;
#[path = "../../src/call/math.rs"]
pub mod math;
#[path = "../../src/call/mcall.rs"]
pub mod mcall;
#[path = "../../src/call/pedigree.rs"]
pub mod pedigree;
#[path = "../../src/call/stream.rs"]
pub mod stream;

pub use mcall::{Caller, CallerOpts};
