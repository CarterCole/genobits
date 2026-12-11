//! genobits: genotypes as packed bit-planes.
//!
//! A person's calls at n sites become two 1-bit planes (H1, H2: the two haplotypes when
//! phased, "carries B" and "two B" when not), so comparing people is AND/XOR/popcount over
//! 64-bit words. Side planes (missing, phased, hemizygous, imputed) are stored only where a tile needs
//! them, and anything the planes cannot say is kept byte for byte in a sparse exception list,
//! so opensourcegenome's one-byte form round-trips exactly. See `SPEC.md`.

pub mod codec;
pub mod dose;
pub mod file;
pub mod ops;
pub mod osg;
pub mod sites;
pub mod synth;
pub mod tile;

pub use file::{Layout, Reader, SampleInfo, Writer, WriterOptions};
pub use ops::Bits;
pub use sites::SiteTable;
pub use tile::Tile;

/// Format version written in byte 8 of every file.
pub const VERSION: u8 = 1;
pub const MAGIC: &[u8; 8] = b"GENOBITS";

#[derive(Debug)]
pub enum Error {
    Io(std::io::Error),
    Format(String),
    Unsupported(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Io(e) => write!(f, "io: {e}"),
            Error::Format(s) => write!(f, "bad genobits data: {s}"),
            Error::Unsupported(s) => write!(f, "unsupported: {s}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
