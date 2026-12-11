//! Block compression: 0 none, 1 zlib (RFC 1950, what Python's `zlib` reads), 2 zstd.

use crate::{Error, Result};
use std::io::{Read, Write};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Codec {
    None = 0,
    Zlib = 1,
    Zstd = 2,
}

impl Codec {
    pub fn from_u8(v: u8) -> Result<Codec> {
        match v {
            0 => Ok(Codec::None),
            1 => Ok(Codec::Zlib),
            2 => Ok(Codec::Zstd),
            _ => Err(Error::Unsupported(format!("codec {v}"))),
        }
    }
}

pub fn compress(codec: Codec, level: i32, data: &[u8]) -> Vec<u8> {
    match codec {
        Codec::None => data.to_vec(),
        Codec::Zlib => {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::new(level.clamp(0, 9) as u32));
            e.write_all(data).unwrap();
            e.finish().unwrap()
        }
        #[cfg(feature = "zstd")]
        Codec::Zstd => zstd::bulk::compress(data, level).expect("zstd"),
        #[cfg(not(feature = "zstd"))]
        Codec::Zstd => panic!("built without zstd"),
    }
}

pub fn decompress(codec: Codec, data: &[u8], ulen: usize) -> Result<Vec<u8>> {
    let out = match codec {
        Codec::None => data.to_vec(),
        Codec::Zlib => {
            let mut out = Vec::with_capacity(ulen);
            flate2::read::ZlibDecoder::new(data).read_to_end(&mut out)?;
            out
        }
        #[cfg(feature = "zstd")]
        Codec::Zstd => zstd::bulk::decompress(data, ulen)?,
        #[cfg(not(feature = "zstd"))]
        Codec::Zstd => return Err(Error::Unsupported("built without zstd".into())),
    };
    if out.len() != ulen {
        return Err(Error::Format(format!("block is {} bytes, index says {ulen}", out.len())));
    }
    Ok(out)
}
