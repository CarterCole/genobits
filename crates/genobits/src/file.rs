//! The container: header, compressed blocks (site table, tiles), index, footer. SPEC.md has
//! the byte layout; this is its reference implementation.

use crate::codec::{self, Codec};
use crate::dose;
use crate::ops::Bits;
use crate::sites::SiteTable;
use crate::tile::{self, Dose, Tile};
use crate::{Error, Result, MAGIC, VERSION};

pub const FOOTER_MAGIC: &[u8; 8] = b"GENOBEND";
pub const HEADER_LEN: usize = 16;
pub const FOOTER_LEN: usize = 24;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Layout {
    /// Tile rows are samples: one person's tile is contiguous.
    SampleMajor = 0,
    /// Tile rows are sites: one site's calls across the tile's samples are contiguous.
    SiteMajor = 1,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SampleInfo {
    pub name: String,
    /// 0 unknown, 1 male, 2 female.
    pub sex: u8,
}

impl SampleInfo {
    pub fn new(name: impl Into<String>) -> Self {
        SampleInfo { name: name.into(), sex: 0 }
    }
}

/// Layer kinds.
pub const CALLS: u8 = 0;
pub const IMPUTED: u8 = 1;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layer {
    pub kind: u8,
    pub name: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BlockRef {
    pub offset: u64,
    pub clen: u32,
    pub ulen: u32,
    pub codec: u8,
    pub crc: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TileRef {
    pub layer: u16,
    pub site_tile: u32,
    pub sample_tile: u32,
    pub block: BlockRef,
}

#[derive(Clone, Debug)]
pub struct WriterOptions {
    pub layout: Layout,
    /// Sites per tile; a multiple of 64.
    pub tile_sites: usize,
    /// Samples per tile.
    pub tile_samples: usize,
    pub codec: Codec,
    pub level: i32,
    /// Store the site table in the file (else only its hash: a shared table is kept elsewhere).
    pub embed_sites: bool,
}

impl Default for WriterOptions {
    fn default() -> Self {
        WriterOptions { layout: Layout::SampleMajor, tile_sites: 1 << 16, tile_samples: 1, codec: Codec::Zstd, level: 3, embed_sites: true }
    }
}

/// A compressed block ready to place in a file.
pub struct Packed {
    pub data: Vec<u8>,
    pub ulen: u32,
    pub codec: u8,
    pub crc: u32,
}

pub fn pack(raw: &[u8], codec: Codec, level: i32) -> Packed {
    Packed { data: codec::compress(codec, level, raw), ulen: raw.len() as u32, codec: codec as u8, crc: crc32fast::hash(raw) }
}

pub struct Writer {
    pub opts: WriterOptions,
    pub sites: SiteTable,
    samples: Vec<SampleInfo>,
    layers: Vec<Layer>,
    buf: Vec<u8>,
    site_block: Option<BlockRef>,
    tiles: Vec<TileRef>,
}

impl Writer {
    pub fn new(sites: SiteTable, samples: Vec<SampleInfo>, opts: WriterOptions) -> Result<Writer> {
        if opts.tile_sites == 0 || opts.tile_sites % 64 != 0 || opts.tile_samples == 0 {
            return Err(Error::Unsupported("tile_sites must be a positive multiple of 64, tile_samples positive".into()));
        }
        let mut buf = Vec::with_capacity(1 << 20);
        buf.extend_from_slice(MAGIC);
        buf.push(VERSION);
        buf.extend_from_slice(&[0; 7]);
        let mut w = Writer { opts, sites, samples, layers: Vec::new(), buf, site_block: None, tiles: Vec::new() };
        if w.opts.embed_sites {
            let p = pack(&w.sites.to_bytes(), w.opts.codec, w.opts.level);
            w.site_block = Some(w.place(&p));
        }
        Ok(w)
    }

    /// A writer for a file whose sites are not known yet: tiles are added in site order with
    /// [`Writer::put_tile`] / [`Writer::put_packed`] (built by [`Tile::encode`] from the rows as
    /// they arrive), and the site table is given at the end to [`Writer::finish_with_sites`],
    /// which places it after the tiles. Readers find it through the index, wherever it is.
    pub fn streaming(samples: Vec<SampleInfo>, opts: WriterOptions) -> Result<Writer> {
        let embed = opts.embed_sites;
        let mut w = Writer::new(SiteTable::default(), samples, WriterOptions { embed_sites: false, ..opts })?;
        w.opts.embed_sites = embed;
        w.site_block = None;
        Ok(w)
    }

    /// Finish a [`Writer::streaming`] file with its site table (embedded if the options say so).
    pub fn finish_with_sites(mut self, sites: SiteTable) -> Result<Vec<u8>> {
        let ts = self.opts.tile_sites;
        let n_st = sites.len().div_ceil(ts);
        if let Some(t) = self.tiles.iter().find(|t| t.site_tile as usize >= n_st.max(1)) {
            return Err(Error::Format(format!("tile {} lies past the {} sites given", t.site_tile, sites.len())));
        }
        self.sites = sites;
        if self.opts.embed_sites {
            let p = pack(&self.sites.to_bytes(), self.opts.codec, self.opts.level);
            self.site_block = Some(self.place(&p));
        }
        Ok(self.finish())
    }

    /// Bytes written so far (tiles and, if placed, the site table), before the index.
    pub fn written(&self) -> usize {
        self.buf.len()
    }

    fn place(&mut self, p: &Packed) -> BlockRef {
        let offset = self.buf.len() as u64;
        self.buf.extend_from_slice(&p.data);
        BlockRef { offset, clen: p.data.len() as u32, ulen: p.ulen, codec: p.codec, crc: p.crc }
    }

    pub fn add_layer(&mut self, name: &str, kind: u8) -> u16 {
        self.layers.push(Layer { kind, name: name.into() });
        (self.layers.len() - 1) as u16
    }

    pub fn n_site_tiles(&self) -> usize {
        self.sites.len().div_ceil(self.opts.tile_sites)
    }
    pub fn n_sample_tiles(&self) -> usize {
        self.samples.len().div_ceil(self.opts.tile_samples)
    }

    /// Site range and sample range of a tile.
    pub fn tile_span(&self, st: usize, ss: usize) -> ((usize, usize), (usize, usize)) {
        span(st, ss, self.opts.tile_sites, self.opts.tile_samples, self.sites.len(), self.samples.len())
    }

    /// Build tile (st, ss) of a layer from sample-major opensourcegenome bytes
    /// (`bytes[sample * n_sites + site]`), with optional dosages / probabilities in the same order.
    pub fn build_tile(&self, st: usize, ss: usize, bytes: &[u8], dosage: Option<(&[f32], bool)>, prob: Option<&[f32]>) -> Tile {
        build_tile(&self.sites, self.samples.len(), &self.opts, st, ss, bytes, dosage, prob)
    }

    pub fn put_packed(&mut self, layer: u16, st: usize, ss: usize, p: &Packed) {
        let block = self.place(p);
        self.tiles.push(TileRef { layer, site_tile: st as u32, sample_tile: ss as u32, block });
    }

    pub fn put_tile(&mut self, layer: u16, st: usize, ss: usize, t: &Tile) {
        let p = pack(&t.to_bytes(), self.opts.codec, self.opts.level);
        self.put_packed(layer, st, ss, &p);
    }

    /// Write a whole layer from sample-major bytes, one tile at a time.
    pub fn write_layer(&mut self, layer: u16, bytes: &[u8], dosage: Option<(&[f32], bool)>, prob: Option<&[f32]>) {
        assert_eq!(bytes.len(), self.samples.len() * self.sites.len());
        for ss in 0..self.n_sample_tiles() {
            for st in 0..self.n_site_tiles() {
                let t = self.build_tile(st, ss, bytes, dosage, prob);
                self.put_tile(layer, st, ss, &t);
            }
        }
    }

    pub fn finish(mut self) -> Vec<u8> {
        let idx = self.index_bytes();
        let off = self.buf.len() as u64;
        self.buf.extend_from_slice(&idx);
        self.buf.extend_from_slice(&off.to_le_bytes());
        self.buf.extend_from_slice(&(idx.len() as u32).to_le_bytes());
        self.buf.extend_from_slice(&crc32fast::hash(&idx).to_le_bytes());
        self.buf.extend_from_slice(FOOTER_MAGIC);
        self.buf
    }

    fn index_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        o.push(self.opts.layout as u8);
        o.extend_from_slice(&[0; 3]);
        o.extend_from_slice(&(self.samples.len() as u32).to_le_bytes());
        o.extend_from_slice(&(self.sites.len() as u32).to_le_bytes());
        o.extend_from_slice(&(self.opts.tile_sites as u32).to_le_bytes());
        o.extend_from_slice(&(self.opts.tile_samples as u32).to_le_bytes());
        o.extend_from_slice(&self.sites.hash());
        put_block(&mut o, &self.site_block.unwrap_or(BlockRef { offset: 0, clen: 0, ulen: 0, codec: 0, crc: 0 }));
        for s in &self.samples {
            o.push(s.sex);
            put_str(&mut o, &s.name);
        }
        o.extend_from_slice(&(self.layers.len() as u16).to_le_bytes());
        for l in &self.layers {
            o.push(l.kind);
            put_str(&mut o, &l.name);
        }
        o.extend_from_slice(&(self.tiles.len() as u32).to_le_bytes());
        for t in &self.tiles {
            o.extend_from_slice(&t.layer.to_le_bytes());
            o.extend_from_slice(&t.site_tile.to_le_bytes());
            o.extend_from_slice(&t.sample_tile.to_le_bytes());
            put_block(&mut o, &t.block);
        }
        o
    }
}

fn span(st: usize, ss: usize, ts: usize, tp: usize, n_sites: usize, n_samples: usize) -> ((usize, usize), (usize, usize)) {
    ((st * ts, ((st + 1) * ts).min(n_sites)), (ss * tp, ((ss + 1) * tp).min(n_samples)))
}

#[allow(clippy::too_many_arguments)]
pub fn build_tile(
    sites: &SiteTable,
    n_samples: usize,
    opts: &WriterOptions,
    st: usize,
    ss: usize,
    bytes: &[u8],
    dosage: Option<(&[f32], bool)>,
    prob: Option<&[f32]>,
) -> Tile {
    let n_sites = sites.len();
    let ((s0, s1), (p0, p1)) = span(st, ss, opts.tile_sites, opts.tile_samples, n_sites, n_samples);
    let ab: Vec<u8> = sites.alleles[s0..s1].iter().map(|a| a & 63).collect();
    let site_major = opts.layout == Layout::SiteMajor;
    let (rows, cols) = if site_major { (s1 - s0, p1 - p0) } else { (p1 - p0, s1 - s0) };
    // cell order inside the tile: row-major
    let cell = |r: usize, c: usize| if site_major { (p0 + c) * n_sites + s0 + r } else { (p0 + r) * n_sites + s0 + c };
    let mut m = vec![0u8; rows * cols];
    for r in 0..rows {
        for c in 0..cols {
            m[r * cols + c] = bytes[cell(r, c)];
        }
    }
    let mut t = Tile::encode(&m, rows, cols, &ab, site_major);
    let gather = |v: &[f32]| -> Vec<f32> {
        let mut o = Vec::with_capacity(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                o.push(v[cell(r, c)]);
            }
        }
        o
    };
    if let Some((d, four)) = dosage {
        let g = gather(d);
        t.dose = Some(if four { Dose::Q4(dose::pack4(&g)) } else { Dose::Q8(dose::pack8(&g)) });
    }
    if let Some(p) = prob {
        t.prob = Some(dose::pack_prob(&gather(p)));
    }
    t
}

fn put_str(o: &mut Vec<u8>, s: &str) {
    o.extend_from_slice(&(s.len() as u16).to_le_bytes());
    o.extend_from_slice(s.as_bytes());
}

fn put_block(o: &mut Vec<u8>, b: &BlockRef) {
    o.extend_from_slice(&b.offset.to_le_bytes());
    o.extend_from_slice(&b.clen.to_le_bytes());
    o.extend_from_slice(&b.ulen.to_le_bytes());
    o.push(b.codec);
    o.extend_from_slice(&b.crc.to_le_bytes());
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let s = self.b.get(self.at..self.at + n).ok_or_else(|| Error::Format("index truncated".into()))?;
        self.at += n;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn str(&mut self) -> Result<String> {
        let n = self.u16()? as usize;
        String::from_utf8(self.take(n)?.to_vec()).map_err(|_| Error::Format("name is not UTF-8".into()))
    }
    fn block(&mut self) -> Result<BlockRef> {
        Ok(BlockRef { offset: self.u64()?, clen: self.u32()?, ulen: self.u32()?, codec: self.u8()?, crc: self.u32()? })
    }
}

/// Reads a genobits file held in memory (a `Vec<u8>`, an mmap, a database BLOB).
pub struct Reader<D: AsRef<[u8]>> {
    data: D,
    pub layout: Layout,
    pub n_samples: usize,
    pub n_sites: usize,
    pub tile_sites: usize,
    pub tile_samples: usize,
    pub site_hash: [u8; 16],
    pub samples: Vec<SampleInfo>,
    pub layers: Vec<Layer>,
    pub tiles: Vec<TileRef>,
    sites: Option<SiteTable>,
    lookup: std::collections::HashMap<(u16, u32, u32), usize>,
}

impl<D: AsRef<[u8]>> Reader<D> {
    pub fn new(data: D) -> Result<Self> {
        let b = data.as_ref();
        if b.len() < HEADER_LEN + FOOTER_LEN || &b[..8] != MAGIC {
            return Err(Error::Format("not a genobits file".into()));
        }
        if b[8] != VERSION {
            return Err(Error::Unsupported(format!("genobits version {} (this reader knows {VERSION})", b[8])));
        }
        let f = &b[b.len() - FOOTER_LEN..];
        if &f[16..24] != FOOTER_MAGIC {
            return Err(Error::Format("footer missing: file truncated?".into()));
        }
        let off = u64::from_le_bytes(f[0..8].try_into().unwrap()) as usize;
        let len = u32::from_le_bytes(f[8..12].try_into().unwrap()) as usize;
        let crc = u32::from_le_bytes(f[12..16].try_into().unwrap());
        let idx = b.get(off..off + len).ok_or_else(|| Error::Format("index out of range".into()))?;
        if crc32fast::hash(idx) != crc {
            return Err(Error::Format("index checksum mismatch".into()));
        }
        let mut c = Cursor { b: idx, at: 0 };
        let layout = match c.u8()? {
            0 => Layout::SampleMajor,
            1 => Layout::SiteMajor,
            v => return Err(Error::Unsupported(format!("layout {v}"))),
        };
        c.take(3)?;
        let n_samples = c.u32()? as usize;
        let n_sites = c.u32()? as usize;
        let tile_sites = c.u32()? as usize;
        let tile_samples = c.u32()? as usize;
        if tile_sites == 0 || tile_sites % 64 != 0 || tile_samples == 0 {
            return Err(Error::Format("bad tile size".into()));
        }
        let site_hash: [u8; 16] = c.take(16)?.try_into().unwrap();
        let site_block = c.block()?;
        let mut samples = Vec::with_capacity(n_samples);
        for _ in 0..n_samples {
            let sex = c.u8()?;
            samples.push(SampleInfo { name: c.str()?, sex });
        }
        let n_layers = c.u16()? as usize;
        let mut layers = Vec::with_capacity(n_layers);
        for _ in 0..n_layers {
            let kind = c.u8()?;
            layers.push(Layer { kind, name: c.str()? });
        }
        let n_tiles = c.u32()? as usize;
        let mut tiles = Vec::with_capacity(n_tiles);
        let mut lookup = std::collections::HashMap::with_capacity(n_tiles);
        for k in 0..n_tiles {
            let t = TileRef { layer: c.u16()?, site_tile: c.u32()?, sample_tile: c.u32()?, block: c.block()? };
            lookup.insert((t.layer, t.site_tile, t.sample_tile), k);
            tiles.push(t);
        }
        let mut r = Reader { data, layout, n_samples, n_sites, tile_sites, tile_samples, site_hash, samples, layers, tiles, sites: None, lookup };
        if site_block.clen > 0 {
            let st = SiteTable::from_bytes(&r.block(&site_block)?)?;
            r.attach_sites(st)?;
        }
        Ok(r)
    }

    /// Supply the shared site table a file was written against (checked by hash).
    pub fn attach_sites(&mut self, sites: SiteTable) -> Result<()> {
        if sites.hash() != self.site_hash || sites.len() != self.n_sites {
            return Err(Error::Format("site table does not match the one this file was written against".into()));
        }
        self.sites = Some(sites);
        Ok(())
    }

    pub fn sites(&self) -> Result<&SiteTable> {
        self.sites.as_ref().ok_or_else(|| Error::Format("file has no embedded site table: attach the shared one".into()))
    }

    pub fn layer(&self, name: &str) -> Option<u16> {
        self.layers.iter().position(|l| l.name == name).map(|i| i as u16)
    }

    pub fn sample(&self, name: &str) -> Option<usize> {
        self.samples.iter().position(|s| s.name == name)
    }

    /// Raw bytes of a block, decompressed and checked.
    pub fn block(&self, b: &BlockRef) -> Result<Vec<u8>> {
        let raw = self
            .data
            .as_ref()
            .get(b.offset as usize..b.offset as usize + b.clen as usize)
            .ok_or_else(|| Error::Format("block out of range".into()))?;
        let out = codec::decompress(Codec::from_u8(b.codec)?, raw, b.ulen as usize)?;
        if crc32fast::hash(&out) != b.crc {
            return Err(Error::Format("block checksum mismatch".into()));
        }
        Ok(out)
    }

    pub fn n_site_tiles(&self) -> usize {
        self.n_sites.div_ceil(self.tile_sites)
    }

    pub fn tile_span(&self, st: usize, ss: usize) -> ((usize, usize), (usize, usize)) {
        span(st, ss, self.tile_sites, self.tile_samples, self.n_sites, self.n_samples)
    }

    /// Tile (st, ss) of a layer; `None` when the file has none there (all no-call).
    pub fn tile(&self, layer: u16, st: usize, ss: usize) -> Result<Option<Tile>> {
        let Some(&k) = self.lookup.get(&(layer, st as u32, ss as u32)) else { return Ok(None) };
        let t = Tile::from_bytes(&self.block(&self.tiles[k].block)?)?;
        let ((s0, s1), (p0, p1)) = self.tile_span(st, ss);
        let want = if self.layout == Layout::SiteMajor { (s1 - s0, p1 - p0) } else { (p1 - p0, s1 - s0) };
        if (t.rows, t.cols) != want {
            return Err(Error::Format(format!("tile ({st}, {ss}) is {}x{}, expected {}x{}", t.rows, t.cols, want.0, want.1)));
        }
        Ok(Some(t))
    }

    fn ab(&self, s0: usize, s1: usize) -> Result<Vec<u8>> {
        Ok(self.sites()?.alleles[s0..s1].iter().map(|a| a & 63).collect())
    }

    /// One person's opensourcegenome bytes at sites `s0..s1` of a layer.
    pub fn sample_bytes_range(&self, layer: u16, sample: usize, s0: usize, s1: usize) -> Result<Vec<u8>> {
        let mut out = vec![0u8; s1 - s0];
        let ss = sample / self.tile_samples;
        for st in s0 / self.tile_sites..s1.div_ceil(self.tile_sites) {
            let Some(t) = self.tile(layer, st, ss)? else { continue };
            let ((a0, a1), (p0, _)) = self.tile_span(st, ss);
            let m = t.decode(&self.ab(a0, a1)?, self.layout == Layout::SiteMajor);
            let (lo, hi) = (s0.max(a0), s1.min(a1));
            for s in lo..hi {
                out[s - s0] = match self.layout {
                    Layout::SampleMajor => m[(sample - p0) * t.cols + (s - a0)],
                    Layout::SiteMajor => m[(s - a0) * t.cols + (sample - p0)],
                };
            }
        }
        Ok(out)
    }

    pub fn sample_bytes(&self, layer: u16, sample: usize) -> Result<Vec<u8>> {
        self.sample_bytes_range(layer, sample, 0, self.n_sites)
    }

    /// Every person's bytes at sites `s0..s1`: `out[sample][site - s0]`, decoding only the
    /// tiles that cover the range.
    pub fn range_bytes(&self, layer: u16, s0: usize, s1: usize) -> Result<Vec<Vec<u8>>> {
        let mut out = vec![vec![0u8; s1 - s0]; self.n_samples];
        let n_ss = self.n_samples.div_ceil(self.tile_samples);
        for ss in 0..n_ss {
            for st in s0 / self.tile_sites..s1.div_ceil(self.tile_sites) {
                let Some(t) = self.tile(layer, st, ss)? else { continue };
                let ((a0, a1), (p0, p1)) = self.tile_span(st, ss);
                let m = t.decode(&self.ab(a0, a1)?, self.layout == Layout::SiteMajor);
                for p in p0..p1 {
                    for s in s0.max(a0)..s1.min(a1) {
                        out[p][s - s0] = match self.layout {
                            Layout::SampleMajor => m[(p - p0) * t.cols + (s - a0)],
                            Layout::SiteMajor => m[(s - a0) * t.cols + (p - p0)],
                        };
                    }
                }
            }
        }
        Ok(out)
    }

    /// Sites of a region (chrom code, `start <= pos < end`) and every person's bytes there.
    pub fn region(&self, layer: u16, chrom: u8, start: u32, end: u32) -> Result<(Vec<u32>, Vec<Vec<u8>>)> {
        let idx = self.sites()?.region(chrom, start, end);
        let (Some(&lo), Some(&hi)) = (idx.iter().min(), idx.iter().max()) else { return Ok((idx, vec![Vec::new(); self.n_samples])) };
        let block = self.range_bytes(layer, lo as usize, hi as usize + 1)?;
        let rows = block.into_iter().map(|row| idx.iter().map(|&i| row[(i - lo) as usize]).collect()).collect();
        Ok((idx, rows))
    }

    /// One person's planes for word operations. Sample-major tiles are copied word for word;
    /// site-major tiles are decoded and re-encoded.
    pub fn sample_bits(&self, layer: u16, sample: usize) -> Result<Bits> {
        if self.layout == Layout::SiteMajor || self.tile_sites % 64 != 0 {
            return Ok(Bits::from_bytes(&self.sample_bytes(layer, sample)?, self.sites()?));
        }
        let mut b = Bits::empty(self.n_sites);
        let ss = sample / self.tile_samples;
        for st in 0..self.n_site_tiles() {
            let Some(t) = self.tile(layer, st, ss)? else { continue };
            let ((a0, _), (p0, _)) = self.tile_span(st, ss);
            b.fill_from_tile_row(&t, sample - p0, a0);
        }
        Ok(b)
    }

    /// Every person's planes, decoding each tile once (site-major tiles by 64 x 64 bit
    /// transposes).
    pub fn all_bits(&self, layer: u16) -> Result<Vec<Bits>> {
        if self.layout == Layout::SiteMajor {
            let mut out: Vec<Bits> = (0..self.n_samples).map(|_| Bits::empty(self.n_sites)).collect();
            for ss in 0..self.n_samples.div_ceil(self.tile_samples) {
                for st in 0..self.n_site_tiles() {
                    let Some(t) = self.tile(layer, st, ss)? else { continue };
                    let ((a0, _), (p0, _)) = self.tile_span(st, ss);
                    transpose_into(&t, a0, p0, &mut out);
                }
            }
            return Ok(out);
        }
        let mut out: Vec<Bits> = (0..self.n_samples).map(|_| Bits::empty(self.n_sites)).collect();
        for ss in 0..self.n_samples.div_ceil(self.tile_samples) {
            for st in 0..self.n_site_tiles() {
                let Some(t) = self.tile(layer, st, ss)? else { continue };
                let ((a0, _), (p0, p1)) = self.tile_span(st, ss);
                for p in p0..p1 {
                    out[p].fill_from_tile_row(&t, p - p0, a0);
                }
            }
        }
        Ok(out)
    }

    /// One person's dosages (NaN where none) and probabilities (if stored) in an imputed layer.
    pub fn sample_dosage(&self, layer: u16, sample: usize) -> Result<(Vec<f32>, Option<Vec<f32>>)> {
        let mut d = vec![f32::NAN; self.n_sites];
        let mut p: Option<Vec<f32>> = None;
        let ss = sample / self.tile_samples;
        for st in 0..self.n_site_tiles() {
            let Some(t) = self.tile(layer, st, ss)? else { continue };
            let ((a0, a1), (p0, _)) = self.tile_span(st, ss);
            let cell = |s: usize| match self.layout {
                Layout::SampleMajor => (sample - p0) * t.cols + (s - a0),
                Layout::SiteMajor => (s - a0) * t.cols + (sample - p0),
            };
            if let Some(dz) = &t.dose {
                for s in a0..a1 {
                    let i = cell(s);
                    d[s] = match dz {
                        Dose::Q8(v) => dose::dq8(v[i]),
                        Dose::Q4(v) => dose::dq4((v[i / 2] >> (4 * (i % 2))) & 15),
                    };
                }
            }
            if let Some(pr) = &t.prob {
                let pv = p.get_or_insert_with(|| vec![f32::NAN; self.n_sites]);
                for s in a0..a1 {
                    pv[s] = pr[cell(s)] as f32 / 255.0;
                }
            }
        }
        Ok((d, p))
    }
}

/// Scatter a site-major tile (rows = sites from `a0`, cols = samples from `p0`) into people.
fn transpose_into(t: &Tile, a0: usize, p0: usize, out: &mut [Bits]) {
    let wpr = t.wpr();
    let plane = |p: usize| t.planes[p].as_deref();
    let (h1, h2, miss) = (plane(tile::H1), plane(tile::H2), plane(tile::MISS));
    let mut blk = [[0u64; 64]; 3];
    for sb in 0..t.rows.div_ceil(64) {
        let r0 = sb * 64;
        let nr = (t.rows - r0).min(64);
        let site_valid = if nr == 64 { !0u64 } else { (1u64 << nr) - 1 };
        for pb in 0..wpr {
            for (k, pl) in [h1, h2, miss].into_iter().enumerate() {
                for i in 0..64 {
                    blk[k][i] = match pl {
                        Some(v) if i < nr => v[(r0 + i) * wpr + pb],
                        _ => 0,
                    };
                }
                crate::ops::transpose64(&mut blk[k]);
            }
            let w = (a0 + r0) / 64;
            for j in 0..64 {
                let c = pb * 64 + j;
                if c >= t.cols {
                    break;
                }
                let b = &mut out[p0 + c];
                b.alt1[w] = blk[0][j] | blk[1][j];
                b.alt2[w] = blk[0][j] & blk[1][j];
                b.called[w] = !blk[2][j] & site_valid;
            }
        }
    }
}

/// Tile helper re-exported for callers that build tiles themselves.
pub use tile::words;
