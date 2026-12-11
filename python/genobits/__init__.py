"""genobits: genotypes as packed bit-planes. Pure Python reader and writer; needs only numpy.

This module reads and writes the files the Rust crate does (SPEC.md is the contract), and
runs the same word operations (IBS, KING kinship, Mendel errors, dosage sums) with
`numpy.bitwise_count`.

Cells are opensourcegenome genotype bytes (bit 7 imputed, bit 6 phased, bits 3-5 allele 1,
bits 0-2 allele 2; allele codes 1 A, 2 C, 3 G, 4 T, 5 D, 6 I, 7 other; 0 = no call). Any byte
at any site round-trips exactly.

Codecs: zlib always; zstd through the standard library's `compression.zstd` (Python 3.14+)
or the `zstandard` package when either is importable.
"""

from __future__ import annotations

import hashlib
import struct
import zlib
from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "MAGIC", "VERSION", "SAMPLE_MAJOR", "SITE_MAJOR", "CALLS", "IMPUTED_LAYER",
    "SiteTable", "Tile", "Layer", "Sample", "Reader", "write",
    "Bits", "ibs", "ibs0_sites", "king", "mendel", "ibs_all_pairs", "dosage_sum", "autosomal_mask",
    "encode_osg", "chrom_code", "chrom_name",
]

MAGIC = b"GENOBITS"
FOOTER_MAGIC = b"GENOBEND"
VERSION = 1
SAMPLE_MAJOR, SITE_MAJOR = 0, 1
CALLS, IMPUTED_LAYER = 0, 1
CODEC_NONE, CODEC_ZLIB, CODEC_ZSTD = 0, 1, 2
CODECS = {"none": CODEC_NONE, "zlib": CODEC_ZLIB, "zstd": CODEC_ZSTD}

# bit-planes. H1/H2: phased, haplotype 1/2 carries B; unphased, carries >= 1 B / 2 B.
H1, H2, MISS, PHASED, HEMI, IMPUTED = range(6)
N_PLANES = 6
FLAG_PAIR = 1  # tile flag: H1/H2 stored interleaved as 2-bit codes
DOSE8, DOSE4, PROB8 = 1 << 8, 1 << 9, 1 << 10
_EXC = 0x80

OSG_PHASED, OSG_IMPUTED = 0x40, 0x80
_CODES = {"A": 1, "C": 2, "G": 3, "T": 4, "D": 5, "I": 6}

CHROM_X, CHROM_Y, CHROM_XY, CHROM_MT = 23, 24, 25, 26


def chrom_code(name: str) -> int:
    n = name[3:] if name.startswith("chr") else name
    special = {"X": CHROM_X, "Y": CHROM_Y, "XY": CHROM_XY, "PAR": CHROM_XY, "MT": CHROM_MT, "M": CHROM_MT}
    if n.upper() in special:
        return special[n.upper()]
    return int(n) if n.isdigit() and 1 <= int(n) <= 22 else 0


def chrom_name(code: int) -> str:
    return {CHROM_X: "X", CHROM_Y: "Y", CHROM_XY: "XY", CHROM_MT: "MT"}.get(code, str(code) if 1 <= code <= 22 else "?")


def encode_osg(alleles, phased: bool = False, imputed: bool = False) -> int:
    """opensourcegenome's `store.encode`: a byte from allele letters or codes."""
    codes = [a if isinstance(a, int) else _CODES.get(a, 7) for a in alleles]
    imp = OSG_IMPUTED if imputed else 0
    if not codes:
        return 0
    if len(codes) == 1:
        return (codes[0] << 3) | imp
    a, b = codes[:2] if phased else sorted(codes[:2])
    return (a << 3) | b | (OSG_PHASED if phased else 0) | imp


# --------------------------------------------------------------------------- cell codec

def _decode_cell(bits: int, a: int, b: int) -> int:
    if bits & (1 << MISS):
        return 0
    imp = OSG_IMPUTED if bits & (1 << IMPUTED) else 0
    h1, h2 = bool(bits & (1 << H1)), bool(bits & (1 << H2))
    if bits & (1 << HEMI):
        return ((b if h1 else a) << 3) | imp
    if bits & (1 << PHASED):
        return ((b if h1 else a) << 3) | (b if h2 else a) | OSG_PHASED | imp
    x, y = (a, a) if not (h1 or h2) else (b, b) if (h1 and h2) else (min(a, b), max(a, b))
    return (x << 3) | y | imp


def _classify(byte: int, a: int, b: int) -> int:
    if byte == 0:
        return 1 << MISS
    a1, a2 = (byte >> 3) & 7, byte & 7
    phased = bool(byte & OSG_PHASED)
    bits = (1 << IMPUTED) if byte & OSG_IMPUTED else 0

    def which(x):
        return 0 if x == a else 1 if x == b else None

    if a1 == 0:
        return _EXC
    if a2 == 0:
        x = which(a1)
        if x is None or phased:
            return _EXC
        bits |= (1 << HEMI) | (((1 << H1) | (1 << H2)) if x else 0)
    else:
        x1, x2 = which(a1), which(a2)
        if x1 is None or x2 is None:
            return _EXC
        if phased:
            bits |= (1 << PHASED) | (x1 << H1) | (x2 << H2)
        else:
            d = x1 + x2
            bits |= (1 << H1) if d == 1 else ((1 << H1) | (1 << H2)) if d == 2 else 0
    return bits if _decode_cell(bits, a, b) == byte else _EXC


_ENC_LUT = np.array([_classify(byte, ab & 7, ab >> 3) for ab in range(64) for byte in range(256)], dtype=np.uint8)
_DEC_LUT = np.array([_decode_cell(bits, ab & 7, ab >> 3) for ab in range(64) for bits in range(64)], dtype=np.uint8)


def _words(n: int) -> int:
    return (n + 63) // 64


def _pack_bits(bits: np.ndarray) -> np.ndarray:
    """(rows, cols) of 0/1 -> (rows, words) uint64, cell k of a row in bit k % 64 of word k // 64."""
    rows, cols = bits.shape
    w = _words(cols)
    padded = np.zeros((rows, w * 64), dtype=np.uint8)
    padded[:, :cols] = bits
    return np.packbits(padded, axis=1, bitorder="little").view("<u8").reshape(rows, w)


def _unpack_bits(words: np.ndarray, cols: int) -> np.ndarray:
    rows = words.shape[0]
    b = np.unpackbits(np.ascontiguousarray(words, dtype="<u8").view(np.uint8).reshape(rows, -1), axis=1, bitorder="little")
    return b[:, :cols]


# --------------------------------------------------------------------------- site table

@dataclass
class SiteTable:
    """Per site: chromosome code, position, packed alleles (bits 0-2 A, 3-5 B, 6 A is the
    reference), and optionally rsID numbers and the caller's own ids (`key`)."""
    chrom: np.ndarray
    pos: np.ndarray
    alleles: np.ndarray
    rsid: np.ndarray | None = None
    key: np.ndarray | None = None

    def __post_init__(self):
        self.chrom = np.asarray(self.chrom, dtype=np.uint8)
        self.pos = np.asarray(self.pos, dtype=np.uint32)
        self.alleles = np.asarray(self.alleles, dtype=np.uint8)
        if self.rsid is not None:
            self.rsid = np.asarray(self.rsid, dtype=np.uint32)
        if self.key is not None:
            self.key = np.asarray(self.key, dtype=np.uint32)

    @staticmethod
    def pack_alleles(a, b, a_is_ref) -> np.ndarray:
        a, b, r = (np.asarray(x) for x in (a, b, a_is_ref))
        return ((a & 7) | ((b & 7) << 3) | (r.astype(np.uint8) << 6)).astype(np.uint8)

    def __len__(self) -> int:
        return len(self.chrom)

    @property
    def a(self) -> np.ndarray:
        return self.alleles & 7

    @property
    def b(self) -> np.ndarray:
        return (self.alleles >> 3) & 7

    @property
    def a_is_ref(self) -> np.ndarray:
        return (self.alleles & 0x40) != 0

    def to_bytes(self) -> bytes:
        cols = (1 if self.rsid is not None else 0) | (2 if self.key is not None else 0)
        parts = [struct.pack("<IB3x", len(self), cols), self.chrom.tobytes(), self.alleles.tobytes(),
                 self.pos.astype("<u4").tobytes()]
        for col in (self.rsid, self.key):
            if col is not None:
                parts.append(col.astype("<u4").tobytes())
        return b"".join(parts)

    @classmethod
    def from_bytes(cls, b: bytes) -> SiteTable:
        n, cols = struct.unpack_from("<IB", b, 0)
        want = 8 + n * 6 + n * 4 * bin(cols).count("1")
        if len(b) != want:
            raise ValueError("site table truncated")
        at = 8
        chrom = np.frombuffer(b, np.uint8, n, at); at += n
        alleles = np.frombuffer(b, np.uint8, n, at); at += n
        pos = np.frombuffer(b, "<u4", n, at); at += 4 * n
        rsid = key = None
        if cols & 1:
            rsid = np.frombuffer(b, "<u4", n, at); at += 4 * n
        if cols & 2:
            key = np.frombuffer(b, "<u4", n, at); at += 4 * n
        return cls(chrom.copy(), pos.copy(), alleles.copy(), None if rsid is None else rsid.copy(),
                   None if key is None else key.copy())

    def hash(self) -> bytes:
        return hashlib.sha256(self.to_bytes()).digest()[:16]

    def region(self, chrom: int, start: int, end: int) -> np.ndarray:
        return np.flatnonzero((self.chrom == chrom) & (self.pos >= start) & (self.pos < end)).astype(np.uint32)


# --------------------------------------------------------------------------- tiles

@dataclass
class Tile:
    rows: int
    cols: int
    planes: dict[int, np.ndarray]                      # plane id -> (rows, words) uint64
    exc_index: np.ndarray = field(default_factory=lambda: np.zeros(0, np.uint32))
    exc_value: np.ndarray = field(default_factory=lambda: np.zeros(0, np.uint8))
    dose: tuple[int, np.ndarray] | None = None         # (8 or 4, packed codes)
    prob: np.ndarray | None = None

    @classmethod
    def encode(cls, cells: np.ndarray, ab: np.ndarray, site_major: bool) -> Tile:
        """cells: (rows, cols) uint8 opensourcegenome bytes; ab: per-site A | B << 3."""
        cells = np.ascontiguousarray(cells, dtype=np.uint8)
        rows, cols = cells.shape
        ab = (np.asarray(ab, dtype=np.uint16) & 63)
        idx = (ab[:, None] if site_major else ab[None, :]) << 8 | cells
        v = _ENC_LUT[idx]
        exc = np.flatnonzero(v & _EXC)
        if len(exc):
            v = v.copy()
            v.reshape(-1)[exc] = 1 << MISS
        planes = {}
        seen = int(np.bitwise_or.reduce(v.reshape(-1))) if v.size else 0
        for p in range(N_PLANES):
            if seen & (1 << p):
                planes[p] = _pack_bits((v >> p) & 1)
        return cls(rows, cols, planes, exc.astype(np.uint32), cells.reshape(-1)[exc].copy())

    def cell_bits(self) -> np.ndarray:
        bits = np.zeros((self.rows, self.cols), dtype=np.uint8)
        for p, w in self.planes.items():
            bits |= _unpack_bits(w, self.cols) << p
        return bits

    def decode(self, ab: np.ndarray, site_major: bool) -> np.ndarray:
        ab = (np.asarray(ab, dtype=np.uint16) & 63)
        idx = (ab[:, None] if site_major else ab[None, :]) << 6 | self.cell_bits()
        out = _DEC_LUT[idx]
        out.reshape(-1)[self.exc_index] = self.exc_value
        return out

    def _paired(self) -> bool:
        return H1 in self.planes or H2 in self.planes

    def plane_mask(self) -> int:
        m = sum(1 << p for p in self.planes)
        if self._paired():
            m |= (1 << H1) | (1 << H2)
        if self.dose is not None:
            m |= DOSE8 if self.dose[0] == 8 else DOSE4
        if self.prob is not None:
            m |= PROB8
        return m

    def to_bytes(self) -> bytes:
        paired = self._paired()
        parts = [struct.pack("<HHII", self.plane_mask(), FLAG_PAIR if paired else 0, self.rows, self.cols)]
        if paired:
            w = _words(self.cols)
            z = np.zeros((self.rows, w), np.uint64)
            h1 = _unpack_bits(self.planes.get(H1, z), w * 64)
            h2 = _unpack_bits(self.planes.get(H2, z), w * 64)
            codes = (h1 | (h2 << 1)).reshape(self.rows, -1, 4)
            parts.append((codes[..., 0] | (codes[..., 1] << 2) | (codes[..., 2] << 4) | (codes[..., 3] << 6)).astype(np.uint8).tobytes())
        for p in sorted(self.planes):
            if paired and p in (H1, H2):
                continue
            parts.append(np.ascontiguousarray(self.planes[p], dtype="<u8").tobytes())
        parts.append(struct.pack("<I", len(self.exc_index)))
        parts.append(_varints(np.diff(self.exc_index.astype(np.int64), prepend=-1) - 1))
        parts.append(self.exc_value.astype(np.uint8).tobytes())
        if self.dose is not None:
            parts.append(self.dose[1].astype(np.uint8).tobytes())
        if self.prob is not None:
            parts.append(self.prob.astype(np.uint8).tobytes())
        return b"".join(parts)

    @classmethod
    def from_bytes(cls, b: bytes) -> Tile:
        mask, flags, rows, cols = struct.unpack_from("<HHII", b, 0)
        if mask & ~(0x3F | DOSE8 | DOSE4 | PROB8) or (mask & DOSE8 and mask & DOSE4):
            raise ValueError(f"unsupported tile plane mask {mask:#x}")
        if flags & ~FLAG_PAIR:
            raise ValueError(f"unsupported tile flags {flags:#x}")
        paired = bool(flags & FLAG_PAIR)
        if paired and mask & 3 != 3:
            raise ValueError("paired planes need both H1 and H2 bits")
        at = 12
        w = _words(cols)
        planes = {}
        if paired:
            raw = np.frombuffer(b, np.uint8, rows * w * 16, at).reshape(rows, w * 16)
            at += rows * w * 16
            codes = np.stack([(raw >> k) & 3 for k in (0, 2, 4, 6)], axis=-1).reshape(rows, w * 64)
            planes[H1] = _pack_bits(codes & 1)
            planes[H2] = _pack_bits(codes >> 1)
        for p in range(2 if paired else 0, N_PLANES):
            if mask & (1 << p):
                planes[p] = np.frombuffer(b, "<u8", rows * w, at).reshape(rows, w)
                at += rows * w * 8
        (n_exc,) = struct.unpack_from("<I", b, at)
        at += 4
        deltas, at = _read_varints(b, at, n_exc)
        idx = (np.cumsum(deltas + 1) - 1).astype(np.uint32) if n_exc else np.zeros(0, np.uint32)
        if n_exc and int(idx[-1]) >= rows * cols:
            raise ValueError("exception outside tile")
        vals = np.frombuffer(b, np.uint8, n_exc, at).copy()
        at += n_exc
        cells = rows * cols
        dose = prob = None
        if mask & DOSE8:
            dose = (8, np.frombuffer(b, np.uint8, cells, at)); at += cells
        elif mask & DOSE4:
            dose = (4, np.frombuffer(b, np.uint8, (cells + 1) // 2, at)); at += (cells + 1) // 2
        if mask & PROB8:
            prob = np.frombuffer(b, np.uint8, cells, at); at += cells
        if at != len(b):
            raise ValueError("tile: trailing bytes")
        return cls(rows, cols, planes, idx, vals, dose, prob)

    def dosages(self) -> np.ndarray | None:
        """(rows, cols) float32, NaN = none."""
        if self.dose is None:
            return None
        bits, codes = self.dose
        n = self.rows * self.cols
        if bits == 8:
            c = codes[:n]
            d = c.astype(np.float32) / 127.0
            d[c == 255] = np.nan
        else:
            c = np.empty(len(codes) * 2, np.uint8)
            c[0::2], c[1::2] = codes & 15, codes >> 4
            c = c[:n]
            d = c.astype(np.float32) / 7.0
            d[c == 15] = np.nan
        return d.reshape(self.rows, self.cols)


def _varints(values: np.ndarray) -> bytes:
    out = bytearray()
    for v in values.tolist():
        while True:
            byte = v & 0x7F
            v >>= 7
            if v:
                out.append(byte | 0x80)
            else:
                out.append(byte)
                break
    return bytes(out)


def _read_varints(b: bytes, at: int, n: int):
    out = np.empty(n, np.int64)
    for i in range(n):
        v = shift = 0
        while True:
            byte = b[at]
            at += 1
            v |= (byte & 0x7F) << shift
            shift += 7
            if not byte & 0x80:
                break
        out[i] = v
    return out, at


def quantise_dosage(d: np.ndarray, bits: int) -> np.ndarray:
    """Dosages (0..2, NaN = none) as packed codes: 8-bit round(d*127) / 255 none, or
    4-bit round(d*7) / 15 none, two a byte with the earlier cell in the low nibble."""
    d = np.asarray(d, dtype=np.float32).reshape(-1)
    none = np.isnan(d)
    dc = np.clip(np.nan_to_num(d), 0, 2)
    if bits == 8:
        c = np.rint(dc * 127).astype(np.uint8)
        c[none] = 255
        return c
    c = np.rint(dc * 7).astype(np.uint8)
    c[none] = 15
    if len(c) % 2:
        c = np.append(c, np.uint8(15))
    return (c[0::2] | (c[1::2] << 4)).astype(np.uint8)


# --------------------------------------------------------------------------- codecs

def _zstd():
    try:
        from compression import zstd  # Python 3.14+
        return zstd.compress, zstd.decompress
    except ImportError:
        pass
    try:
        import zstandard
        return (lambda d, level=3: zstandard.ZstdCompressor(level=level).compress(d),
                lambda d: zstandard.ZstdDecompressor().decompress(d))
    except ImportError:
        return None


def zstd_available() -> bool:
    return _zstd() is not None


def _compress(codec: int, level: int, data: bytes) -> bytes:
    if codec == CODEC_NONE:
        return bytes(data)
    if codec == CODEC_ZLIB:
        return zlib.compress(data, level)
    z = _zstd()
    if z is None:
        raise RuntimeError("zstd needs Python 3.14+ (compression.zstd) or the zstandard package; use codec='zlib'")
    return z[0](data, level=level) if level is not None else z[0](data)


def _decompress(codec: int, data, ulen: int) -> bytes:
    if codec == CODEC_NONE:
        out = bytes(data)
    elif codec == CODEC_ZLIB:
        out = zlib.decompress(data, bufsize=max(ulen, 1))
    elif codec == CODEC_ZSTD:
        z = _zstd()
        if z is None:
            raise RuntimeError("this file uses zstd: needs Python 3.14+ (compression.zstd) or the zstandard package")
        out = z[1](bytes(data))
    else:
        raise ValueError(f"unsupported codec {codec}")
    if len(out) != ulen:
        raise ValueError(f"block is {len(out)} bytes, index says {ulen}")
    return out


# --------------------------------------------------------------------------- container

@dataclass
class Sample:
    name: str
    sex: int = 0  # 0 unknown, 1 male, 2 female


@dataclass
class Layer:
    name: str
    cells: np.ndarray                    # (n_samples, n_sites) uint8, sample-major
    kind: int = CALLS
    dosage: np.ndarray | None = None     # (n_samples, n_sites) float, NaN = none
    dose_bits: int = 8
    prob: np.ndarray | None = None


_BLOCK = struct.Struct("<QIIBI")


def write(sites: SiteTable, samples: list[Sample], layers: list[Layer], *, layout: int = SAMPLE_MAJOR,
          tile_sites: int = 1 << 16, tile_samples: int = 1, codec: str = "zlib", level: int | None = None,
          embed_sites: bool = True) -> bytes:
    """A whole genobits file as bytes. Layers hold sample-major opensourcegenome bytes."""
    if tile_sites <= 0 or tile_sites % 64 or tile_samples <= 0:
        raise ValueError("tile_sites must be a positive multiple of 64, tile_samples positive")
    cid = CODECS[codec]
    level = level if level is not None else (6 if cid == CODEC_ZLIB else 3)
    n, m = len(samples), len(sites)
    buf = bytearray(MAGIC + bytes([VERSION]) + bytes(7))

    def place(raw: bytes):
        data = _compress(cid, level, raw)
        off = len(buf)
        buf.extend(data)
        return (off, len(data), len(raw), cid, zlib.crc32(raw))

    site_block = place(sites.to_bytes()) if embed_sites else (0, 0, 0, 0, 0)
    ab = sites.alleles & 63
    site_major = layout == SITE_MAJOR
    tiles = []
    for li, layer in enumerate(layers):
        cells = np.asarray(layer.cells, dtype=np.uint8)
        if cells.shape != (n, m):
            raise ValueError(f"layer {layer.name}: cells are {cells.shape}, expected {(n, m)}")
        for ss, p0 in enumerate(range(0, n, tile_samples)):
            p1 = min(p0 + tile_samples, n)
            for st, s0 in enumerate(range(0, m, tile_sites)):
                s1 = min(s0 + tile_sites, m)
                block = cells[p0:p1, s0:s1]
                t = Tile.encode(block.T if site_major else block, ab[s0:s1], site_major)
                if layer.dosage is not None:
                    d = np.asarray(layer.dosage, dtype=np.float32)[p0:p1, s0:s1]
                    t.dose = (layer.dose_bits, quantise_dosage(d.T if site_major else d, layer.dose_bits))
                if layer.prob is not None:
                    pr = np.asarray(layer.prob, dtype=np.float32)[p0:p1, s0:s1]
                    pr = pr.T if site_major else pr
                    t.prob = np.rint(np.clip(np.nan_to_num(pr), 0, 1) * 255).astype(np.uint8).reshape(-1)
                tiles.append((li, st, ss, place(t.to_bytes())))
    idx = bytearray(struct.pack("<B3xIIII", layout, n, m, tile_sites, tile_samples))
    idx += sites.hash()
    idx += _BLOCK.pack(*site_block)
    for s in samples:
        nb = s.name.encode()
        idx += struct.pack("<BH", s.sex, len(nb)) + nb
    idx += struct.pack("<H", len(layers))
    for layer in layers:
        nb = layer.name.encode()
        idx += struct.pack("<BH", layer.kind, len(nb)) + nb
    idx += struct.pack("<I", len(tiles))
    for li, st, ss, blk in tiles:
        idx += struct.pack("<HII", li, st, ss) + _BLOCK.pack(*blk)
    off = len(buf)
    buf += idx
    buf += struct.pack("<QII", off, len(idx), zlib.crc32(idx)) + FOOTER_MAGIC
    return bytes(buf)


@dataclass
class Bits:
    """One person's planes over all sites: alt1, alt2, called (uint64 words, padding 0)."""
    n: int
    alt1: np.ndarray
    alt2: np.ndarray
    called: np.ndarray

    @classmethod
    def from_cells(cls, cells: np.ndarray, sites: SiteTable) -> Bits:
        t = Tile.encode(np.asarray(cells, np.uint8)[None, :], sites.alleles & 63, False)
        return cls._from_tile_rows(t, len(sites))[0]

    @classmethod
    def _from_tile_rows(cls, t: Tile, n: int) -> list[Bits]:
        w = _words(t.cols)
        z = np.zeros((t.rows, w), np.uint64)
        valid = np.full(w, ~np.uint64(0))
        if t.cols % 64:
            valid[-1] = np.uint64((1 << (t.cols % 64)) - 1)
        h1, h2, m = (t.planes.get(p, z) for p in (H1, H2, MISS))
        x, y, called = h1 | h2, h1 & h2, ~m & valid
        return [cls(n, x[r].copy(), y[r].copy(), called[r].copy()) for r in range(t.rows)]


class Reader:
    """Reads a genobits file from bytes (a file's contents, a database BLOB, an mmap)."""

    def __init__(self, data, sites: SiteTable | None = None):
        self.data = memoryview(data)
        b = self.data
        if len(b) < 40 or bytes(b[:8]) != MAGIC:
            raise ValueError("not a genobits file")
        if b[8] != VERSION:
            raise ValueError(f"genobits version {b[8]} (this reader knows {VERSION})")
        if bytes(b[-8:]) != FOOTER_MAGIC:
            raise ValueError("footer missing: file truncated?")
        off, ln, crc = struct.unpack_from("<QII", b, len(b) - 24)
        idx = bytes(b[off:off + ln])
        if len(idx) != ln or zlib.crc32(idx) != crc:
            raise ValueError("index checksum mismatch")
        (self.layout, self.n_samples, self.n_sites, self.tile_sites, self.tile_samples) = struct.unpack_from("<B3xIIII", idx, 0)
        if self.layout not in (SAMPLE_MAJOR, SITE_MAJOR):
            raise ValueError(f"unsupported layout {self.layout}")
        at = 20
        self.site_hash = idx[at:at + 16]
        at += 16
        site_block = _BLOCK.unpack_from(idx, at)
        at += _BLOCK.size
        self.samples = []
        for _ in range(self.n_samples):
            sex, nl = struct.unpack_from("<BH", idx, at)
            at += 3
            self.samples.append(Sample(idx[at:at + nl].decode(), sex))
            at += nl
        (nl_,) = struct.unpack_from("<H", idx, at)
        at += 2
        self.layers = []
        for _ in range(nl_):
            kind, nl = struct.unpack_from("<BH", idx, at)
            at += 3
            self.layers.append((idx[at:at + nl].decode(), kind))
            at += nl
        (nt,) = struct.unpack_from("<I", idx, at)
        at += 4
        self.tiles = {}
        for _ in range(nt):
            li, st, ss = struct.unpack_from("<HII", idx, at)
            at += 10
            self.tiles[(li, st, ss)] = _BLOCK.unpack_from(idx, at)
            at += _BLOCK.size
        self.sites = None
        if site_block[1]:
            self.attach_sites(SiteTable.from_bytes(self._block(site_block)))
        elif sites is not None:
            self.attach_sites(sites)

    def attach_sites(self, sites: SiteTable) -> None:
        if sites.hash() != self.site_hash or len(sites) != self.n_sites:
            raise ValueError("site table does not match the one this file was written against")
        self.sites = sites

    def _block(self, blk) -> bytes:
        off, clen, ulen, codec, crc = blk
        out = _decompress(codec, self.data[off:off + clen], ulen)
        if zlib.crc32(out) != crc:
            raise ValueError("block checksum mismatch")
        return out

    def layer(self, name: str) -> int:
        for i, (n, _) in enumerate(self.layers):
            if n == name:
                return i
        raise KeyError(name)

    def sample(self, name: str) -> int:
        for i, s in enumerate(self.samples):
            if s.name == name:
                return i
        raise KeyError(name)

    def _span(self, st: int, ss: int):
        s0, p0 = st * self.tile_sites, ss * self.tile_samples
        return (s0, min(s0 + self.tile_sites, self.n_sites)), (p0, min(p0 + self.tile_samples, self.n_samples))

    def tile(self, layer: int, st: int, ss: int) -> Tile | None:
        blk = self.tiles.get((layer, st, ss))
        if blk is None:
            return None
        t = Tile.from_bytes(self._block(blk))
        (s0, s1), (p0, p1) = self._span(st, ss)
        want = (s1 - s0, p1 - p0) if self.layout == SITE_MAJOR else (p1 - p0, s1 - s0)
        if (t.rows, t.cols) != want:
            raise ValueError(f"tile ({st}, {ss}) is {t.rows}x{t.cols}, expected {want}")
        return t

    def _need_sites(self) -> SiteTable:
        if self.sites is None:
            raise ValueError("file has no embedded site table: attach the shared one")
        return self.sites

    def range_cells(self, layer: int | str, s0: int, s1: int, samples=None) -> np.ndarray:
        """(people, s1 - s0) opensourcegenome bytes; `samples` limits which people (indices)."""
        li = self.layer(layer) if isinstance(layer, str) else layer
        sites = self._need_sites()
        want = np.arange(self.n_samples) if samples is None else np.asarray(samples)
        out = np.zeros((len(want), s1 - s0), np.uint8)
        for ss in sorted({int(p) // self.tile_samples for p in want}):
            for st in range(s0 // self.tile_sites, -(-s1 // self.tile_sites)):
                t = self.tile(li, st, ss)
                if t is None:
                    continue
                (a0, a1), (p0, p1) = self._span(st, ss)
                m = t.decode(sites.alleles[a0:a1], self.layout == SITE_MAJOR)
                if self.layout == SITE_MAJOR:
                    m = m.T
                lo, hi = max(s0, a0), min(s1, a1)
                rows = np.flatnonzero((want >= p0) & (want < p1))
                out[rows, lo - s0:hi - s0] = m[want[rows] - p0, lo - a0:hi - a0]
        return out

    def sample_cells(self, layer: int | str, sample: int | str) -> np.ndarray:
        i = self.sample(sample) if isinstance(sample, str) else sample
        return self.range_cells(layer, 0, self.n_sites, [i])[0]

    def region(self, layer, chrom: int | str, start: int, end: int):
        """(site indices, (people, sites) bytes) for `start <= pos < end` on a chromosome."""
        c = chrom_code(chrom) if isinstance(chrom, str) else chrom
        idx = self._need_sites().region(c, start, end)
        if not len(idx):
            return idx, np.zeros((self.n_samples, 0), np.uint8)
        lo, hi = int(idx.min()), int(idx.max()) + 1
        return idx, self.range_cells(layer, lo, hi)[:, idx - lo]

    def all_bits(self, layer: int | str) -> list[Bits]:
        """Every person's planes. Sample-major tiles are copied word for word."""
        li = self.layer(layer) if isinstance(layer, str) else layer
        sites = self._need_sites()
        w = _words(self.n_sites)
        if self.layout == SITE_MAJOR:
            X = np.zeros((self.n_samples, w), np.uint64)
            Y = np.zeros_like(X)
            C = np.zeros_like(X)
            for ss in range(-(-self.n_samples // self.tile_samples)):
                for st in range(-(-self.n_sites // self.tile_sites)):
                    t = self.tile(li, st, ss)
                    if t is None:
                        continue
                    (a0, a1), (p0, p1) = self._span(st, ss)
                    z = np.zeros((t.rows, _words(t.cols)), np.uint64)
                    # (sites, samples) bits -> (samples, sites) words, one tile at a time
                    h1, h2, m = (_pack_bits(_unpack_bits(t.planes.get(p, z), t.cols).T) for p in (H1, H2, MISS))
                    valid = _pack_bits(np.ones((1, a1 - a0), np.uint8))[0]
                    w0, w1 = a0 // 64, a0 // 64 + h1.shape[1]
                    X[p0:p1, w0:w1], Y[p0:p1, w0:w1], C[p0:p1, w0:w1] = h1 | h2, h1 & h2, ~m & valid
            return [Bits(self.n_sites, X[p], Y[p], C[p]) for p in range(self.n_samples)]
        out = [Bits(self.n_sites, np.zeros(w, np.uint64), np.zeros(w, np.uint64), np.zeros(w, np.uint64))
               for _ in range(self.n_samples)]
        for ss in range(-(-self.n_samples // self.tile_samples)):
            for st in range(-(-self.n_sites // self.tile_sites)):
                t = self.tile(li, st, ss)
                if t is None:
                    continue
                (a0, _), (p0, _) = self._span(st, ss)
                for r, b in enumerate(Bits._from_tile_rows(t, t.cols)):
                    w0 = a0 // 64
                    o = out[p0 + r]
                    o.alt1[w0:w0 + len(b.alt1)] = b.alt1
                    o.alt2[w0:w0 + len(b.alt2)] = b.alt2
                    o.called[w0:w0 + len(b.called)] = b.called
        return out

    def sample_bits(self, layer, sample) -> Bits:
        cells = self.sample_cells(layer, sample)
        return Bits.from_cells(cells, self._need_sites())

    def dosage(self, layer, sample) -> tuple[np.ndarray, np.ndarray | None]:
        """One person's dosages (NaN = none) and probabilities (None if not stored)."""
        li = self.layer(layer) if isinstance(layer, str) else layer
        i = self.sample(sample) if isinstance(sample, str) else sample
        d = np.full(self.n_sites, np.nan, np.float32)
        prob = None
        ss = i // self.tile_samples
        for st in range(-(-self.n_sites // self.tile_sites)):
            t = self.tile(li, st, ss)
            if t is None:
                continue
            (a0, a1), (p0, _) = self._span(st, ss)
            dz = t.dosages()
            pr = None if t.prob is None else (t.prob[:t.rows * t.cols].astype(np.float32) / 255).reshape(t.rows, t.cols)
            if self.layout == SITE_MAJOR:
                dz = None if dz is None else dz.T
                pr = None if pr is None else pr.T
            if dz is not None:
                d[a0:a1] = dz[i - p0]
            if pr is not None:
                if prob is None:
                    prob = np.full(self.n_sites, np.nan, np.float32)
                prob[a0:a1] = pr[i - p0]
        return d, prob


# --------------------------------------------------------------------------- word operations

def _pc(x: np.ndarray) -> int:
    return int(np.bitwise_count(x).sum(dtype=np.uint64))


def ibs(i: Bits, j: Bits) -> dict:
    """IBS0/IBS1/IBS2 and heterozygote counts over sites both have called."""
    c = i.called & j.called
    a, b, x, y = i.alt1, i.alt2, j.alt1, j.alt2
    ibs0 = ((b & ~x) | (y & ~a)) & c
    ibs2 = ~(a ^ x) & ~(b ^ y) & c
    hi, hj = a & ~b & c, x & ~y & c
    r = dict(called=_pc(c), ibs0=_pc(ibs0), ibs2=_pc(ibs2), het_het=_pc(hi & hj), het_i=_pc(hi), het_j=_pc(hj))
    r["ibs1"] = r["called"] - r["ibs0"] - r["ibs2"]
    return r


def ibs0_sites(i: Bits, j: Bits) -> np.ndarray:
    """Site indices where the two are opposite homozygotes: breaks between IBD candidates."""
    w = ((i.alt2 & ~j.alt1) | (j.alt2 & ~i.alt1)) & i.called & j.called
    return np.flatnonzero(_unpack_bits(w[None, :], i.n)[0]).astype(np.uint32)


def king(r: dict) -> float:
    """KING-robust kinship, within-family form."""
    return (r["het_het"] - 2 * r["ibs0"]) / max(r["het_i"] + r["het_j"], 1)


def ibs_all_pairs(people: list[Bits]) -> dict[tuple[int, int], dict]:
    """Every pair i < j, one person against all later people at a time (vectorised over j)."""
    X = np.stack([p.alt1 for p in people])
    Y = np.stack([p.alt2 for p in people])
    C = np.stack([p.called for p in people])
    out = {}
    for i in range(len(people) - 1):
        c = C[i] & C[i + 1:]
        a, b, x, y = X[i], Y[i], X[i + 1:], Y[i + 1:]
        hi, hj = a & ~b & c, x & ~y & c
        cols = [np.bitwise_count(v).sum(axis=1, dtype=np.uint64) for v in
                (c, ((b & ~x) | (y & ~a)) & c, ~(a ^ x) & ~(b ^ y) & c, hi & hj, hi, hj)]
        for k, j in enumerate(range(i + 1, len(people))):
            r = dict(called=int(cols[0][k]), ibs0=int(cols[1][k]), ibs2=int(cols[2][k]),
                     het_het=int(cols[3][k]), het_i=int(cols[4][k]), het_j=int(cols[5][k]))
            r["ibs1"] = r["called"] - r["ibs0"] - r["ibs2"]
            out[(i, j)] = r
    return out


def mendel(child: Bits, mother: Bits, father: Bits) -> tuple[int, int]:
    """(Mendelian errors, sites all three called). Restrict to autosomes first."""
    c = child.called & mother.called & father.called
    xc, yc, xm, ym, xf, yf = child.alt1, child.alt2, mother.alt1, mother.alt2, father.alt1, father.alt2
    am, af = ~xm, ~xf
    e = (am & af & xc) | (ym & yf & ~yc) | (yc & (am | af)) | (~xc & (ym | yf))
    return _pc(e & c), _pc(c)


def dosage_sum(p: Bits) -> tuple[int, int]:
    """(B alleles carried, sites called); hemizygous B counts as two."""
    return _pc(p.alt1 & p.called) + _pc(p.alt2 & p.called), _pc(p.called)


def autosomal_mask(sites: SiteTable) -> np.ndarray:
    return _pack_bits(((sites.chrom >= 1) & (sites.chrom <= 22)).astype(np.uint8)[None, :])[0]


def restrict(p: Bits, mask: np.ndarray) -> Bits:
    return Bits(p.n, p.alt1, p.alt2, p.called & mask)
