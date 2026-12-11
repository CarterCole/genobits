"""Tests for the pure-Python genobits module. Run: python3 -m unittest discover -s python/tests

Fixtures are synthetic. `GENOBITS_WRITE_FIXTURES=1` also writes testdata/py_* for the Rust tests.
"""

import os
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import genobits as gb  # noqa: E402

TESTDATA = Path(__file__).resolve().parents[2] / "testdata"
A, C, G, T, D, I, OTHER = 1, 2, 3, 4, 5, 6, 7


def synth(n: int, m: int, seed: int):
    """Synthetic cohort with every case: SNVs, indels, no-reference sites, multi-allelic
    (third-allele) calls, monomorphic and 'other'/'other' sites, male X/Y and MT hemizygous
    calls, missing calls, phased people, imputed bytes and arbitrary bytes."""
    rng = np.random.default_rng(seed)
    frac = np.arange(m) / m
    chrom = np.where(frac < 0.94, 1 + np.minimum((frac / 0.94 * 22).astype(int), 21),
                     np.where(frac < 0.975, gb.CHROM_X, np.where(frac < 0.98, gb.CHROM_XY,
                              np.where(frac < 0.995, gb.CHROM_Y, gb.CHROM_MT))))
    a = rng.integers(1, 5, m)
    b = (a % 4) + 1
    kind = rng.random(m)
    third = np.zeros(m, np.uint8)
    a_is_ref = np.ones(m, bool)
    indel = kind < 0.03
    a[indel], b[indel] = D, I
    noref = (kind >= 0.03) & (kind < 0.05)
    a_is_ref[noref] = False
    multi = (kind >= 0.05) & (kind < 0.07)
    third[multi] = ((b[multi] % 4) + 1)
    third[multi & (third == a)] = ((a[multi & (third == a)] + 1) % 4) + 1
    mono = (kind >= 0.07) & (kind < 0.08)
    b[mono] = 0
    other = (kind >= 0.08) & (kind < 0.081)
    a[other], b[other] = OTHER, OTHER
    a_is_ref[other] = False
    sites = gb.SiteTable(chrom, 10_000 + np.arange(m) * 997, gb.SiteTable.pack_alleles(a, b, a_is_ref),
                         rsid=np.where(rng.random(m) < 0.9, 1000 + np.arange(m), 0))
    freq = np.where(b == 0, 0.0, 0.5 * rng.random(m) ** 2)
    sex = rng.integers(1, 3, n)
    cells = np.zeros((n, m), np.uint8)
    for p in range(n):
        x = np.where(rng.random(m) < freq, b, a)
        y = np.where(rng.random(m) < freq, b, a)
        y = np.where((third > 0) & (rng.random(m) < 0.1), third, y)
        phased = p % 4 == 0
        lo, hi = (x, y) if phased else (np.minimum(x, y), np.maximum(x, y))
        row = (lo << 3) | hi | (0x40 if phased else 0)
        male = sex[p] == 1
        hemi = (chrom == gb.CHROM_MT) | (male & ((chrom == gb.CHROM_X) | (chrom == gb.CHROM_Y)))
        row = np.where(hemi, x << 3, row)
        row = np.where((chrom == gb.CHROM_Y) & ~male, 0, row)
        if p % 7 == 3:
            row = np.where((rng.random(m) < 0.05) & (row != 0), row | 0x80, row)
        row[rng.random(m) < 0.01] = 0
        s0 = rng.integers(0, m)
        row[s0:s0 + 300] = 0
        k = rng.integers(0, m, max(m // 5000, 1))
        row[k] = rng.integers(0, 256, len(k))
        cells[p] = row
    samples = [gb.Sample(f"PY{p:04}", int(sex[p])) for p in range(n)]
    return sites, samples, cells, third


def naive_counts(cells, sites, exc):
    """B-allele counts the slow way, None for no call or a call the planes cannot describe."""
    a, b = sites.a, sites.b
    out = []
    for s, byte in enumerate(cells):
        byte = int(byte)
        if byte == 0 or s in exc:
            out.append(None)
            continue
        x, y = (byte >> 3) & 7, byte & 7
        one = lambda v: 0 if v == a[s] else 1 if v == b[s] else None  # noqa: E731
        if y == 0:
            out.append(None if one(x) is None else 2 * one(x))
        else:
            out.append(None if one(x) is None or one(y) is None else one(x) + one(y))
    return out


class RoundTrip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sites, cls.samples, cls.cells, cls.third = synth(30, 3000, 1)

    def test_every_byte_at_every_site(self):
        ab = np.arange(64, dtype=np.uint8)
        cells = np.repeat(np.arange(256, dtype=np.uint8), 64).reshape(256, 64)
        for site_major in (False, True):
            m = cells.T.copy() if site_major else cells
            t = gb.Tile.encode(m, ab, site_major)
            np.testing.assert_array_equal(t.decode(ab, site_major), m)
            np.testing.assert_array_equal(gb.Tile.from_bytes(t.to_bytes()).decode(ab, site_major), m)

    def test_ordinary_calls_need_no_exceptions(self):
        ab = np.array([A | (G << 3)], np.uint8)
        for byte in [gb.encode_osg("AA"), gb.encode_osg("GA"), gb.encode_osg("GG"), gb.encode_osg("AG", True),
                     gb.encode_osg("GA", True), gb.encode_osg("G"), gb.encode_osg("A", imputed=True), 0]:
            t = gb.Tile.encode(np.array([[byte]], np.uint8), ab, False)
            self.assertEqual(len(t.exc_index), 0, hex(byte))
        t = gb.Tile.encode(np.array([[gb.encode_osg("AC")]], np.uint8), ab, False)
        self.assertEqual(list(t.exc_index), [0])

    def test_layouts_and_codecs(self):
        codecs = ["none", "zlib"] + (["zstd"] if gb.zstd_available() else [])
        for layout in (gb.SAMPLE_MAJOR, gb.SITE_MAJOR):
            for ts, tp in ((64, 1), (1024, 7), (65536, 30)):
                for codec in codecs:
                    f = gb.write(self.sites, self.samples, [gb.Layer("calls", self.cells)],
                                 layout=layout, tile_sites=ts, tile_samples=tp, codec=codec)
                    r = gb.Reader(f)
                    self.assertEqual(r.sites.to_bytes(), self.sites.to_bytes())
                    self.assertEqual([s.name for s in r.samples], [s.name for s in self.samples])
                    np.testing.assert_array_equal(r.range_cells("calls", 0, len(self.sites)), self.cells)
                    np.testing.assert_array_equal(r.sample_cells(0, "PY0003"), self.cells[3])
                    bits = r.all_bits("calls")
                    for p in (0, 4, 29):
                        want = gb.Bits.from_cells(self.cells[p], self.sites)
                        for k in ("alt1", "alt2", "called"):
                            np.testing.assert_array_equal(getattr(bits[p], k), getattr(want, k), f"{layout} {ts} {tp} {codec} {k}")

    def test_region(self):
        f = gb.write(self.sites, self.samples, [gb.Layer("calls", self.cells)], tile_sites=512)
        r = gb.Reader(f)
        c, lo, hi = int(self.sites.chrom[1000]), int(self.sites.pos[1000]), int(self.sites.pos[1200])
        idx, rows = r.region("calls", c, lo, hi)
        self.assertGreater(len(idx), 0)
        np.testing.assert_array_equal(rows, self.cells[:, idx])

    def test_shared_site_table(self):
        f = gb.write(self.sites, self.samples, [gb.Layer("calls", self.cells)], embed_sites=False)
        r = gb.Reader(f)
        with self.assertRaises(ValueError):
            r.sample_cells(0, 0)
        bad = gb.SiteTable(self.sites.chrom, self.sites.pos + 1, self.sites.alleles)
        with self.assertRaises(ValueError):
            r.attach_sites(bad)
        r.attach_sites(self.sites)
        np.testing.assert_array_equal(r.sample_cells(0, 5), self.cells[5])
        keyed = gb.SiteTable(self.sites.chrom, self.sites.pos, self.sites.alleles, key=np.arange(len(self.sites))[::-1])
        self.assertEqual(gb.SiteTable.from_bytes(keyed.to_bytes()).to_bytes(), keyed.to_bytes())

    def test_dosage_layers(self):
        rng = np.random.default_rng(5)
        d = np.where(self.cells == 0, np.nan, rng.random(self.cells.shape) * 2).astype(np.float32)
        prob = rng.random(self.cells.shape).astype(np.float32)
        for bits, tol in ((8, 0.5 / 127), (4, 0.5 / 7)):
            for layout in (gb.SAMPLE_MAJOR, gb.SITE_MAJOR):
                f = gb.write(self.sites, self.samples,
                             [gb.Layer("calls", self.cells), gb.Layer("imputed:x", self.cells, gb.IMPUTED_LAYER, d, bits, prob)],
                             layout=layout, tile_sites=1024, tile_samples=4)
                r = gb.Reader(f)
                for p in (0, 3, 29):
                    got, pr = r.dosage("imputed:x", p)
                    np.testing.assert_array_equal(np.isnan(got), np.isnan(d[p]))
                    ok = ~np.isnan(d[p])
                    self.assertLessEqual(float(np.abs(got[ok] - d[p][ok]).max()), tol + 1e-6)
                    self.assertLessEqual(float(np.abs(pr - prob[p]).max()), 0.5 / 255 + 1e-6)

    def test_word_ops_match_naive(self):
        ab = self.sites.alleles & 63
        people = range(6)
        exc = {p: set(gb.Tile.encode(self.cells[p][None, :], ab, False).exc_index.tolist()) for p in people}
        g = {p: naive_counts(self.cells[p], self.sites, exc[p]) for p in people}
        bits = [gb.Bits.from_cells(self.cells[p], self.sites) for p in people]
        pairs = gb.ibs_all_pairs(bits)
        for i in people:
            for j in people:
                if j <= i:
                    continue
                want = dict(called=0, ibs0=0, ibs2=0, het_het=0, het_i=0, het_j=0)
                for x, y in zip(g[i], g[j]):
                    if x is None or y is None:
                        continue
                    want["called"] += 1
                    want["ibs0"] += abs(x - y) == 2
                    want["ibs2"] += x == y
                    want["het_i"] += x == 1
                    want["het_j"] += y == 1
                    want["het_het"] += x == 1 and y == 1
                want["ibs1"] = want["called"] - want["ibs0"] - want["ibs2"]
                self.assertEqual(gb.ibs(bits[i], bits[j]), want)
                self.assertEqual(pairs[(i, j)], want)
                opp = [s for s, (x, y) in enumerate(zip(g[i], g[j])) if x is not None and y is not None and abs(x - y) == 2]
                self.assertEqual(gb.ibs0_sites(bits[i], bits[j]).tolist(), opp)
        errs = checked = 0
        for k, m_, f in zip(g[0], g[1], g[2]):
            if None in (k, m_, f):
                continue
            checked += 1
            from_m = {0: [0], 1: [0, 1], 2: [1]}[m_]
            from_f = {0: [0], 1: [0, 1], 2: [1]}[f]
            errs += k not in {x + y for x in from_m for y in from_f}
        self.assertEqual(gb.mendel(bits[0], bits[1], bits[2]), (errs, checked))
        self.assertEqual(gb.dosage_sum(bits[3]), (sum(x for x in g[3] if x is not None), sum(x is not None for x in g[3])))
        self.assertAlmostEqual(gb.king(gb.ibs(bits[0], bits[0])), 0.5)

    def test_damaged(self):
        f = bytearray(gb.write(self.sites, self.samples[:2], [gb.Layer("calls", self.cells[:2])]))
        with self.assertRaises(ValueError):
            gb.Reader(bytes(f[:-1]))
        v = bytearray(f)
        v[8] = 99
        with self.assertRaises(ValueError):
            gb.Reader(bytes(v))
        v = bytearray(f)
        v[-30] ^= 1
        with self.assertRaises(ValueError):
            gb.Reader(bytes(v))


class CrossLanguage(unittest.TestCase):
    def test_write_python_fixtures(self):
        if not os.environ.get("GENOBITS_WRITE_FIXTURES"):
            self.skipTest("set GENOBITS_WRITE_FIXTURES=1 to rewrite testdata/py_*")
        sites, samples, cells, _ = synth(9, 2500, 31)
        (TESTDATA / "py_cells.u8").write_bytes(cells.tobytes())
        rng = np.random.default_rng(32)
        d = np.where(cells == 0, np.nan, rng.random(cells.shape) * 2).astype(np.float32)
        for name, layout, ts, tp, codec in (("py_sample_major", gb.SAMPLE_MAJOR, 1024, 1, "zlib"),
                                            ("py_site_major", gb.SITE_MAJOR, 512, 4, "zlib")):
            f = gb.write(sites, samples, [gb.Layer("calls", cells), gb.Layer("imputed:synthetic", cells, gb.IMPUTED_LAYER, d, 8)],
                         layout=layout, tile_sites=ts, tile_samples=tp, codec=codec)
            (TESTDATA / f"{name}.gb").write_bytes(f)

    def test_read_rust_fixtures(self):
        files = sorted(TESTDATA.glob("rust_*.gb"))
        self.assertTrue(files, "no Rust fixtures: run `GENOBITS_WRITE_FIXTURES=1 cargo test`")
        cells_all = np.frombuffer((TESTDATA / "rust_cells.u8").read_bytes(), np.uint8)
        dose = np.frombuffer((TESTDATA / "rust_dosage.f32").read_bytes(), "<f4")
        for path in files:
            r = gb.Reader(path.read_bytes())
            n, m = r.n_samples, r.n_sites
            cells = cells_all.reshape(n, m)
            if not gb.zstd_available() and any(blk[3] == gb.CODEC_ZSTD for blk in r.tiles.values()):
                continue  # this Python cannot read zstd blocks
            np.testing.assert_array_equal(r.range_cells("calls", 0, m), cells, path.name)
            np.testing.assert_array_equal(r.range_cells("imputed:synthetic", 0, m), cells)
            bits = r.all_bits("calls")
            for p in range(n):
                want = gb.Bits.from_cells(cells[p], r.sites)
                np.testing.assert_array_equal(bits[p].alt1, want.alt1)
                np.testing.assert_array_equal(bits[p].called, want.called)
                got, prob = r.dosage("imputed:synthetic", p)
                exact = dose.reshape(n, m)[p]
                np.testing.assert_array_equal(np.isnan(got), np.isnan(exact))
                tol = 0.5 / 7 if "site_major" in path.name else 0.5 / 127
                ok = ~np.isnan(exact)
                self.assertLessEqual(float(np.abs(got[ok] - exact[ok]).max()), tol + 1e-6)
                self.assertIsNotNone(prob)


if __name__ == "__main__":
    unittest.main()
