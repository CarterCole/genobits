"""Measure genobits on an opensourcegenome database, read-only, printing aggregates only.

    python3 python/bench_osg.py path/to/genome.db

For every stored sample: convert its zlib'd byte array (sample_genotypes.data) to a genobits
file against one shared site table, check the round trip byte for byte, and report sizes and
timings. Imputed dosages in `imputed_call` are quantised to 8 and 4 bits and compared with the
exact values. Nothing per person or per site is printed: genotypes stay in the database.
"""

from __future__ import annotations

import sqlite3
import sys
import time
import zlib
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import genobits as gb  # noqa: E402

CODE = {"A": 1, "C": 2, "G": 3, "T": 4, "D": 5, "I": 6}


def site_table(conn, arrays, order: str) -> gb.SiteTable:
    """opensourcegenome's `site` rows as a genobits site table, `key` = site.id. A is the
    reference where one is known; B is the most common other allele the stored samples carry,
    else the first listed alternate. Sites with no reference take their two most common alleles."""
    rows = conn.execute("SELECT id, chrom, pos, coalesce(rsid, 0), ref, alt FROM site").fetchall()
    ids = np.array([r[0] for r in rows], np.int64)
    n_ids = int(ids.max()) + 1
    # allele counts per site id across samples (aggregate only)
    counts = np.zeros((n_ids, 8), np.int64)
    for g in arrays:
        a1, a2 = (g >> 3) & 7, g & 7
        idx = np.arange(len(g))
        np.add.at(counts, (idx, a1), 1)
        np.add.at(counts, (idx, a2), 1)
    counts[:, 0] = 0
    chrom, pos, rsid, a, b, is_ref = [], [], [], [], [], []
    for sid, c, p, rs, ref, alt in rows:
        cnt = counts[sid]
        ranked = [int(x) for x in np.argsort(-cnt, kind="stable") if cnt[x] > 0]
        if ref and len(ref) == 1:
            ra = CODE.get(ref, 7)
            others = [x for x in ranked if x != ra]
            alts = [CODE.get(x, 7) for x in (alt or "").split(",") if x]
            rb = others[0] if others else (alts[0] if alts else 0)
            a.append(ra), b.append(rb), is_ref.append(True)
        else:
            a.append(ranked[0] if ranked else 0), b.append(ranked[1] if len(ranked) > 1 else 0), is_ref.append(False)
        chrom.append(gb.chrom_code(c)), pos.append(p), rsid.append(rs)
    t = gb.SiteTable(chrom, pos, gb.SiteTable.pack_alleles(np.array(a), np.array(b), np.array(is_ref)),
                     rsid=np.array(rsid, np.uint32), key=ids.astype(np.uint32))
    if order == "genomic":
        o = np.lexsort((t.pos, t.chrom))
        t = gb.SiteTable(t.chrom[o], t.pos[o], t.alleles[o], t.rsid[o], t.key[o])
    return t


def main(db: str) -> None:
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    blobs = [(sid, n, bytes(d)) for sid, n, d in conn.execute("SELECT sample_id, n_sites, data FROM sample_genotypes ORDER BY sample_id")]
    arrays = [np.frombuffer(zlib.decompress(d), np.uint8) for _, _, d in blobs]
    n_ids = conn.execute("SELECT max(id) FROM site").fetchone()[0] + 1
    print(f"samples: {len(blobs)}; sites: {n_ids - 1}; stored blob bytes/person: {np.mean([len(d) for _, _, d in blobs]):.0f}")
    phased = sum(int(((g & 0x40) != 0).sum()) for g in arrays)
    imputed_bytes = sum(int(((g & 0x80) != 0).sum()) for g in arrays)
    missing = np.mean([float((g == 0).mean()) for g in arrays])
    print(f"phased calls: {phased}; bytes with the imputed bit: {imputed_bytes}; mean missing share: {missing:.3%}")
    for order in ("site-id", "genomic"):
        sites = site_table(conn, arrays, order)
        key = sites.key.astype(np.int64)
        cells = np.zeros((len(arrays), len(sites)), np.uint8)
        for p, g in enumerate(arrays):
            ok = key < len(g)
            cells[p, ok] = g[key[ok]]
        shared = gb.write(sites, [], [], codec="zlib")
        print(f"\n## site order: {order}; shared site table {len(shared)} bytes (zlib), once")
        print(f"opensourcegenome order, zlib-6 of the bytes in this order: {np.mean([len(zlib.compress(c.tobytes(), 6)) for c in cells]):.0f} bytes/person")
        for codec in ("zlib", "zstd") if gb.zstd_available() else ("zlib",):
            sizes, exc, t_write, t_read, t_bits, ok_all = [], 0, 0.0, 0.0, 0.0, True
            for p, g in enumerate(arrays):
                t0 = time.perf_counter()
                f = gb.write(sites, [gb.Sample(f"s{p}")], [gb.Layer("calls", cells[p:p + 1])], codec=codec, embed_sites=False)
                t1 = time.perf_counter()
                r = gb.Reader(f, sites)
                back = r.sample_cells(0, 0)
                t2 = time.perf_counter()
                r.all_bits(0)
                t3 = time.perf_counter()
                t_write += t1 - t0
                t_read += t2 - t1
                t_bits += t3 - t2
                sizes.append(len(f))
                # scatter back to opensourcegenome's array and compare byte for byte
                restored = np.zeros(len(g), np.uint8)
                ok = key < len(g)
                restored[key[ok]] = back[ok]
                ok_all &= bool(np.array_equal(restored, g))
                exc += sum(len(r.tile(0, st, 0).exc_index) for st in range(-(-len(sites) // r.tile_sites)) if r.tile(0, st, 0))
            k = len(arrays)
            print(f"genobits per-person, {codec}: {np.mean(sizes):.0f} bytes/person "
                  f"({np.mean([len(d) for _, _, d in blobs]) / np.mean(sizes):.2f}x smaller than the stored blob); "
                  f"exceptions/person {exc / k:.0f}; write {t_write / k * 1e3:.1f} ms, read to bytes {t_read / k * 1e3:.1f} ms, "
                  f"to planes {t_bits / k * 1e3:.1f} ms (Python); round trip exact: {ok_all}")
    t0 = time.perf_counter()
    for _, _, d in blobs:
        zlib.decompress(d)
    print(f"\nopensourcegenome blob zlib.decompress: {(time.perf_counter() - t0) / len(blobs) * 1e3:.2f} ms/person (Python)")

    rows = conn.execute("SELECT dosage FROM imputed_call WHERE dosage IS NOT NULL").fetchall()
    if rows:
        d = np.array([r[0] for r in rows], np.float32)
        q8 = gb.quantise_dosage(d, 8).astype(np.float32) / 127
        c4 = gb.quantise_dosage(d, 4)
        q4 = np.empty(len(c4) * 2, np.float32)
        q4[0::2], q4[1::2] = c4 & 15, c4 >> 4
        q4 = q4[:len(d)] / 7
        r2 = lambda x, y: float(np.corrcoef(x, y)[0, 1] ** 2)  # noqa: E731
        hist = Counter(np.round(d, 1).tolist())
        print(f"\nimputed_call dosages: {len(d)}; share exactly 0/1/2: {float(np.isin(d, [0, 1, 2]).mean()):.3f}; "
              f"1 - r²(exact, 8-bit) = {1 - r2(d, q8):.2e}; 1 - r²(exact, 4-bit) = {1 - r2(d, q4):.2e}; "
              f"max |error| 8-bit {float(np.abs(d - q8).max()):.4f}, 4-bit {float(np.abs(d - q4).max()):.4f}; "
              f"distinct values (0.1 bins): {len(hist)}")


if __name__ == "__main__":
    main(sys.argv[1])
