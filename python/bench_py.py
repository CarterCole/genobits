"""Python-side timings on files `gbtool bench ... <out_dir>` wrote (synthetic or 1000 Genomes).

    python3 python/bench_py.py <out_dir> [people for all-pairs, default 200]

Reports per-person read times (genobits zstd and zlib files, opensourcegenome zlib'd bytes),
cohort-file plane reads, and all-pairs IBS with numpy, so the Rust numbers have a Python twin.
"""

from __future__ import annotations

import sys
import time
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import genobits as gb  # noqa: E402


def timed(f, reps):
    t = time.perf_counter()
    for i in range(reps):
        f(i)
    return (time.perf_counter() - t) / reps * 1e3


def main(out: str, k: int) -> None:
    d = Path(out)
    sites = gb.Reader((d / "sites.gb").read_bytes()).sites
    people = sorted((d / "people").glob("*.gb"))[:k]
    k = len(people)
    gbz = [p.read_bytes() for p in people]
    gbzl = [Path(str(p) + ".zlib").read_bytes() for p in people]
    osgz = [p.with_suffix(".osgz").read_bytes() for p in people]
    print(f"Python {sys.version.split()[0]}, numpy {np.__version__}; {k} people x {len(sites)} sites; one thread\n")
    print("| step (Python) | ms/person |\n|---|---:|")
    print(f"| opensourcegenome: zlib.decompress the byte array | {timed(lambda i: zlib.decompress(osgz[i]), k):.2f} |")
    print(f"| genobits zstd-3 file -> opensourcegenome bytes | {timed(lambda i: gb.Reader(gbz[i], sites).sample_cells(0, 0), k):.2f} |")
    print(f"| genobits zlib-6 file -> opensourcegenome bytes | {timed(lambda i: gb.Reader(gbzl[i], sites).sample_cells(0, 0), k):.2f} |")
    print(f"| genobits zstd-3 file -> word planes | {timed(lambda i: gb.Reader(gbz[i], sites).all_bits(0), k):.2f} |")
    print(f"| genobits zlib-6 file -> word planes | {timed(lambda i: gb.Reader(gbzl[i], sites).all_bits(0), k):.2f} |")
    cells = [gb.Reader(gbz[i], sites).sample_cells(0, 0) for i in range(k)]
    print(f"| genobits write, zlib-6 (from opensourcegenome bytes) | "
          f"{timed(lambda i: gb.write(sites, [gb.Sample('x')], [gb.Layer('calls', cells[i][None, :])], embed_sites=False), min(k, 30)):.2f} |")
    t = time.perf_counter()
    cohort = gb.Reader((d / "cohort.gb").read_bytes())
    bits_all = cohort.all_bits(0)
    tc = time.perf_counter() - t
    print(f"| genobits cohort file -> word planes, all {len(bits_all)} people | {tc / len(bits_all) * 1e3:.2f} (total {tc:.1f} s) |")
    bits = [gb.Reader(gbz[i], sites).all_bits(0)[0] for i in range(k)]
    t = time.perf_counter()
    pairs = gb.ibs_all_pairs(bits)
    ta = time.perf_counter() - t
    t = time.perf_counter()
    for i in range(20):
        gb.ibs(bits[i], bits[i + 1])
    t1 = (time.perf_counter() - t) / 20
    print(f"\n| all-pairs IBS (Python, numpy) | pairs | time | per pair |\n|---|---:|---:|---:|")
    print(f"| `ibs_all_pairs`, first {k} people | {len(pairs)} | {ta:.2f} s | {ta / len(pairs) * 1e6:.0f} µs |")
    print(f"| `ibs` one pair at a time | 20 | {t1 * 20:.3f} s | {t1 * 1e6:.0f} µs |")
    n = len(bits_all)
    print(f"| `ibs_all_pairs`, all {n} people (extrapolated) | {n * (n - 1) // 2} | {ta / len(pairs) * n * (n - 1) / 2:.0f} s | |")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 200)
