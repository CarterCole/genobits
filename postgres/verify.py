"""Check gb_genotypes() against the source bytes for some people and chromosomes.
   python3 postgres/verify.py <cohort_id> <source: extracted dir or .gb file> <sample,chrom> ...
Runs psql through PSQL (default: the genobits-pg container). Prints counts only."""
import os, shlex, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
import genobits as gb

PSQL = shlex.split(os.environ.get("PSQL", "docker exec -i genobits-pg psql -U postgres -d genobits -At -F,"))
cohort, src = int(sys.argv[1]), sys.argv[2]
if os.path.isdir(src):
    n = len(open(os.path.join(src, "samples.txt")).read().split())
    mat = np.fromfile(os.path.join(src, "matrix.u8"), np.uint8).reshape(-1, n)  # sites x people
    cell = lambda p, keys: mat[keys, p]
else:
    r = gb.Reader(open(src, "rb").read())
    cell = lambda p, keys: r.sample_cells(0, p)[keys]
bad = total = 0
for spec in sys.argv[3:]:
    p, chrom = map(int, spec.split(","))
    t = time.time()
    q = f"SELECT s.key, g.byte FROM gb_genotypes({cohort}::smallint, {p}, {chrom}::smallint, 0, 2147483647) g JOIN gb_site s ON s.cohort = {cohort} AND s.idx = g.idx"
    out = subprocess.run(PSQL + ["-c", q], capture_output=True, text=True, check=True).stdout.split()
    keys = np.array([int(l.split(",")[0]) for l in out])
    got = np.array([int(l.split(",")[1]) for l in out], np.uint8)
    want = cell(p, keys)
    nb = int((got != want).sum())
    bad += nb
    total += len(keys)
    print(f"person {p} chr{chrom}: {len(keys)} sites, {nb} mismatches, {time.time() - t:.2f}s")
print(f"total {total} calls, {bad} mismatches")
sys.exit(1 if bad else 0)
