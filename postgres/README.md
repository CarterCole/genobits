# genobits in PostgreSQL

Genotypes as bit-planes in plain PostgreSQL (17), with no extension beyond `btree_gist` from
contrib. Comparisons run as `&` and `bit_count()` on `bit varying`. Lookups and range scans use
ordinary indexes.

## Layout

- **`gb_site`:** a cohort's sites in genomic order. B-tree indexes on (cohort, chrom, pos) and
  on rsID.
- **`gb_tileinfo`:** tiles of up to 65,536 sites that never cross a chromosome. Each tile has a
  position range (`int4range`) with a GiST index, so a region is a run of tiles plus a bit mask
  where it cuts one.
- **`gb_tile`:** each person's calls in each tile, as three bit strings: `hom_a`, `het` and
  `hom_b`. A person also gets `hap1`, `phased`, `hemi` and `imputed` strings in a tile where
  they have any such call.
  - Comparing two people needs only the nine pairwise ANDs of those three strings. IBS0/1/2,
    the het counts and KING all come from those nine counts, with no NOT or XOR.
  - Anything the planes can't say is kept exactly in `gb_exception`, as the opensourcegenome
    byte.
- **`gb_site_calls`:** the same calls the other way round, one row per site with one bit per
  person. It serves allele counts and carrier lists without touching per-person rows.

## Use

```sql
SELECT * FROM gb_genotypes(1::smallint, 17, 19::smallint, 45400000, 45420000); -- a person's calls in a region
SELECT gb_genotype(2::smallint, 17, 429358);                                   -- one call by rsID
SELECT * FROM gb_ibs(1::smallint, 0, 1);                                       -- IBS0/1/2 + KING, all autosomes
SELECT * FROM gb_ibs(3::smallint, 0, 1, 22::smallint, 20000000, 25000000);     -- ... in a region
SELECT * FROM gb_matches(1::smallint, 0) LIMIT 20;                              -- closest relatives first
SELECT * FROM gb_kinship_pairs(2::smallint, ARRAY[0, 5, 17]);                    -- every pair in a group
SELECT * FROM gb_allele_counts(3::smallint, 22::smallint, 20000000, 21000000);  -- cohort B-allele counts
SELECT * FROM gb_carriers(2::smallint, 429358);                                -- who carries it
SELECT gb_borrow_rsids(1::smallint, 2::smallint);                              -- rsIDs by position from another cohort
```

## Loading

```
gbtool pgcopy <file.gb | extracted dir> <cohort id> <name> <copy dir>   # COPY files; GB_TILE_SITES (default 65536)
postgres/load.sh <copy dir>                                             # schema, COPY, indexes, functions
python3 postgres/verify.py <cohort id> <source> <person,chrom> ...      # gb_genotypes() against the source bytes
postgres/bench.sh                                                      # the timings below
```

By default `load.sh` and `bench.sh` use a local container. To use another server, set `PSQL`
to any psql command line. The container used here was started with:

```
docker run -d --name genobits-pg --cpus 8 --memory 12g --shm-size 2g -p 127.0.0.1:5434:5432 \
  -e POSTGRES_HOST_AUTH_METHOD=trust -e POSTGRES_DB=genobits -v genobits-pgdata:/var/lib/postgresql/data \
  postgres:17 -c shared_buffers=2GB -c work_mem=256MB -c max_parallel_workers_per_gather=8 \
  -c max_worker_processes=16 -c max_parallel_workers=8 -c default_toast_compression=lz4 -c synchronous_commit=off
```

It listens on 127.0.0.1 only and trusts local connections, so it is for local experiments, not
for anything shared.

## Measured (2026-12-10, this machine)

Three cohorts, each checked with `verify.py`:

- 1000G at the chip sites;
- openSNP's 506 people, exported read-only from opensourcegenome's `opensnp.db`;
- 1000G chr22 at every record.

`gb_genotypes()` returned every call exactly as the source bytes for every person and
chromosome checked. That covers 3.75M calls, including phased, X, Y, MT and unknown-chromosome
sites. For openSNP pairs, `gb_ibs()` counts matched the numpy module's exactly.

| cohort | people × sites | tiles | `gb_tile` | `gb_site_calls` | exceptions | COPY + load |
|---|---|---:|---:|---:|---:|---:|
| 1000G chip sites | 2,504 × 626,164 | 22 | 701 MB | 607 MB | 77,282 | 19 s |
| openSNP | 506 × 1,541,285 | 38 | 236 MB | 351 MB | 216,737 | 13 s |
| 1000G chr22, every record | 2,504 × 1,103,547 | 17 | 640 MB | 1,069 MB | 873,665 | 37 s |

- **Per-person size:** TOAST compresses with lz4, not zstd. That gives 280 KB a person at the
  chip sites, against 107 KB in a genobits zstd file and 265 KB as opensourcegenome's zlib'd
  bytes.
- **Site table:** `gb_site_calls` is the same data again, one row per site, for cohort-wide
  queries.
- **Database:** 5.2 GB in all, including indexes.

**Timings.** In ms, from the 2nd and 3rd of three runs. The container had 8 CPUs, and the
laptop's load average was about 6. A rerun under a load of 20-34 (other projects' jobs) was
about 1.5-2.5× slower throughout.

| query | ms |
|---|---:|
| one call by position (1000G chip) | 0.3 |
| one call by rsID (1000G chr22; openSNP rs429358) | 0.3 |
| a person's calls in 1 Mb (22k sites, chr22 all records) | 11 |
| a person's calls on all of chr22 (1.1M sites) | 730 |
| a pair's IBS0/1/2 + KING, all autosomes: 1000G chip / chr22 all / openSNP | 1.2 / 1.6 / 2.0 |
| a pair's IBS + KING in 22:20-25 Mb (region mask) | 1.1 |
| one person against everyone: 1000G chip (2,503) | 255 |
| one person against everyone: 1000G chr22, every record (2,503) | 427 |
| one person against everyone in 22:20-25 Mb | 485 |
| one person against everyone: openSNP (505) | 125 |
| B-allele counts at every site in 1 Mb, 2,504 people | 11 |
| carriers at one site: 1000G chr22 / openSNP | 0.8 / 0.5 |
| all pairs among 200 people (19,900 pairs): 1000G chip / openSNP | 13,300 / 28,800 |

**Against the other implementations, on the 1000G chip sites:**

| work | PostgreSQL (8 workers) | numpy (1 thread) | Rust (8 threads) |
|---|---:|---:|---:|
| one pair | 1.2 ms | 0.13 ms | about 0.03 ms (one thread) |
| one against 2,503 | 255 ms | about 320 ms | about 9 ms |
| 19,900 pairs | 13.3 s | about 2.5 s | 0.09 s |

**Where the time goes:**

- **Lookups and ranges are fast.** They are index scans plus `get_bit` on one de-TOASTed
  substring.
- **Comparisons cost about 1 µs per 1,000 sites per pair on one core.** Every `&` on
  `bit varying` loops over bytes and allocates a new value. A stored string is de-TOASTed
  (lz4) again at every use.
- **Parallel workers help when the planner uses them.** It prices a scan by its rows, not by
  the bit work in each row. The comparison functions therefore set
  `parallel_setup_cost = 0`, and the region form still runs serially.

**What changed along the way:**

- **Region masks:** finding a region's first and last site with `ORDER BY pos LIMIT 1` instead
  of `min(idx)` made region pairs about 200× faster (208 ms → 1.1 ms).
- **Decoding:** decoding before the join to exceptions stopped a 300 MB sort spilling to disk.
  A 1 Mb read went from 205 ms to 11 ms, and a whole chromosome from 140 s to 0.73 s.
- **Planes:** storing hom_a/het/hom_b instead of alt1/alt2/called halved the bit operations
  per comparison.
- **Parallelism:** one person against everyone on chr22 went from 5.0 s to 0.43 s.

**Not tried:**

- **A compiled extension:** pgrx in Rust, or C, taking the planes as `bytea` and doing the nine
  AND+popcounts over u64 words in one call. That should bring comparisons near the Rust
  figures, around 20-50× faster than now. It needs pgrx and Postgres headers installed (or a
  build container), so it waits for an OK.
- **Smaller tiles:** these would let rows stay inline without TOAST.
- **Partitioning `gb_tile` by cohort.**
- **The rest of the genome:** loading all of 1000G (81M sites) would be about 50 GB at these
  rates.
