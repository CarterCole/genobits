# genobits

Genotypes as packed bit-planes. Each person's calls at n sites become two 1-bit planes, H1 and
H2, plus side planes only where a tile needs them:

- **H1 and H2:** for phased calls, the two haplotypes; for unphased calls, "carries B" and
  "carries two B".
- **Side planes:** missing, phased, hemizygous and imputed.

Comparing people is AND/XOR/popcount over 64-bit words. Anything the planes cannot say goes in
a sparse exception list, so every opensourcegenome genotype byte round-trips exactly,
including third alleles, unknown references and arbitrary bytes.

- [SPEC.md](SPEC.md): the file format, version 1.
- [ADOPTION.md](ADOPTION.md): how opensourcegenome and rimpute would take it up.
- `crates/genobits`: the Rust crate (reader, writer, word operations). Dependencies: flate2
  (zlib-rs backend), zstd, sha2, crc32fast.
- `python/genobits`: a reader and writer in pure Python with numpy, plus the same word
  operations through `numpy.bitwise_count`.
- `postgres/`: the same bit-planes in PostgreSQL. It covers IBS/KING, matches, genotype
  lookups by rsID or position, region scans through a GiST range index, and cohort allele counts,
  all in SQL. See [postgres/README.md](postgres/README.md) for the measurements.
- `crates/gbtool`: 1000 Genomes extraction, the format measurements, and the benchmark below.

## Use

```rust
use genobits::{file::CALLS, ops, Reader, Writer, WriterOptions};

let mut w = Writer::new(sites, samples, WriterOptions::default())?; // sample-major, 64k tiles, zstd-3
let calls = w.add_layer("calls", CALLS);
w.write_layer(calls, &cells, None, None);           // cells: sample-major opensourcegenome bytes
let bytes = w.finish();

let r = Reader::new(&bytes[..])?;
let people = r.all_bits(calls)?;                     // planes for word operations
let k = ops::ibs(&people[0], &people[1]).king();
let (errors, checked) = ops::mendel(&people[2], &people[0], &people[1]);
```

```python
import genobits as gb
f = gb.write(sites, [gb.Sample("me")], [gb.Layer("calls", cells[None, :])])   # zlib by default
r = gb.Reader(f)
cells = r.sample_cells("calls", 0)                    # opensourcegenome bytes again
bits = r.all_bits("calls")
gb.king(gb.ibs(bits[0], bits[1]))
```

Tests: `cargo test` (14 tests) and `python3 -m unittest discover -s python/tests` (10 tests).
They cover:

- every byte value against every allele pair;
- every layout × tile shape × codec;
- phased, imputed, hemizygous, indel, multi-allelic and no-reference calls;
- 8- and 4-bit dosages, regions, shared site tables and damaged files;
- IBS, KING, IBS0 sites, Mendel and dosage sums against naive per-site counts.

`testdata/` holds synthetic files each side wrote for the other. Regenerate them with
`GENOBITS_WRITE_FIXTURES=1` on both test commands; each side then reads the other's files and
checks them byte for byte.

## How the format was chosen

Every number below was measured on this machine. The data was 1000 Genomes Phase 3 at the
626,164 sites that opensourcegenome's chips share with it (chr1-22), 100 people unless stated,
with sizes as mean bytes a person. Load-free timings were never available; see the benchmark
below.

**2-bit codes against ref/alt, as planes or interleaved** (unphased calls, 64k-site tiles):

| form | zlib-6 | zstd-3 | bits/site (zstd) |
|---|---:|---:|---:|
| opensourcegenome byte/site (today) | 246,533 | 257,198 | 3.29 |
| 2-bit codes, PLINK `.bed` order, missing in-code | 98,249 | 97,227 | 1.24 |
| H1/H2 as two separate planes + side planes | 112,287 | 108,425 | 1.39 |
| **H1/H2 interleaved as 2-bit codes + side planes** | 99,756 | **93,021** | **1.19** |

On chr22 at every site, the same three forms were 63.5k / 70.4k / 67.6k with zlib and zstd
(2-bit, planes, interleaved).

**Phase:**

| form | zstd-3 |
|---|---:|
| first try: ALT1/ALT2 planes + a HAP1B plane | 147,097 |
| H1/H2 as haplotypes, interleaved (kept) | 106,252 |

H1/H2 carry phase for +14% over unphased instead of +58%, because haplotypes compress better
than "which haplotype has the het".

**Tile size** (unphased, interleaved, zstd-3):

| sites per tile | 4k | 16k | 64k | 256k | one tile |
|---|---:|---:|---:|---:|---:|
| bytes/person | 106,310 | 97,581 | 93,021 | 92,975 | 97,483 |

64k is the default.

**Missing calls** (zstd-3, with missingness injected into real calls):

| missingness | MISS plane | run-length list instead |
|---|---:|---:|
| 0.1% | 111,089 | 109,735 |
| 1% | 120,885 | 118,514 |
| 1% + 20 runs | 116,821 | 114,466 |
| 5% | 136,181 | 140,541 |

The two are within 2% of each other, so the plane stays: it is already a word mask.

**Compressor:** zstd-3 beats zlib-6 by 3-7% on chip-site data. On chr22 at every site, zlib is
3% smaller per person. zstd-19 saves another 4-23% at much slower writing. Writers default to
zstd-3 in Rust and zlib-6 in Python, because Python before 3.14 has no zstd in its standard
library. Both read both.

**Sample-major against site-major, and a shared site table:**

| layout (phased, zstd-3) | tile (sites × people) | bytes/person |
|---|---|---:|
| sample-major, one person per file | 65,536 × 1 | 106,257 |
| sample-major | 65,536 × 64 | 97,695 |
| sample-major | 16,384 × 2,504 | 88,359 |
| **site-major** | **4,096 × 2,504** | **67,875** |
| site-major, H1/H2 as two planes | 4,096 × 2,504 | 69,398 |
| site-major | 16,384 × 2,504 | 67,972 |
| site-major | 65,536 × 256 | 70,189 |

- **Per-person files:** a person's own file is sample-major and region-chunked by tile.
- **Cohorts:** a cohort is smallest site-major, where each row is one site across everyone, so
  rare variants are mostly zero words. On chr22 at every site that is 20 KB a person against
  89 KB.
- **Shared site table:** stored once (2.4 MB for the chip sites, 3.4-6.4 bytes a site) and named
  by hash, so per-person files do not repeat it.

**Quantised dosages:** exact dosages were synthesised as w·g + (1−w)·2f. Here g is a person's
real 1000G genotype, f the site's frequency, and w a per-site quality times a per-person
certainty. That gives 20,000 sites × 2,504 people.

| MAF | 1 − r²(exact, 8-bit) | 1 − r²(exact, 4-bit) | r²(truth, exact) | r²(truth, 4-bit) |
|---|---:|---:|---:|---:|
| < 0.01 | 5.4e-4 | 3.1e-3 | 0.971 | 0.968 |
| 0.01-0.05 | 2.6e-4 | 5.0e-3 | 0.968 | 0.966 |
| 0.05-0.2 | 5.9e-5 | 1.3e-2 | 0.968 | 0.954 |
| 0.2-0.5 | 2.6e-5 | 6.7e-3 | 0.968 | 0.961 |

- **Real dosages:** on opensourcegenome's real `imputed_call` dosages (211,070 values, 91% of
  them exactly 0, 1 or 2), 1 − r² is 1.0e-6 at 8 bits and 1.9e-4 at 4 bits.
- **Size:** zstd-3 stores a dosage in 0.46 bytes at 8 bits and 0.20 at 4 bits, against 3.46 as
  f32, on chip sites. On chr22, where most sites are rare, the figures are 0.11 and 0.05.
- **Verdict:** 8-bit is effectively lossless. 4-bit gives up about 1% of r² on common variants.

## Benchmark

**Setup:**

- **Machine:** Apple M4 Max, 16 cores, 64 GB, macOS 27.2.1, Rust 1.100, Python 3.15.2,
  numpy 2.5.5. 8 threads and `nice -n 10`.
- **Load:** every timing was taken under heavy load from other jobs, with load averages of
  150-290 on 16 cores (a Beagle batch, an image pipeline and a Rust build). Absolute times are
  pessimistic and noisy, by up to about 2× between runs. Ratios within one table were measured
  minutes apart and are the trustworthy part.
- **Sizes:** sizes are exact.

**What ran on what:**

- **Synthetic:** 1,000 people × 689,210 sites from `genobits::synth`. It has every case: about
  24% of people phased, 3% missing, male X/Y and MT hemizygous calls, indels, third alleles,
  no-reference sites and some arbitrary bytes. Its genotypes are independent between sites, so
  there is no LD, which makes it the worst case for compression.
- **1000 Genomes, chip sites:** 2,504 people × 626,164 sites, the chr1-22 sites
  opensourcegenome's chips share with Phase 3. The local 1000G copy has no X/Y/MT VCFs, so the
  chip's other 63k sites are absent. All calls are phased; there is no missingness.
- **1000 Genomes chr22:** 2,504 people × 1,102,381 sites, every record on the chromosome. At a
  position with several records, the first biallelic SNV is kept.

### Size per person (mean over every person)

| data | opensourcegenome zlib-6 | genobits per-person, zstd-3 | genobits per-person, zlib-6 | genobits cohort file, site-major |
|---|---:|---:|---:|---:|
| synthetic, chip-sized | 317,262 | 130,316 (2.43×) | 132,947 (2.39×) | 126,650 (2.51×) |
| 1000G chip sites, phased | 264,508 | 106,682 (2.48×) | 109,751 (2.41×) | 68,858 (3.84×) |
| 1000G chip sites, phase dropped | 245,788 | 93,460 (2.63×) | 96,439 (2.55×) | |
| 1000G chr22, every site, phased | 397,780 | 77,152 (5.16×) | 74,742 (5.32×) | **16,126 (24.7×)** |
| opensourcegenome's 5 family genomes (`genome.db`, read-only) | 257,757 (stored) | 95,252 (2.71×) | 98,239 (2.62×) | |

- **Family genomes:** this line comes from `python/bench_osg.py`, in opensourcegenome's site-id
  order. That order beat genomic order by 21% on this data; see ADOPTION.md. Every family
  array round-tripped byte for byte. The script printed only aggregates.
- **Site table:** the shared site table is stored once and not counted per person: 2.4 MB for
  the chip sites, 3.7 MB for chr22.

### Decode time per person (Rust, one thread, mean of 200)

| step (ms) | synthetic | 1000G chip | 1000G chr22 |
|---|---:|---:|---:|
| opensourcegenome: zlib-decompress the byte array | 2.14 | 1.11 | 2.35 |
| opensourcegenome bytes → word planes | 3.27 | 3.98 | 6.11 |
| genobits zstd-3 file → opensourcegenome bytes | 2.21 | 1.91 | 4.36 |
| **genobits zstd-3 file → word planes** | **0.44** | **0.36** | **0.43** |
| genobits zlib-6 file → word planes | 0.99 | 1.33 | 0.70 |
| genobits cohort file → word planes (per person, everyone at once) | 0.71 | 0.46 | 0.85 |

Planes come straight out of a genobits file 3-14× faster than opensourcegenome's bytes can even
be decompressed into planes. Getting the bytes back costs about what zlib does.

### All-pairs IBS (IBS0/1/2 and heterozygote counts, so KING kinship too), Rust, 8 threads

| data | pairs | genobits planes | byte/site lookup table | speed-up |
|---|---:|---:|---:|---:|
| synthetic (1,000 people) | 499,500 | 1.37 s | 132 s (extrapolated) | 96× |
| 1000G chip sites (2,504) | 3,133,756 | 10.6 s | 849 s (extrapolated) | 80× |
| 1000G chr22, every site (2,504) | 3,133,756 | 17.0 s | 1,617 s (extrapolated) | 95× |

- **Baseline:** a 64k-entry table indexed by both people's bytes, which is the fastest
  byte-per-site method we know. It was timed on 19,900 pairs and extrapolated.
- **Kernel:** the planes kernel blocks 32 people × 512 words to stay in cache.
- **Check:** 12 and 19 pairs in 1000G come out first-degree or closer (KING > 0.177), in line
  with the known related pairs in Phase 3.

### Python (numpy only, one thread, 1000G chip sites, 200 people)

| step | ms/person |
|---|---:|
| opensourcegenome: `zlib.decompress` | 0.76 |
| genobits zstd-3 file → opensourcegenome bytes | 6.48 |
| genobits zstd-3 file → word planes | 3.10 |
| genobits zlib-6 file → word planes | 3.31 |
| genobits write (zlib-6) | 16.5 |
| cohort file → word planes, all 2,504 people | 2.62 (6.6 s total) |
| IBS, one pair | 0.13 |
| all-pairs IBS, 2,504 people (extrapolated) | 394 s total |

- **Per person:** the Python reader is fast enough for opensourcegenome's use: 5 people, and a
  person decodes in milliseconds.
- **Cohorts:** at cohort scale, all-pairs IBS is about 37× faster in Rust (10.6 s against
  394 s).
- **PyO3:** bindings would pay only for all-pairs work over hundreds to thousands of people,
  such as openSNP or 1000G baselines. They were not built, since maturin was not installed
  without asking.

## Applied: opensourcegenome, openSNP and all of 1000 Genomes

On 2026-12-10, measured on this machine, at load averages of 20-90.

**opensourcegenome** stores every sample as genobits too, on its branch `genobits-storage`
(see ADOPTION.md). Both databases were backed up to `data/backup/*.pre-genobits.db` first, then
synced. Every copy was checked to decode to its byte array exactly. Only aggregates were
printed.

| database | people | zlib'd byte arrays | genobits copies (zlib-6) | ratio | shared site table |
|---|---:|---:|---:|---:|---:|
| `genome.db` (family) | 5 | 1,288,787 | 495,980 | 2.60× | 5.6 MB |
| `opensnp.db` | 506 | 211,672,875 | 137,068,148 | 1.54× | 13.0 MB |

- **Why openSNP gains less:** openSNP pools many chips into one table of 1.54M sites. A person
  is uncalled at about 42% of them, and those calls follow chip layouts the planes cannot
  predict.
- **Site order:** genomic order was worse here too (440k against 343k a person), and exceptions
  are rare (652 a person).
- **Timings:** writing all 506 copies took 32 s, and checking them 10 s. All-pairs KING over
  127,765 pairs took 36 s in numpy.

**1000 Genomes Phase 3, every record** (`gbtool encode`, chr1-22, 2,504 people):

- **Output:** one site-major file per chromosome, with tiles of 4,096 sites × everyone, zstd-3,
  in `opensourcegenome/data/genobits/1000g/chrN.gb`.
- **Size:** 81,271,770 sites in 2.62 GB, against 16.6 GB of VCF.gz, which is 6.3×. That is
  1.05 MB a person for the whole autosomal genome.
- **Time:** 8 minutes for all 22 chromosomes with 8 threads.
- **Per chromosome:** 4.7-5.6× smaller than the VCF.gz. chr1 is 220 MB and chr22 43 MB.
- **zlib instead:** zlib-6 makes these files 38% larger and zlib-9 makes them 26% larger. zstd
  is worth keeping for cohorts.

Every record became a site, in file order, with the record's index as its key:

- **Indels:** coded D/I, as opensourcegenome codes them.
- **Multi-allelic records:** calls on a second alternate are kept exactly as exceptions. There
  are 0.5% such records, 6,348 on chr22.
- **Same-code records:** about 0.1% of records (1,127 on chr22) have a first alternate whose
  code equals the reference's, such as MNPs and some structural variants. opensourcegenome's
  allele codes cannot tell those alleles apart. The genobits file keeps the bytes exactly; the
  loss is in the coding.
- **Allele text:** the full REF/ALT text stays in the VCFs, reachable through the key.

**Checks:**

- **During encoding:** every tile was decoded and compared with its calls before it was
  written.
- **Against the VCFs:** a separate plain-Python checker read the VCF with `gzip` and its own GT
  parser. The checker confirmed one site per record. Against the numpy reader's output it
  found:
  - chr22: 15,640 biallelic SNV records × 2,504 people, 0 mismatches;
  - chr1: 10,983 records, sampled every 997th plus the last 5,000, × 2,504 people, 0 mismatches.

### Reproduce

```
cargo build --release -p gbtool
gbtool extract <dir> <sites.tsv> ALL.chr{1..22}.phase3.vcf.gz   # sites.tsv: id, chrom, pos (opensourcegenome's site table)
gbtool extract <dir22> all ALL.chr22.phase3.vcf.gz
gbtool encode <out_dir> ALL.chr{1..22}.phase3.vcf.gz                 # whole VCFs -> site-major cohort files (GB_CODEC=zlib, GB_LEVEL, GB_TILE_SITES)
gbtool measure <dir> 100                                         # the format-choice tables
gbtool bench synth:1000:689210 "Synthetic"                       # the benchmark tables
gbtool bench <dir> "1000G chip sites" <out>
python3 python/bench_py.py <out>                                 # Python timings
python3 python/bench_osg.py path/to/genome.db                   # read-only, aggregates only
```

Extraction parses BGZF blocks in parallel. All 22 chromosomes at the chip sites took about
100 s under load.

## Not tried

- **Not built:** PyO3 bindings (they need maturin, which needs your OK) and rimpute adoption.
  rimpute is untouched; see ADOPTION.md.
- **Not measured:** bgzipped VCF `DS:GP` against dosage planes, and BGEN or PLINK2 `.pgen` for
  comparison.
- **Data gaps:** X/Y/MT from 1000G, because those VCFs are not on disk. Hemizygous calls were
  tested only on synthetic data and the family's own X/Y/MT.
- **Not attempted:**
  - haplotype de-duplication per block, as in bref3 or rimpute's `.rref`, which should shrink
    reference panels well below site-major tiles;
  - delta-coding positions in the site table;
  - SIMD beyond what the compiler does;
  - memory-mapped reading of large cohort files, since the reader takes any `AsRef<[u8]>`, an
    mmap included, but this was not benchmarked;
  - a Python environment without zstd (Python 3.12 + numpy). That path only skips zstd
    fixtures and raises a clear error, but it was not run here.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
