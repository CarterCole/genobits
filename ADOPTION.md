# Adopting genobits

**opensourcegenome has taken it up**, on its branch `genobits-storage` (not merged, not
pushed), in the worktree `../opensourcegenome-genobits`. That branch covers suggested steps 1-4
below plus the cohort files of step 6; see "Where opensourcegenome stands" at the end of its
section. rimpute has not been changed. This is how each takes the format up, in the order that
keeps every step reversible.

## opensourcegenome (Python)

What it stores today: one zlib'd byte per site per person in `sample_genotypes.data`, indexed
by `site.id`; ref/alt on `site`; single-site imputed values in `imputed_call`.

### 1. Dependency

Vendor `python/genobits/__init__.py` (one file, numpy only) or depend on this repository's
`python/` package. opensourcegenome has no numpy today, so that is the one new dependency
(`numpy>=2.0`, for `numpy.bitwise_count`). Its virtualenv runs Python 3.12, which has no
`compression.zstd`: write with `codec="zlib"` (the Python writer's default). zlib costs about 7%
more space than zstd here and is readable everywhere. Moving to Python 3.14, or adding
`zstandard`, makes zstd available to read and write.

### 2. One shared site table

Build a genobits `SiteTable` from the `site` table in `site.id` order, with `key` = `site.id`
and `rsid` filled. Measured on the live database, id order compresses 21% better than genomic
order: 98 KB a person against 124 KB with zlib. opensourcegenome's own zlib'd bytes are 7%
better in id order too. Region reads then touch every tile, but a person is only 11 tiles of
64k sites. Alleles:

- A is `site.ref` and the A-is-reference bit is set, where a single-base reference is known.
- B is the most common other allele the stored samples carry, else the first listed alternate.
- Where no reference is known (indel probes, 13,679 sites today), A and B are the two alleles
  seen most. The bit stays clear, and IBS, kinship and Mendel checks still work.

`python/bench_osg.py` has a working `site_table()` that does exactly this, read-only.

Store the serialised table once, for example in a `genobits_site_table(hash BLOB PRIMARY KEY,
data BLOB)` row, or as a standalone site-table file. Every sample blob then carries only the
16-byte hash.

When the site table changes (a new chip adds sites, or `fill_reference` sets a ref), the hash
changes and the samples must be re-encoded against the new table. That means decode with the
old table, re-encode with the new, a few milliseconds a person. A new person who carries a
third allele at an existing site does *not* force this: the call becomes an exception.

### 3. Storage swap behind `load()` / `save_genotypes()`

Add a column, `sample_genotypes.format` (`'bytes-zlib'` for today's blobs, `'genobits1'`), or
a parallel table, and change only the two storage functions:

```python
# save_genotypes(conn, sample_id, geno: bytearray)
cells = np.zeros(len(sites), np.uint8)
ok = sites.key < len(geno)
cells[ok] = np.frombuffer(geno, np.uint8)[sites.key[ok]]
blob = gb.write(sites, [gb.Sample(str(sample_id))], [gb.Layer("calls", cells[None, :])],
                codec="zlib", embed_sites=False)

# load(conn, name) -> Sample(genotypes=bytearray)
r = gb.Reader(blob, sites)
cells = r.sample_cells("calls", 0)
geno = np.zeros(n_sites_column, np.uint8)       # sample_genotypes.n_sites keeps the old length
ok = sites.key < len(geno)
geno[sites.key[ok]] = cells[ok]
```

Every byte value round-trips, including the imputed bit 7 that `load()` blanks unless asked,
so `Sample.genotypes` and every reader of it stay unchanged. `bench_osg.py` checks this
byte-for-byte on the live database: exact for all 5 people.

### 4. Comparisons on words

Where a loop decodes bytes site by site, read planes instead:

| today | with genobits |
|---|---|
| `relate.compare`: per-site IBS states, then runs | `gb.ibs()` for kinship / IBS0 share; `gb.ibs0_sites()` gives the opposite-homozygote sites a word at a time, and segments are the runs between them |
| `common._ibs`: observed IBS over sampled sites | `gb.ibs()` on planes restricted with `gb.restrict(bits, mask)` to the sampled sites |
| `relate._mendel`, `impute.check_mendelian` | `gb.mendel(child, mother, father)` on autosomes (`gb.autosomal_mask`) |
| `cohort.infer_trios` over all pairs | `gb.ibs_all_pairs()` once, then `gb.king()` per pair |
| GWAS dosage sums | `gb.dosage_sum()`, at sites where A is the reference |

Keep the byte paths for anything that needs the actual letters (reports, `describe`, `to_calls`).

### 5. Imputed values

Keep `imputed_call` as it is. Its rows carry method, run, INFO and the reason for each value,
and there are only ~211k of them. For whole-genome imputation runs (Beagle output over millions
of sites), store each run as a layer named `imputed:<method>` (kind 1) in its own file. Use
8-bit dosages (1 - r² about 1e-4) and 8-bit probabilities. Use 4-bit dosages only where about
1% of r² can be given up (see README). Measured calls and imputed values stay in separate
layers, as opensourcegenome requires.

### 6. Cohorts

For `opensnp.db` and 1000 Genomes baselines, write one site-major cohort file (`layout=SITE_MAJOR`,
`tile_sites=4096`, `tile_samples` = everyone) instead of a blob per person. It is smaller, and
`all_bits()` gives everyone's planes in one pass for all-pairs work.

### Suggested order

1. Vendor the module and add numpy.
2. Write the site table.
3. Double-write (old blob plus genobits) and compare with `bench_osg.py`'s round trip on every
   import.
4. Switch `load()`.
5. Move comparisons to words.
6. Drop the old blobs.

### Where opensourcegenome stands

Branch `genobits-storage`, commits `eb74f79` and `9e522ac`:

- `src/opensourcegenome/genobits.py` is a vendored copy of `python/genobits`; numpy>=2.0 is
  added with uv.
- `src/opensourcegenome/packed.py` keeps a genobits copy of each sample in `sample_genobits`,
  written against a site table in `genobits_sites` (site-id order, key = `site.id`).
  `save_genotypes()` double-writes; `load()` reads the copy and falls back to the zlib'd
  bytes.
- Triggers drop a copy when its sample is deleted or its bytes are rewritten by code that does
  not know about copies. Deleting a DNA file rebuilds the site table from the people left,
  since allele choices at no-reference sites come from people's calls.
- `osg genobits sync|check|stats|kinship|cohort`: kinship is all-pairs KING on words.
- Tests: `tests/test_packed.py` (6 tests). The full suite passes (468 + the new ones).

Not done yet: steps 5 and 6. `relate.compare()` still walks bytes (its segment logic needs
per-site order, which `gb.ibs0_sites` can feed). The old blobs stay until Carter drops them.

## rimpute (Rust)

rimpute keeps reference panels in `.rref`, its own block format: distinct haplotype sequences
per block plus minority-allele carriers, as in Beagle's bref3. For a reference panel, that
beats genobits' site-major tiles, which do not dedupe haplotypes. So `.rref` should stay the
panel format. genobits fits at the two ends of a run instead.

### 1. Targets in: read genobits instead of VCF

Add `genobits = { path = "../genobits/crates/genobits" }`, or a git dependency on the CarterCole
repository once it exists. A target reader can build rimpute's `RawRecord`s from a genobits file
without going through VCF text:

```rust
let r = genobits::Reader::new(std::fs::read(path)?)?;      // embedded or attached site table
let sites = r.sites()?;
let layer = r.layer("calls").unwrap();
// per site: REF/ALT letters from sites.a(s)/sites.b(s) when sites.a_is_ref(s), else skip or
// align as unknown-strand; per sample: r.sample_bytes / range_bytes give the cell bytes,
// whose H1/H2 (phased) or B count (unphased) map onto rimpute's allele pairs.
```

`target::align` keeps doing the strand and swap work, since the site table carries the
alleles. Exceptions (third alleles) arrive as bytes with letters, and `align` already reports
such sites as `AlleleMismatch`.

### 2. Results out: an imputed layer

Write the imputed output as a genobits file next to (or instead of) the VCF:

- the best-guess calls as a `calls`-shaped byte matrix with the phased bit, and the imputed bit
  set (H1/H2 then carry the haplotypes);
- `DS` as an 8-bit dosage plane;
- the probability of the called genotype (`max(GP)`) as PROB8;
- the layer name `imputed:rimpute`, kind 1.

`Writer::build_tile` plus `pack` can run per window on rimpute's rayon pool, and then
`put_packed` places the tiles. Per-site DR2/AF stay in rimpute's own outputs, or go in a small
side table: genobits has no per-site INFO.

On the synthetic dosages measured here (README), 8-bit dosages compress to 0.1-0.5 bytes each
with zstd. That is not compared with bgzipped `DS:GP` VCF fields, which was not measured.

### 3. Evaluation

`eval.rs` scores imputed dosages against truth per marker. Concordance and IBS checks between
a run's calls and truth (or between runs) become `genobits::ops::ibs` over planes, and for
truth sets kept as genobits files, loading is a word copy, not a VCF parse.

### What not to change

The HMM, PBWT and panel code. genobits is a storage and comparison format, not an imputation
data structure.
