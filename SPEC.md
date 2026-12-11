# genobits file format, version 1

A genobits file holds genotype calls for some people at some sites as bit-planes, so the common
comparisons (IBS, kinship, Mendel checks, dosage sums) are AND/XOR/popcount over 64-bit words.
Every cell is an opensourcegenome genotype byte, and every byte value round-trips exactly.

All integers are little-endian. Offsets are from the start of the file. "Words" are u64.

## 1. Cells: opensourcegenome genotype bytes

```
bit 7     imputed
bit 6     phased (allele 1 / allele 2 are haplotype 1 / haplotype 2)
bits 3-5  allele 1 code
bits 0-2  allele 2 code  (0 with allele 1 set = hemizygous: male X/Y, MT)
```

Allele codes: 0 none, 1 A, 2 C, 3 G, 4 T, 5 D (deletion / shorter), 6 I (insertion / longer),
7 other. Byte 0 is no call. Writers take bytes as given; readers return the same bytes.

## 2. File layout

```
header   16 bytes   "GENOBITS" (8 bytes), version u8 = 1, 7 zero bytes
blocks   ...        compressed site table and tiles, at the offsets the index gives
index    ...        uncompressed, section 5
footer   24 bytes   index offset u64, index length u32, CRC-32 of the index u32, "GENOBEND"
```

A reader checks the magic, the version byte (refuse any version it does not know), the footer
magic and the index CRC. Blocks may be anywhere between header and index, in any order.

A **block reference** is 21 bytes: offset u64, compressed length u32, uncompressed length u32,
codec u8, CRC-32 of the uncompressed bytes u32. Codecs: 0 none, 1 zlib (RFC 1950 stream, what
Python's `zlib.decompress` reads), 2 zstd (one frame). CRC-32 is the zlib/IEEE polynomial.

## 3. Site table

Every site has a chromosome, a position, and two allele codes A and B (section 1's codes). A
call's genotype is read as a count of B alleles. Bit 6 of the allele byte says A is the genomic
reference, so the count is the alternate-allele dosage; when clear, A and B are only the two
alleles chosen for the site (for example the two seen most at a site with no known reference),
and the count still serves IBS, kinship and Mendel checks, which need no reference. Calls
carrying any other allele are kept as exceptions (section 4.4).

Uncompressed payload:

```
n            u32
columns      u8      bit 0: rsid column present, bit 1: key column present
reserved     3 bytes zero
chrom        u8[n]   1-22, 23 X, 24 Y, 25 XY (pseudo-autosomal), 26 MT, 0 unknown
alleles      u8[n]   bits 0-2 A, bits 3-5 B, bit 6 A is the reference, bit 7 zero
pos          u32[n]  1-based position (build is the caller's business; opensourcegenome: GRCh37)
rsid         u32[n]  if present; 0 = none
key          u32[n]  if present: the caller's own id for the site (opensourcegenome: site.id)
```

The **site table hash** is the first 16 bytes of SHA-256 of this payload. A file embeds its
site table as a block, or stores only the hash so that many files share one table kept
elsewhere (a standalone site-table file is a genobits file with no samples and the table
embedded). A reader given a shared table must check its hash and length against the index.

Sites may be in any order. Region reads find a region's sites from the table, so they are
cheapest when sites are sorted by chromosome and position. Sorting is not always smallest:
opensourcegenome's site-id order compresses better on its own data (README.md).

## 4. Tiles

A layer's calls form a matrix of samples × sites, cut into a grid of tiles: tile (st, ss)
covers sites `[st·T_sites, min((st+1)·T_sites, n_sites))` and samples
`[ss·T_samples, min((ss+1)·T_samples, n_samples))`. `T_sites` is a multiple of 64. A tile the
index does not list is all no-call.

Inside a tile, cells are a `rows × cols` matrix: rows are samples and columns sites in a
**sample-major** file (layout 0); rows are sites and columns samples in a **site-major** file
(layout 1). The cell index is `row · cols + col`. A **plane** is one bit per cell, stored row
by row, each row `wpr = ceil(cols / 64)` words, cell `col` in bit `col mod 64` of word
`col div 64`; padding bits are zero.

### 4.1 Planes

| id | name | set when |
|---:|---|---|
| 0 | H1 | phased: haplotype 1 carries B; unphased: the call carries at least one B; hemizygous B |
| 1 | H2 | phased: haplotype 2 carries B; unphased: the call carries two B; hemizygous B |
| 2 | MISS | no call, or the cell is an exception |
| 3 | PHASED | the call is phased |
| 4 | HEMI | the call has one allele |
| 5 | IMPUTED | the byte's imputed bit (bit 7) is set |

So for every call the count of B alleles is H1 + H2, "carries B" is `H1 | H2` and "two B" is
`H1 & H2`; an unphased heterozygote is H1 = 1, H2 = 0.

### 4.2 Decoding a cell

With the site's alleles A and B, a cell's plane bits give its byte:

1. MISS set: 0 (then exceptions, 4.4, overwrite).
2. imp = 0x80 if IMPUTED else 0.
3. HEMI: `(H1 ? B : A) << 3 | imp`.
4. PHASED: `(H1 ? B : A) << 3 | (H2 ? B : A) | 0x40 | imp`.
5. Otherwise: H1 = H2 = 0 gives (A, A); H1 = H2 = 1 gives (B, B); any other gives
   (min(A, B), max(A, B)). Byte `x << 3 | y | imp`.

### 4.3 Encoding a cell

A writer sets the bits that decode (4.2) to exactly the cell's byte, if any do; otherwise the
cell is an exception. The reference rule: byte 0 is MISS. Else with a1, a2 the allele codes:
a1 = 0 is an exception; a2 = 0 (hemizygous) with the phased bit set, or with a1 neither A nor
B, is an exception, else HEMI and, if a1 is B (and not A), H1 and H2. A diploid call whose
alleles are not both A or B is an exception; phased, it sets PHASED, H1 if a1 is B, H2 if a2
is B; unphased, H1 if it carries at least one B, H2 if two (an allele equal to A counts as A).
IMPUTED copies bit 7. If the result does not decode back to the byte (an unphased call with
unsorted alleles, say), the cell is an exception. Readers do not depend on which choice a
writer made, only on 4.2.

### 4.4 Exceptions

Cells the planes cannot describe (a third allele, a site's alleles unknown, bytes
opensourcegenome would not write) are listed with their byte, and their MISS bit is set so word
operations skip them.

### 4.5 Tile payload (uncompressed)

```
mask      u16   bits 0-5: planes present; bit 8 DOSE8; bit 9 DOSE4 (not with DOSE8); bit 10 PROB8
flags     u16   bit 0 PAIR: H1 and H2 are stored interleaved (requires mask bits 0 and 1 both set)
rows      u32
cols      u32
pair      if PAIR: rows × 2·wpr words. Row r's cells as 2-bit codes, cell k at bits 2k (H1)
          and 2k+1 (H2) of the row's little-endian bit stream (word 2j holds cells 64j..64j+31,
          word 2j+1 cells 64j+32..64j+63)
planes    each plane present (and not in the pair), in id order: rows × wpr words
n_exc     u32
exc_idx   n_exc unsigned LEB128 varints: cell index minus previous cell index minus 1
          (the first: cell index); cell indices strictly increasing
exc_val   u8[n_exc]   the cells' bytes
dose      DOSE8: u8[rows·cols]; DOSE4: u8[ceil(rows·cols / 2)], cell i in the low nibble of
          byte i/2 when i is even, the high nibble when odd
prob      PROB8: u8[rows·cols]
```

A plane absent from the mask is all zero. A tile must end exactly after its last field.

Writers of this version set PAIR whenever H1 or H2 has a set bit, and readers must accept tiles
with or without it. (Interleaved, the pair compresses 7-14% smaller than as two planes: see
README.md.)

### 4.6 Dosages and probabilities

Layers of kind 1 (imputed) may carry, per cell, a quantised dosage (expected count of B
alleles, 0-2) and the posterior probability of the call:

- DOSE8: `code = round(d · 127)`, so 0, 1 and 2 are exact; 255 = no dosage. `d = code / 127`.
- DOSE4: `code = round(d · 7)`; 15 = no dosage. `d = code / 7`.
- PROB8: `code = round(p · 255)`, `p = code / 255`.

## 5. Index (uncompressed)

```
layout        u8     0 sample-major, 1 site-major
reserved      3 bytes zero
n_samples     u32
n_sites       u32
tile_sites    u32    multiple of 64, > 0
tile_samples  u32    > 0
site_hash     16 bytes
site_block    block reference (21 bytes); all zero when the table is not embedded
samples       n_samples × { sex u8 (0 unknown, 1 male, 2 female), name_len u16, name UTF-8 }
n_layers      u16
layers        n_layers × { kind u8 (0 calls, 1 imputed), name_len u16, name UTF-8 }
n_tiles       u32
tiles         n_tiles × { layer u16, site_tile u32, sample_tile u32, block reference }
```

Each (layer, site_tile, sample_tile) appears at most once. A reader must check that a tile's
`rows` and `cols` match its place in the grid.

Layer names are free text. Conventions: `calls` for measured genotypes, `imputed:<method>`
for imputed values (opensourcegenome keeps the two apart; so should files).

## 6. Choosing a shape

- One person, as opensourcegenome stores today: sample-major, `tile_samples` 1,
  `tile_sites` 65536, the site table shared (not embedded).
- A cohort to compare or impute against: site-major, `tile_sites` 4096, `tile_samples` all
  the people (or a few thousand). Smaller on disk than per-person files (README.md); reading
  everyone's planes takes 64 × 64 bit transposes.

## 7. Versioning

The version byte changes when a reader of an older version could misread a newer file. New
plane ids, mask bits, flags, codecs or layouts are refused by readers that do not know them
(the mask, flags, codec and layout checks above), so additions that old readers can safely
refuse may keep version 1. Readers pass unknown layer kinds through as numbers.
