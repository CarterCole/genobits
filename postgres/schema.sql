-- genobits in PostgreSQL: genotypes as bit-planes in `bit varying`, word operations in SQL.
--
-- Sites are kept in genomic order (chrom, pos) and cut into tiles that never cross a
-- chromosome, so a position range is a run of tiles. Each person's calls in a tile are bit
-- strings over the tile's sites: bit k (counted from the left, as get_bit/substring count) is
-- site first_idx + k. A string is padded with zeros to a multiple of 64 bits.
--
--   hom_a   homozygous (or hemizygous) for allele A
--   het     heterozygous
--   hom_b   homozygous (or hemizygous) for allele B
--           A site in none of the three has no call, or its call is an exception.
--   hap1    for phased calls, haplotype 1 is B  (NULL when the person has no phased call in the tile)
--   phased, hemi, imputed                       (NULL when all zero)
--
-- Anything the planes cannot say (third alleles and the like) is in gb_exception as the
-- opensourcegenome byte. gb_site_calls holds the same calls the other way round: one row per
-- site with one bit per person, for cohort-wide questions (allele counts, carriers).

CREATE EXTENSION IF NOT EXISTS btree_gist;

CREATE TABLE IF NOT EXISTS gb_cohort (
    id          smallint PRIMARY KEY,
    name        text NOT NULL UNIQUE,
    n_samples   integer NOT NULL,
    n_sites     integer NOT NULL,
    tile_sites  integer NOT NULL,
    source      text
);

CREATE TABLE IF NOT EXISTS gb_sample (
    cohort  smallint NOT NULL REFERENCES gb_cohort(id) ON DELETE CASCADE,
    idx     integer NOT NULL,
    name    text NOT NULL,
    sex     smallint NOT NULL DEFAULT 0,      -- 0 unknown, 1 male, 2 female
    PRIMARY KEY (cohort, idx),
    UNIQUE (cohort, name)
);

CREATE TABLE IF NOT EXISTS gb_site (
    cohort    smallint NOT NULL,
    idx       integer NOT NULL,               -- genomic order within the cohort
    chrom     smallint NOT NULL,              -- 1-22, X=23, Y=24, XY=25, MT=26, 0 unknown
    pos       integer NOT NULL,
    rsid      integer NOT NULL DEFAULT 0,     -- rs number, 0 = none
    a         smallint NOT NULL,              -- allele codes: 1 A, 2 C, 3 G, 4 T, 5 D, 6 I, 7 other, 0 none
    b         smallint NOT NULL,
    a_is_ref  boolean NOT NULL,
    key       bigint,                         -- the source's own id (opensourcegenome site.id, VCF record index)
    tile      integer NOT NULL,
    off       integer NOT NULL,               -- bit position within the tile
    PRIMARY KEY (cohort, idx)
);

CREATE TABLE IF NOT EXISTS gb_tileinfo (
    cohort     smallint NOT NULL,
    tile       integer NOT NULL,
    chrom      smallint NOT NULL,
    span       int4range NOT NULL,             -- [first pos, last pos]
    first_idx  integer NOT NULL,
    n          integer NOT NULL,
    PRIMARY KEY (cohort, tile)
);

CREATE TABLE IF NOT EXISTS gb_tile (
    cohort   smallint NOT NULL,
    sample   integer NOT NULL,
    tile     integer NOT NULL,
    hom_a    bit varying NOT NULL,
    het      bit varying NOT NULL,
    hom_b    bit varying NOT NULL,
    hap1     bit varying,
    phased   bit varying,
    hemi     bit varying,
    imputed  bit varying,
    PRIMARY KEY (cohort, sample, tile)
);

CREATE TABLE IF NOT EXISTS gb_exception (
    cohort  smallint NOT NULL,
    sample  integer NOT NULL,
    site    integer NOT NULL,                  -- gb_site.idx
    byte    smallint NOT NULL,                 -- opensourcegenome genotype byte
    PRIMARY KEY (cohort, sample, site)
);

CREATE TABLE IF NOT EXISTS gb_site_calls (
    cohort  smallint NOT NULL,
    site    integer NOT NULL,                  -- gb_site.idx
    hom_a   bit varying NOT NULL,              -- bit p = person p (gb_sample.idx)
    het     bit varying NOT NULL,
    hom_b   bit varying NOT NULL,
    PRIMARY KEY (cohort, site)
);

-- Comparisons only need the nine pairwise ANDs of {hom_a, het, hom_b} between two people:
-- IBS0 = A·B + B·A, IBS2 = A·A + het·het + B·B, called = all nine, het counts = row/column sums.

-- Indexes beyond the primary keys are made after loading (indexes.sql).
