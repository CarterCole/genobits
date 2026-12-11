-- Word operations and lookups over the tables in schema.sql. SQL and PL/pgSQL only.
--
-- Comparing two people needs only the nine pairwise ANDs of their {hom_a, het, hom_b} planes:
--   called  = all nine          IBS0 = hom_a·hom_b + hom_b·hom_a
--   IBS2    = the diagonal      het_het = het·het, het_i = het row, het_j = het column
--   KING    = (het_het − 2·IBS0) / (het_i + het_j)
-- A stored bit string is de-TOASTed again at every use. The person being compared is read
-- once (into arrays); the others' planes are used straight from the table, which keeps the
-- plan parallel (8 workers) and measured faster than copying them once in a serial plan.

-- Start clean: earlier versions of these functions may have other parameter names.
DO $$
DECLARE f regprocedure;
BEGIN
    FOR f IN SELECT p.oid::regprocedure FROM pg_proc p JOIN pg_namespace n ON n.oid = p.pronamespace
             WHERE n.nspname = current_schema() AND p.proname LIKE 'gb\_%' LOOP
        EXECUTE 'DROP FUNCTION ' || f || ' CASCADE';
    END LOOP;
END
$$;

-- A cohort's tiles covering a region, each with a mask of the region's sites when the region
-- cuts the tile (NULL = the whole tile). No chromosome = every autosomal tile, whole.
CREATE OR REPLACE FUNCTION gb_region_tiles(p_cohort smallint, p_chrom smallint DEFAULT NULL,
                                           p_start integer DEFAULT NULL, p_end integer DEFAULT NULL)
RETURNS TABLE (tile integer, mask bit varying)
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    WITH lim AS (  -- first and last site index inside [start, end): sites are in genomic order
        SELECT (SELECT idx FROM gb_site WHERE cohort = p_cohort AND chrom = p_chrom AND pos >= coalesce(p_start, 0)
                ORDER BY pos, idx LIMIT 1) AS lo,
               (SELECT idx FROM gb_site WHERE cohort = p_cohort AND chrom = p_chrom AND pos < coalesce(p_end, 2147483647)
                ORDER BY pos DESC, idx DESC LIMIT 1) AS hi
    )
    SELECT ti.tile, NULL::bit varying
    FROM gb_tileinfo ti
    WHERE p_chrom IS NULL AND ti.cohort = p_cohort AND ti.chrom BETWEEN 1 AND 22
    UNION ALL
    SELECT ti.tile,
           CASE WHEN l0 = 0 AND l1 = ti.n THEN NULL
                ELSE (repeat('0', l0) || repeat('1', l1 - l0) || repeat('0', ((ti.n + 63) / 64) * 64 - l1))::bit varying END
    FROM gb_tileinfo ti, lim,
         LATERAL (SELECT greatest(lim.lo - ti.first_idx, 0) AS l0,
                         least(lim.hi + 1 - ti.first_idx, ti.n) AS l1) b
    WHERE p_chrom IS NOT NULL AND ti.cohort = p_cohort AND ti.chrom = p_chrom
      AND ti.span && int4range(coalesce(p_start, 0), coalesce(p_end, 2147483647))
      AND lim.lo IS NOT NULL AND b.l1 > b.l0
$$;

-- One person against everyone else in the cohort (or against `p_others`), closest first, over
-- a region (default: all autosomes). The person's planes are read once; the others' scanned.
CREATE OR REPLACE FUNCTION gb_matches(p_cohort smallint, p_i integer, p_chrom smallint DEFAULT NULL,
                                      p_start integer DEFAULT NULL, p_end integer DEFAULT NULL,
                                      p_others integer[] DEFAULT NULL)
RETURNS TABLE (sample integer, name text, called bigint, ibs0 bigint, ibs1 bigint, ibs2 bigint,
               het_het bigint, het_i bigint, het_j bigint, king double precision)
LANGUAGE plpgsql STABLE PARALLEL SAFE
-- The planner prices the scan by its rows, not the bit work per row: ask it for workers.
SET parallel_setup_cost = 0 SET parallel_tuple_cost = 0 SET min_parallel_table_scan_size = 0 AS $$
DECLARE
    tiles integer[]; ra bit varying[]; ha bit varying[]; ya bit varying[];
BEGIN
    SELECT array_agg(r.tile ORDER BY r.tile),
           array_agg(CASE WHEN r.mask IS NULL THEN t.hom_a ELSE t.hom_a & r.mask END ORDER BY r.tile),
           array_agg(CASE WHEN r.mask IS NULL THEN t.het ELSE t.het & r.mask END ORDER BY r.tile),
           array_agg(CASE WHEN r.mask IS NULL THEN t.hom_b ELSE t.hom_b & r.mask END ORDER BY r.tile)
    INTO tiles, ra, ha, ya
    FROM gb_region_tiles(p_cohort, p_chrom, p_start, p_end) r
    JOIN gb_tile t ON t.cohort = p_cohort AND t.sample = p_i AND t.tile = r.tile;
    IF tiles IS NULL THEN
        RETURN;
    END IF;
    -- The bit work is in the aggregate's input, so each query below is one scan the planner can
    -- split across workers with partial aggregation; names are looked up afterwards.
    IF p_others IS NULL THEN
        RETURN QUERY
        WITH c AS (
            SELECT b.sample, sum(k.rr) AS rr, sum(k.rh) AS rh, sum(k.ry) AS ry, sum(k.hr) AS hr, sum(k.hh) AS hh,
                   sum(k.hy) AS hy, sum(k.yr) AS yr, sum(k.yh) AS yh, sum(k.yy) AS yy
            FROM gb_tile b JOIN unnest(tiles, ra, ha, ya) AS a(tile, ra, ha, ya) ON a.tile = b.tile
            CROSS JOIN LATERAL (SELECT bit_count(a.ra & b.hom_a) AS rr, bit_count(a.ra & b.het) AS rh, bit_count(a.ra & b.hom_b) AS ry,
                                   bit_count(a.ha & b.hom_a) AS hr, bit_count(a.ha & b.het) AS hh, bit_count(a.ha & b.hom_b) AS hy,
                                   bit_count(a.ya & b.hom_a) AS yr, bit_count(a.ya & b.het) AS yh, bit_count(a.ya & b.hom_b) AS yy) k
            WHERE b.cohort = p_cohort AND b.tile = ANY (tiles) AND b.sample <> p_i
            GROUP BY b.sample
        )
        SELECT c.sample, (SELECT s.name FROM gb_sample s WHERE s.cohort = p_cohort AND s.idx = c.sample),
               (c.rr + c.rh + c.ry + c.hr + c.hh + c.hy + c.yr + c.yh + c.yy)::bigint,
               (c.ry + c.yr)::bigint, (c.rh + c.hr + c.hy + c.yh)::bigint, (c.rr + c.hh + c.yy)::bigint,
               c.hh::bigint, (c.hr + c.hh + c.hy)::bigint, (c.rh + c.hh + c.yh)::bigint,
               (c.hh - 2 * (c.ry + c.yr))::double precision / nullif(c.hr + c.hy + c.rh + c.yh + 2 * c.hh, 0)
        FROM c
        ORDER BY 10 DESC NULLS LAST;
    ELSE  -- a list of others: look each one's tiles up by key
        RETURN QUERY
        WITH c AS (
            SELECT b.sample, sum(k.rr) AS rr, sum(k.rh) AS rh, sum(k.ry) AS ry, sum(k.hr) AS hr, sum(k.hh) AS hh,
                   sum(k.hy) AS hy, sum(k.yr) AS yr, sum(k.yh) AS yh, sum(k.yy) AS yy
            FROM unnest(p_others) AS o(sample)
            CROSS JOIN unnest(tiles, ra, ha, ya) AS a(tile, ra, ha, ya)
            JOIN gb_tile b ON b.cohort = p_cohort AND b.sample = o.sample AND b.tile = a.tile
            CROSS JOIN LATERAL (SELECT bit_count(a.ra & b.hom_a) AS rr, bit_count(a.ra & b.het) AS rh, bit_count(a.ra & b.hom_b) AS ry,
                                   bit_count(a.ha & b.hom_a) AS hr, bit_count(a.ha & b.het) AS hh, bit_count(a.ha & b.hom_b) AS hy,
                                   bit_count(a.ya & b.hom_a) AS yr, bit_count(a.ya & b.het) AS yh, bit_count(a.ya & b.hom_b) AS yy) k
            WHERE o.sample <> p_i
            GROUP BY b.sample
        )
        SELECT c.sample, (SELECT s.name FROM gb_sample s WHERE s.cohort = p_cohort AND s.idx = c.sample),
               (c.rr + c.rh + c.ry + c.hr + c.hh + c.hy + c.yr + c.yh + c.yy)::bigint,
               (c.ry + c.yr)::bigint, (c.rh + c.hr + c.hy + c.yh)::bigint, (c.rr + c.hh + c.yy)::bigint,
               c.hh::bigint, (c.hr + c.hh + c.hy)::bigint, (c.rh + c.hh + c.yh)::bigint,
               (c.hh - 2 * (c.ry + c.yr))::double precision / nullif(c.hr + c.hy + c.rh + c.yh + 2 * c.hh, 0)
        FROM c
        ORDER BY 10 DESC NULLS LAST;
    END IF;
END
$$;

-- IBS0/1/2, heterozygote counts and KING-robust kinship between two people. Serial: for one
-- pair, starting parallel workers costs more than the work.
CREATE OR REPLACE FUNCTION gb_ibs(p_cohort smallint, p_i integer, p_j integer, p_chrom smallint DEFAULT NULL,
                                  p_start integer DEFAULT NULL, p_end integer DEFAULT NULL)
RETURNS TABLE (called bigint, ibs0 bigint, ibs1 bigint, ibs2 bigint, het_het bigint, het_i bigint, het_j bigint,
               king double precision)
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    WITH c AS (
        SELECT sum(k.rr) AS rr, sum(k.rh) AS rh, sum(k.ry) AS ry, sum(k.hr) AS hr, sum(k.hh) AS hh,
               sum(k.hy) AS hy, sum(k.yr) AS yr, sum(k.yh) AS yh, sum(k.yy) AS yy
        FROM gb_region_tiles(p_cohort, p_chrom, p_start, p_end) r
        JOIN gb_tile a ON a.cohort = p_cohort AND a.sample = p_i AND a.tile = r.tile
        JOIN gb_tile b ON b.cohort = p_cohort AND b.sample = p_j AND b.tile = r.tile
        CROSS JOIN LATERAL (SELECT CASE WHEN r.mask IS NULL THEN a.hom_a ELSE a.hom_a & r.mask END AS ra,
                                   CASE WHEN r.mask IS NULL THEN a.het ELSE a.het & r.mask END AS ha,
                                   CASE WHEN r.mask IS NULL THEN a.hom_b ELSE a.hom_b & r.mask END AS ya,
                                   substring(b.hom_a FROM 1) AS rb, substring(b.het FROM 1) AS hb,
                                   substring(b.hom_b FROM 1) AS yb OFFSET 0) p
        CROSS JOIN LATERAL (SELECT bit_count(p.ra & p.rb) AS rr, bit_count(p.ra & p.hb) AS rh, bit_count(p.ra & p.yb) AS ry,
                                   bit_count(p.ha & p.rb) AS hr, bit_count(p.ha & p.hb) AS hh, bit_count(p.ha & p.yb) AS hy,
                                   bit_count(p.ya & p.rb) AS yr, bit_count(p.ya & p.hb) AS yh, bit_count(p.ya & p.yb) AS yy) k
    )
    SELECT (rr + rh + ry + hr + hh + hy + yr + yh + yy)::bigint, (ry + yr)::bigint, (rh + hr + hy + yh)::bigint,
           (rr + hh + yy)::bigint, hh::bigint, (hr + hh + hy)::bigint, (rh + hh + yh)::bigint,
           (hh - 2 * (ry + yr))::double precision / nullif(hr + hy + rh + yh + 2 * hh, 0)
    FROM c
$$;

-- Every pair among some people (default: everyone) over the autosomes: each person against
-- those after them, one parallel scan per person.
CREATE OR REPLACE FUNCTION gb_kinship_pairs(p_cohort smallint, p_samples integer[] DEFAULT NULL)
RETURNS TABLE (i integer, j integer, called bigint, ibs0 bigint, ibs2 bigint, het_het bigint, king double precision)
LANGUAGE plpgsql STABLE PARALLEL SAFE AS $$
DECLARE
    people integer[];
    k integer;
BEGIN
    people := coalesce((SELECT array_agg(x ORDER BY x) FROM unnest(p_samples) x),
                       (SELECT array_agg(idx ORDER BY idx) FROM gb_sample WHERE cohort = p_cohort));
    FOR k IN 1 .. coalesce(array_length(people, 1), 0) - 1 LOOP
        RETURN QUERY
        SELECT people[k], m.sample, m.called, m.ibs0, m.ibs2, m.het_het, m.king
        FROM gb_matches(p_cohort, people[k], NULL, NULL, NULL, people[k + 1:]) m;
    END LOOP;
END
$$;

-- An opensourcegenome genotype byte as text: 'A/G', 'A|G' (phased), 'A' (hemizygous), with a
-- trailing '*' when imputed; NULL for no call.
CREATE OR REPLACE FUNCTION gb_byte_text(b integer) RETURNS text
LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
    SELECT CASE WHEN b & 63 = 0 OR (b >> 3) & 7 = 0 THEN NULL
                WHEN b & 7 = 0 THEN substr('-ACGTDI?', ((b >> 3) & 7) + 1, 1)
                ELSE substr('-ACGTDI?', ((b >> 3) & 7) + 1, 1) || CASE WHEN b & 64 <> 0 THEN '|' ELSE '/' END
                     || substr('-ACGTDI?', (b & 7) + 1, 1) END
           || CASE WHEN b & 128 <> 0 AND b & 63 <> 0 THEN '*' ELSE '' END
$$;

-- The byte a called cell stands for (SPEC.md, decoding a cell). het/hb = the het and hom_b
-- bits, h = hap1, ph/hm/im = phased/hemi/imputed bits; a, b = the site's allele codes.
CREATE OR REPLACE FUNCTION gb_cell_byte(a integer, b integer, het integer, hb integer, h integer,
                                        ph integer, hm integer, im integer) RETURNS integer
LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
    SELECT CASE
        WHEN hm = 1 THEN (CASE WHEN hb = 1 THEN b ELSE a END) << 3
        WHEN ph = 1 THEN ((CASE WHEN h = 1 THEN b ELSE a END) << 3)
                         | (CASE WHEN hb = 1 OR (het = 1 AND h = 0) THEN b ELSE a END) | 64
        WHEN hb = 1 THEN (b << 3) | b
        WHEN het = 1 THEN (least(a, b) << 3) | greatest(a, b)
        ELSE (a << 3) | a END
        | (im << 7)
$$;

-- A person's calls at the sites of a region, as bytes and text.
CREATE OR REPLACE FUNCTION gb_genotypes(p_cohort smallint, p_sample integer, p_chrom smallint,
                                        p_start integer, p_end integer)
RETURNS TABLE (idx integer, chrom smallint, pos integer, rsid integer, byte integer, genotype text)
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    WITH s AS (
        SELECT * FROM gb_site
        WHERE cohort = p_cohort AND gb_site.chrom = p_chrom AND gb_site.pos >= p_start AND gb_site.pos < p_end
    ), r AS (
        SELECT s.tile, min(s.off) AS lo, max(s.off) - min(s.off) + 1 AS len FROM s GROUP BY s.tile
    ), t AS MATERIALIZED (  -- each tile's planes once, de-TOASTed, cut to the region
        SELECT r.tile, r.lo,
               substring(t.hom_a FROM r.lo + 1 FOR r.len) AS ra, substring(t.het FROM r.lo + 1 FOR r.len) AS hh,
               substring(t.hom_b FROM r.lo + 1 FOR r.len) AS yb, substring(t.hap1 FROM r.lo + 1 FOR r.len) AS h,
               substring(t.phased FROM r.lo + 1 FOR r.len) AS ph, substring(t.hemi FROM r.lo + 1 FOR r.len) AS hm,
               substring(t.imputed FROM r.lo + 1 FOR r.len) AS im
        FROM r JOIN gb_tile t ON t.cohort = p_cohort AND t.sample = p_sample AND t.tile = r.tile
    ), v AS MATERIALIZED (  -- decode here, so later steps carry small rows, not the planes
        SELECT s.idx, s.chrom, s.pos, s.rsid,
               CASE WHEN get_bit(t.ra, o.k) + get_bit(t.hh, o.k) + get_bit(t.yb, o.k) = 0 THEN 0
                    ELSE gb_cell_byte(s.a, s.b, get_bit(t.hh, o.k), get_bit(t.yb, o.k),
                                      coalesce(get_bit(t.h, o.k), 0), coalesce(get_bit(t.ph, o.k), 0),
                                      coalesce(get_bit(t.hm, o.k), 0), coalesce(get_bit(t.im, o.k), 0)) END AS byte
        FROM s JOIN t ON t.tile = s.tile CROSS JOIN LATERAL (SELECT s.off - t.lo AS k) o
    )
    SELECT v.idx, v.chrom, v.pos, v.rsid, coalesce(e.byte, v.byte), gb_byte_text(coalesce(e.byte, v.byte))
    FROM v LEFT JOIN gb_exception e ON e.cohort = p_cohort AND e.sample = p_sample AND e.site = v.idx
    ORDER BY v.idx
$$;

-- One site's call for a person, by rsID.
CREATE OR REPLACE FUNCTION gb_genotype(p_cohort smallint, p_sample integer, p_rsid integer)
RETURNS text LANGUAGE plpgsql STABLE PARALLEL SAFE AS $$
DECLARE s gb_site;
BEGIN
    SELECT * INTO s FROM gb_site WHERE cohort = p_cohort AND rsid = p_rsid LIMIT 1;
    IF NOT FOUND THEN
        RETURN NULL;
    END IF;
    RETURN (SELECT g.genotype FROM gb_genotypes(p_cohort, p_sample, s.chrom, s.pos, s.pos + 1) g WHERE g.idx = s.idx);
END
$$;

-- Cohort-wide: B-allele counts per site in a region (hemizygous calls count as two copies;
-- exceptions are not counted).
CREATE OR REPLACE FUNCTION gb_allele_counts(p_cohort smallint, p_chrom smallint, p_start integer, p_end integer)
RETURNS TABLE (idx integer, pos integer, rsid integer, a text, b text, called integer, b_alleles integer, b_freq double precision)
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT s.idx, s.pos, s.rsid, substr('-ACGTDI?', s.a + 1, 1), substr('-ACGTDI?', s.b + 1, 1),
           n.called, n.b_alleles, n.b_alleles::double precision / nullif(2 * n.called, 0)
    FROM gb_site s JOIN gb_site_calls c ON c.cohort = s.cohort AND c.site = s.idx
    CROSS JOIN LATERAL (SELECT (bit_count(c.hom_a) + bit_count(c.het) + bit_count(c.hom_b))::integer AS called,
                               (bit_count(c.het) + 2 * bit_count(c.hom_b))::integer AS b_alleles) n
    WHERE s.cohort = p_cohort AND s.chrom = p_chrom AND s.pos >= p_start AND s.pos < p_end
    ORDER BY s.idx
$$;

-- Cohort-wide: who carries the B allele at an rsID (copies = 1 or 2).
CREATE OR REPLACE FUNCTION gb_carriers(p_cohort smallint, p_rsid integer)
RETURNS TABLE (sample integer, name text, copies integer)
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT p.i, sm.name, get_bit(c.het, p.i) + 2 * get_bit(c.hom_b, p.i)
    FROM (SELECT * FROM gb_site WHERE cohort = p_cohort AND rsid = p_rsid LIMIT 1) s
    JOIN gb_site_calls c ON c.cohort = s.cohort AND c.site = s.idx
    JOIN gb_cohort co ON co.id = s.cohort
    CROSS JOIN LATERAL generate_series(0, co.n_samples - 1) AS p(i)
    JOIN gb_sample sm ON sm.cohort = s.cohort AND sm.idx = p.i
    WHERE get_bit(c.het, p.i) + get_bit(c.hom_b, p.i) > 0
    ORDER BY p.i
$$;

-- Give a cohort's sites the rsIDs another cohort has at the same chromosome and position
-- (1000 Genomes VCFs here carry no IDs; opensourcegenome's site table does). Returns rows set.
CREATE OR REPLACE FUNCTION gb_borrow_rsids(p_cohort smallint, p_from smallint) RETURNS bigint
LANGUAGE sql VOLATILE AS $$
    WITH u AS (
        UPDATE gb_site s SET rsid = o.rsid
        FROM gb_site o
        WHERE s.cohort = p_cohort AND o.cohort = p_from AND o.rsid > 0 AND s.rsid = 0
          AND o.chrom = s.chrom AND o.pos = s.pos
        RETURNING 1)
    SELECT count(*) FROM u
$$;
