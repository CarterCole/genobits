-- Lookups: by position, by rsID.
CREATE INDEX IF NOT EXISTS gb_site_locus ON gb_site (cohort, chrom, pos);
CREATE INDEX IF NOT EXISTS gb_site_rsid ON gb_site (rsid, cohort) WHERE rsid > 0;
-- Range scans: tiles overlapping a region, then everyone's planes in those tiles.
CREATE INDEX IF NOT EXISTS gb_tile_by_tile ON gb_tile (cohort, tile, sample);
CREATE INDEX IF NOT EXISTS gb_tileinfo_span ON gb_tileinfo USING gist (cohort, chrom, span);
ANALYZE gb_cohort; ANALYZE gb_sample; ANALYZE gb_site; ANALYZE gb_tileinfo;
ANALYZE gb_tile; ANALYZE gb_exception; ANALYZE gb_site_calls;
