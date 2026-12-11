#!/bin/sh
# Time the SQL functions on loaded cohorts (1 = 1000G chip sites, 2 = openSNP, 3 = 1000G chr22
# every record). Each query runs 3 times; the table shows every time in ms (first one cold-ish).
set -eu
PSQL=${PSQL:-"docker exec -i genobits-pg psql -U postgres -d genobits -X -q"}
RS3=$($PSQL -Atc "select rsid from gb_site where cohort = 3 and rsid > 0 and pos > 30000000 order by pos limit 1")  # borrowed: see gb_borrow_rsids
P1=$($PSQL -Atc "select pos from gb_site where cohort = 1 and chrom = 19 and pos >= 45411941 order by pos limit 1")
run() {  # label, sql
    t=$( (printf '%s\n' '\timing on'; for i in 1 2 3; do printf '%s;\n' "$2"; done) | $PSQL -At 2>&1 | sed -n 's/^Time: \([0-9.]*\) ms.*/\1/p' | tr '\n' ' ')
    echo "| $1 | $t |"
}
echo "| query | ms (3 runs) |"
echo "|---|---|"
run "1000G chip: one call by position (chr19:$P1)" "select * from gb_genotypes(1::smallint, 17, 19::smallint, $P1, $P1 + 1)"
run "1000G chr22: one call by rsID (rs$RS3)" "select gb_genotype(3::smallint, 17, $RS3)"
run "openSNP: one call by rsID (rs429358)" "select gb_genotype(2::smallint, 17, 429358)"
run "1000G chr22: a person's calls in 1 Mb (22:20-21 Mb, ~22k sites)" "select sum(byte) from gb_genotypes(3::smallint, 5, 22::smallint, 20000000, 21000000)"
run "1000G chr22: a person's calls on all of chr22 (1.1M sites)" "select sum(byte) from gb_genotypes(3::smallint, 5, 22::smallint, 0, 99999999)"
run "1000G chip: pair IBS + KING, all autosomes (626k sites)" "select * from gb_ibs(1::smallint, 0, 1)"
run "1000G chr22: pair IBS + KING, all of chr22 (1.1M sites)" "select * from gb_ibs(3::smallint, 0, 1)"
run "1000G chr22: pair IBS + KING in 22:20-25 Mb" "select * from gb_ibs(3::smallint, 0, 1, 22::smallint, 20000000, 25000000)"
run "openSNP: pair IBS + KING, all autosomes" "select * from gb_ibs(2::smallint, 0, 1)"
run "1000G chip: one person against all 2,503 others" "select count(*) from gb_matches(1::smallint, 0)"
run "1000G chr22: one person against all 2,503 others" "select count(*) from gb_matches(3::smallint, 0)"
run "1000G chr22: one against all, 22:20-25 Mb" "select count(*) from gb_matches(3::smallint, 0, 22::smallint, 20000000, 25000000)"
run "openSNP: one person against all 505 others" "select count(*) from gb_matches(2::smallint, 0)"
run "1000G chr22: B-allele counts for every site in 1 Mb (~22k sites x 2,504)" "select sum(b_alleles) from gb_allele_counts(3::smallint, 22::smallint, 20000000, 21000000)"
run "1000G chr22: carriers of rs$RS3" "select count(*) from gb_carriers(3::smallint, $RS3)"
run "openSNP: carriers of rs429358 (APOE e4)" "select count(*) from gb_carriers(2::smallint, 429358)"
run "1000G chip: all pairs among 200 people (19,900 pairs)" "select count(*) from gb_kinship_pairs(1::smallint, array(select generate_series(0, 199)))"
run "openSNP: all pairs among 200 people (19,900 pairs)" "select count(*) from gb_kinship_pairs(2::smallint, array(select generate_series(0, 199)))"
