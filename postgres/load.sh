#!/bin/sh
# Load one cohort's COPY files (from `gbtool pgcopy`) into a database.
#   postgres/load.sh <copy_dir>
# PSQL defaults to the genobits-pg container; set it to any psql command line instead.
set -eu
dir=$1
PSQL=${PSQL:-"docker exec -i -e PGOPTIONS=--client-min-messages=warning genobits-pg psql -U postgres -d genobits -v ON_ERROR_STOP=1 -q"}
here=$(cd "$(dirname "$0")" && pwd)
$PSQL < "$here/schema.sql"
id=$(cut -f1 "$dir/cohort.tsv")
$PSQL -c "DELETE FROM gb_cohort WHERE id = $id" \
      -c "DELETE FROM gb_site WHERE cohort = $id" -c "DELETE FROM gb_tileinfo WHERE cohort = $id" \
      -c "DELETE FROM gb_tile WHERE cohort = $id" -c "DELETE FROM gb_exception WHERE cohort = $id" \
      -c "DELETE FROM gb_site_calls WHERE cohort = $id"
for t in cohort:gb_cohort samples:gb_sample sites:gb_site tileinfo:gb_tileinfo tiles:gb_tile exceptions:gb_exception sitecalls:gb_site_calls; do
    $PSQL -c "COPY ${t#*:} FROM STDIN" < "$dir/${t%%:*}.tsv"
done
$PSQL < "$here/indexes.sql"
$PSQL < "$here/functions.sql"
