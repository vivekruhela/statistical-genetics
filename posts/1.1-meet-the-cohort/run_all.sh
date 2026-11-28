#!/usr/bin/env bash
# Post 1.1: every table and figure, in order. All of it takes a few minutes.
#   TRACK=python   run the Python twins (default: r)
#   LOCUS=L01      the locus drawn in figures 2 and 4
# Needs the built data (simulate/run_all.sh), including work/loci/cis_scan_lead.tsv from step 5,
# and plink2 on the PATH (it is in both conda environments).
# Usage: bash posts/1.1-meet-the-cohort/run_all.sh data results/post-1.1
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.1}
TRACK=${TRACK:-r}
LOCUS=${LOCUS:-L01}
P=posts/1.1-meet-the-cohort
run() {  # run the R or Python version of a step
  local s=$1; shift
  echo "== $s ($TRACK)"
  if [[ $TRACK == r ]]; then Rscript "$P/$s.R" "$@"; else python "$P/$s.py" "$@"; fi
}
mkdir -p "$OUT"
run 01_inventory "$D" "$OUT" "$LOCUS"
run 02_one_person "$D" "$OUT" "$LOCUS"
run 03_id_checks "$D" "$OUT"
run 04_alleles "$D" "$OUT" "$LOCUS"
cp "$P/four-files.html" "$OUT/fig1-four-files.html"
echo "== done: tables and figures in $OUT"
