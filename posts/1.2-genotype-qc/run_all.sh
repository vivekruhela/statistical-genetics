#!/usr/bin/env bash
# Post 1.2: every table and figure, in order. Takes a few minutes and a few GB of memory.
#   TRACK=python   run the Python twins (default: r)
# Step 1 needs plink2 and bcftools (in both conda environments) and, the first time, internet to
# fetch chromosome X (kept in DATA/work/chrX/ afterwards). Steps 4 and 5 call plink2.
# Usage: bash posts/1.2-genotype-qc/run_all.sh data results/post-1.2
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.2}
TRACK=${TRACK:-r}
P=posts/1.2-genotype-qc
run() {  # run the R or Python version of a step
  local s=$1; shift
  echo "== $s ($TRACK)"
  if [[ $TRACK == r ]]; then Rscript "$P/$s.R" "$@"; else python "$P/$s.py" "$@"; fi
}
mkdir -p "$OUT"
if [[ ! -s "$OUT/chip/clean.bed" ]]; then echo "== 01_chip"; bash "$P/01_chip.sh" "$D" "$OUT"; fi
run 02_clusters "$OUT"
run 03_messy_lab "$D" "$OUT"
run 04_qc "$D" "$OUT"
run 05_payoff "$D" "$OUT"
echo "== done: tables and figures in $OUT"
