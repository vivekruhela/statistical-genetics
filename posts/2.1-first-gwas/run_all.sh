#!/usr/bin/env bash
# Post 2.1: every table and figure, in order. Some minutes and a few GB of memory on a compute
# node; the three genome-wide scans in step 2 take most of the time.
#   TRACK=python   run the Python twins (default: r)
# Needs the people and PCs from post 1.3 (PCS, default results/post-1.3). If they are not there,
# post 1.3's steps 1 to 3 run first, into PCS. Step 2 calls plink2 (in both conda environments).
# Usage: bash posts/2.1-first-gwas/run_all.sh data results/post-2.1 results/post-1.3
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-2.1}
PCS=${3:-results/post-1.3}
TRACK=${TRACK:-r}
P=posts/2.1-first-gwas
P13=posts/1.3-population-structure
run() {  # run the R or Python version of a step
  local p=$1 s=$2; shift 2
  echo "== $s ($TRACK)"
  if [[ $TRACK == r ]]; then Rscript "$p/$s.R" "$@"; else python "$p/$s.py" "$@"; fi
}
mkdir -p "$OUT"
if [[ ! -s "$PCS/pcs.tsv" || ! -s "$PCS/keep_unrelated.txt" ]]; then
  echo "== no PCs in $PCS: running post 1.3 steps 1 to 3 first"
  mkdir -p "$PCS"
  if [[ ! -s "$PCS/pruned.bed" ]]; then echo "== 01_prune"; bash "$P13/01_prune.sh" "$D" "$PCS"; fi
  run "$P13" 02_relatives "$D" "$PCS"
  run "$P13" 03_pca "$D" "$PCS"
fi
run "$P" 01_one_variant "$D" "$OUT" "$PCS"
run "$P" 02_scan "$D" "$OUT"
run "$P" 03_answer_key "$D" "$OUT"
echo "== done: tables and figures in $OUT"
