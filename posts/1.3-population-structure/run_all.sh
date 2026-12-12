#!/usr/bin/env bash
# Post 1.3: every table and figure, in order. A few minutes and a few GB of memory on a compute node.
#   TRACK=python   run the Python twins (default: r)
# Steps 1 and 4 call plink2 (in both conda environments).
# Usage: bash posts/1.3-population-structure/run_all.sh data results/post-1.3
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.3}
TRACK=${TRACK:-r}
P=posts/1.3-population-structure
run() {  # run the R or Python version of a step
  local s=$1; shift
  echo "== $s ($TRACK)"
  if [[ $TRACK == r ]]; then Rscript "$P/$s.R" "$@"; else python "$P/$s.py" "$@"; fi
}
mkdir -p "$OUT"
if [[ ! -s "$OUT/pruned.bed" ]]; then echo "== 01_prune"; bash "$P/01_prune.sh" "$D" "$OUT"; fi
run 02_relatives "$D" "$OUT"
run 03_pca "$D" "$OUT"
run 04_confounding "$D" "$OUT"
echo "== done: tables and figures in $OUT"
