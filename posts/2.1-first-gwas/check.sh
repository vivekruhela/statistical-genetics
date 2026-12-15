#!/usr/bin/env bash
# Post 2.1: run the R track and the Python track on the same people and PCs, and check that they
# agree: every table to 1e-6. Needs Rscript and plink2 on the PATH (statgen-r), and a Python with
# the statgen-py packages: set PYTHON to it, for example
#   PYTHON=$(conda run -n statgen-py which python) bash posts/2.1-first-gwas/check.sh data
# PCS is a finished post 1.3 run (default results/post-1.3-check/r); both tracks read the same one.
# Usage: bash posts/2.1-first-gwas/check.sh data results/post-2.1-check results/post-1.3-check/r
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-2.1-check}
PCS=${3:-results/post-1.3-check/r}
P=posts/2.1-first-gwas
PY=${PYTHON:-python}
"$PY" -c "import numpy, pandas, scipy, plotly" 2>/dev/null ||
  { echo "$PY lacks numpy/pandas/scipy/plotly: set PYTHON to the statgen-py python"; exit 1; }
TRACK=r bash "$P/run_all.sh" "$D" "$OUT/r" "$PCS"
mkdir -p "$OUT/py"
"$PY" "$P/01_one_variant.py" "$D" "$OUT/py" "$PCS"
for s in 02_scan 03_answer_key; do echo "== $s (python)"; "$PY" "$P/$s.py" "$D" "$OUT/py"; done
echo "== R and Python give the same numbers"
"$PY" tests/compare_tables.py "$OUT/r" "$OUT/py" people.tsv one_variant.tsv genotype_means.tsv \
  scan_summary.tsv hits.tsv locus_scan.tsv.gz loop_vs_plink.tsv answer_key.tsv
