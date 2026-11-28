#!/usr/bin/env bash
# Post 1.1: run the R track and the Python track on the same data, and check that every table
# matches (to 1e-6). Needs Rscript and plink2 on the PATH (statgen-r), and a Python with the
# statgen-py packages: set PYTHON to it, for example
#   PYTHON=$(conda run -n statgen-py which python) bash posts/1.1-meet-the-cohort/check.sh data
# Usage: bash posts/1.1-meet-the-cohort/check.sh data results/post-1.1-check
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.1-check}
P=posts/1.1-meet-the-cohort
PY=${PYTHON:-python}
"$PY" -c "import numpy, pandas, plotly" 2>/dev/null ||
  { echo "$PY lacks numpy/pandas/plotly: set PYTHON to the statgen-py python"; exit 1; }
LOCUS=${LOCUS:-L01}
TRACK=r bash "$P/run_all.sh" "$D" "$OUT/r"
for s in 01_inventory 02_one_person 03_id_checks 04_alleles; do
  echo "== $s (python)"
  if [[ $s == 03_id_checks ]]; then "$PY" "$P/$s.py" "$D" "$OUT/py"; else "$PY" "$P/$s.py" "$D" "$OUT/py" "$LOCUS"; fi
done
echo "== R and Python give the same numbers"
"$PY" tests/compare_tables.py "$OUT/r" "$OUT/py" inventory.tsv one_person.tsv sex_check.tsv \
  identity_check.tsv identity_one.tsv alleles.tsv alleles_summary.tsv
