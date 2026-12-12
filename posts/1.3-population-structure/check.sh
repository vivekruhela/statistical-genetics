#!/usr/bin/env bash
# Post 1.3: run the R track and the Python track on the same pruned genotypes, and check that they
# agree: the list of unrelated people exactly, and every table to 1e-6. Needs Rscript and plink2 on
# the PATH (statgen-r), and a Python with the statgen-py packages: set PYTHON to it, for example
#   PYTHON=$(conda run -n statgen-py which python) bash posts/1.3-population-structure/check.sh data
# Usage: bash posts/1.3-population-structure/check.sh data results/post-1.3-check
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.3-check}
P=posts/1.3-population-structure
PY=${PYTHON:-python}
"$PY" -c "import numpy, pandas, scipy, plotly" 2>/dev/null ||
  { echo "$PY lacks numpy/pandas/scipy/plotly: set PYTHON to the statgen-py python"; exit 1; }
TRACK=r bash "$P/run_all.sh" "$D" "$OUT/r"
mkdir -p "$OUT/py"
cp "$OUT"/r/pruned.{bed,bim,fam} "$OUT/py/"              # step 1 is shared (plink2)
for s in 02_relatives 03_pca 04_confounding; do echo "== $s (python)"; "$PY" "$P/$s.py" "$D" "$OUT/py"; done
echo "== R and Python keep the same unrelated people"
cmp -s "$OUT/r/keep_unrelated.txt" "$OUT/py/keep_unrelated.txt" && echo "OK   keep_unrelated.txt" ||
  { echo "FAIL keep_unrelated.txt"; exit 1; }
echo "== R and Python give the same numbers"
"$PY" tests/compare_tables.py "$OUT/r" "$OUT/py" planted_family.tsv kinship_pairs.tsv.gz relatives_summary.tsv \
  relatives_real.tsv fst.tsv pcs.tsv pca_eigen.tsv pcs_eur.tsv pca_eur_eigen.tsv causal.tsv trait.tsv \
  confounding_models.tsv
