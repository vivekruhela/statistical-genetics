#!/usr/bin/env bash
# Post 1.2: run the R track and the Python track on the same chip, and check that they agree:
# the messy chip byte for byte, and every table to 1e-6. Needs Rscript, plink2 and bcftools on the
# PATH (statgen-r), and a Python with the statgen-py packages: set PYTHON to it, for example
#   PYTHON=$(conda run -n statgen-py which python) bash posts/1.2-genotype-qc/check.sh data
# Usage: bash posts/1.2-genotype-qc/check.sh data results/post-1.2-check
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.2-check}
P=posts/1.2-genotype-qc
PY=${PYTHON:-python}
"$PY" -c "import numpy, pandas, scipy, plotly" 2>/dev/null ||
  { echo "$PY lacks numpy/pandas/scipy/plotly: set PYTHON to the statgen-py python"; exit 1; }
TRACK=r bash "$P/run_all.sh" "$D" "$OUT/r"
mkdir -p "$OUT/py/chip"
cp "$OUT"/r/chip/clean.{bed,bim,fam} "$OUT/py/chip/"      # step 1 is shared (plink2 and bcftools)
"$PY" "$P/02_clusters.py" "$OUT/py"
for s in 03_messy_lab 04_qc 05_payoff; do echo "== $s (python)"; "$PY" "$P/$s.py" "$D" "$OUT/py"; done
echo "== R and Python give the same messy chip"
for f in raw.bed raw.bim raw.fam batch_sheet.tsv; do
  cmp -s "$OUT/r/chip/$f" "$OUT/py/chip/$f" && echo "OK   $f" || { echo "FAIL $f"; exit 1; }
done
echo "== R and Python give the same numbers"
"$PY" tests/compare_tables.py "$OUT/r" "$OUT/py" planted_samples.tsv planted_variants.tsv qc_steps.tsv \
  qc_shortcuts.tsv qc_people.tsv qc_variants.tsv.gz qc_planted.tsv gwas_summary.tsv gwas_hits.tsv
