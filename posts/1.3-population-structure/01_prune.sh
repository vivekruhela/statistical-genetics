#!/usr/bin/env bash
# Post 1.3, step 1: the variants that PCA and the relatedness check use. Both want common
# variants that are roughly independent of each other, so that one stretch of the genome with
# strong LD doesn't count a thousand times:
#   - minor allele frequency of at least 5%
#   - not in four regions of long-range LD, where a few variants would dominate a PC
#     (the MHC, the 8p23 and 17q21.31 inversions, and the lactase region on chromosome 2)
#   - LD-pruned: in each 1 Mb window, keep variants with r^2 < 0.1 to each other
# Writes OUT/pruned.{bed,bim,fam}: PLINK 1 files, people in the order of samples.tsv.
# Needs plink2 (in both conda environments).
# Usage: bash posts/1.3-population-structure/01_prune.sh data results/post-1.3
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.3}
C="$D/cohort/genotypes/genome/cohort"
mkdir -p "$OUT"
P="plink2 --silent --threads ${THREADS:-2}"

cut -f1 "$D/cohort/samples.tsv" | tail -n +2 > "$OUT/people.txt"
# GRCh38 coordinates
printf '%s\n' \
  "chr6 25000000 35000000 MHC" \
  "chr8 7000000 13000000 8p23_inversion" \
  "chr17 45000000 47000000 17q21.31_inversion" \
  "chr2 134000000 138000000 LCT" > "$OUT/long_range_ld.txt"

$P --pfile "$C" --maf 0.05 --exclude range "$OUT/long_range_ld.txt" \
   --indep-pairwise 1000kb 0.1 --out "$OUT/prune"
$P --pfile "$C" --extract "$OUT/prune.prune.in" --indiv-sort f "$OUT/people.txt" \
   --make-bed --out "$OUT/pruned"
rm -f "$OUT"/prune.prune.out
echo "pruned: $(wc -l < "$OUT/pruned.fam") people, $(wc -l < "$OUT/pruned.bim") variants" \
     "(of $(grep -vc '^#' "$C.pvar")) -> $OUT/pruned.bed"
