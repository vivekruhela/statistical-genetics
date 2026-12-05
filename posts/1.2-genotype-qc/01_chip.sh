#!/usr/bin/env bash
# Post 1.2, step 1: a "genotyping chip" for our 443 people, from the cohort's clean genotypes.
# Real studies genotype people on an array of a few hundred thousand variants. We mimic one:
#   N_CHIP   autosomal variants picked at random from the cohort's genome-wide files (default 250000)
#   N_X      chromosome X variants (default 8000), fetched once from the HGDP+1kG panel, because the
#            data build keeps only autosomes and the sex check needs X
# Writes OUT/chip/clean.{bed,bim,fam}: PLINK 1 files with the true genotypes and recorded sex.
# Step 3 (03_messy_lab) then makes the messy copy that the QC has to clean.
#   CHRX_REGION=chrX:10000000-40000000  fetch only part of X (quick trials; default: all of it)
#   FETCH_ONLY=1   only fetch chromosome X and stop (for clusters whose compute nodes have no internet:
#                  run this on the login node first; it is light, mostly waiting on the download)
# Needs plink2 and bcftools (both conda environments have them) and internet for the X fetch
# (about 1 GB is streamed once; the result is kept in DATA/work/chrX/).
# Usage: bash posts/1.2-genotype-qc/01_chip.sh data results/post-1.2
set -euo pipefail
D=${1:-data}
OUT=${2:-results/post-1.2}
N_CHIP=${N_CHIP:-250000}
N_X=${N_X:-8000}
SEED=1202
C="$D/cohort"
CH="$OUT/chip"
mkdir -p "$CH" "$D/work/chrX"
P="plink2 --silent --threads ${THREADS:-2} --seed $SEED"
export CURL_CA_BUNDLE=${CURL_CA_BUNDLE:-$( [[ -s /root/.ccr/ca-bundle.crt ]] && echo /root/.ccr/ca-bundle.crt || true)}
[[ -n $CURL_CA_BUNDLE ]] || unset CURL_CA_BUNDLE

# recorded sex (1 = male, 2 = female), as the sample sheet says
awk -F'\t' 'BEGIN {print "#IID\tSEX"} NR > 1 {print $1 "\t" ($4 == "male" ? 1 : 2)}' "$C/samples.tsv" > "$CH/sex.txt"
cut -f1 "$C/samples.tsv" | tail -n +2 > "$CH/people.txt"

# chromosome X (non-PAR), common SNVs only, once
X="$D/work/chrX/chrX.bcf"
if [[ ! -s "$X.csi" ]]; then
  echo "fetching chromosome X for $(wc -l < "$CH/people.txt") people (streams about 1 GB)"
  PANEL=https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2
  bcftools view -S "$CH/people.txt" -v snps -m2 -M2 -Ou ${CHRX_REGION:+-r "$CHRX_REGION"} \
      "$PANEL/hgdp1kgp_chrX_non_par.full.shapeit5_rare.bcf" 2>/dev/null \
    | bcftools annotate -x INFO,^FORMAT/GT -Ou \
    | bcftools view -q 0.01:minor -Ob -o "$X.tmp"
  mv "$X.tmp" "$X"
  bcftools index -f "$X"
fi
[[ -n ${FETCH_ONLY:-} ]] && { echo "chromosome X is in $X"; exit 0; }

# the autosomal chip: N_CHIP variants at random (fixed seed), or all of them if there are fewer
NA=$(grep -vc '^#' "$C/genotypes/genome/cohort.pvar")
THIN=(); (( NA > N_CHIP )) && THIN=(--thin-count "$N_CHIP")
$P --pfile "$C/genotypes/genome/cohort" "${THIN[@]}" \
   --make-pgen --out "$CH/auto"
NXV=$(bcftools index -n "$X" 2>/dev/null)
THIN=(); (( NXV > N_X )) && THIN=(--thin-count "$N_X")
$P --bcf "$X" --keep "$CH/people.txt" "${THIN[@]}" --update-sex "$CH/sex.txt" \
   --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 200 truncate \
   --make-pgen --out "$CH/x"
# one file set, people in the order of samples.tsv, autosomes then X
echo "$CH/x" > "$CH/merge.txt"
$P --pfile "$CH/auto" --pmerge-list "$CH/merge.txt" pfile --indiv-sort f "$CH/people.txt" \
   --update-sex "$CH/sex.txt" --make-bed --out "$CH/clean"
rm -f "$CH"/auto.* "$CH"/x.* "$CH"/merge.txt "$CH"/clean-merge.* "$CH"/clean.p*
NXC=$(awk '$1 == "X" || $1 == "23"' "$CH/clean.bim" | wc -l)
echo "chip: $(wc -l < "$CH/clean.fam") people, $(( $(wc -l < "$CH/clean.bim") - NXC )) autosomal and" \
     "$NXC chromosome X variants -> $CH/clean.bed"
