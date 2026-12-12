# Post 1.3: population structure and relatedness

Code for the post *Population structure and relatedness: how ancestry confounds association, and
how to correct for it*. Our cohort mixes five populations (Utah residents of northern and western
European ancestry, British, Finnish, Tuscan and Yoruba), and some of its people may be related.
This post measures both, then shows what each does to a genome-wide scan when it is ignored.

Each step has an R version (the main track) and a Python twin that writes the same tables. The
planted relatives and the simulated trait come from `det_unif()`, the small integer hash in
`lib/statgen.R` and `lib/statgen.py`, so both tracks plant exactly the same things.

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `01_prune.sh` | the variants that PCA and the relatedness check use: common (MAF ≥ 5%), outside four long-range LD regions (MHC, the 8p23 and 17q21.31 inversions, LCT), and pruned to r² < 0.1 within 1 Mb | `pruned.{bed,bim,fam}` |
| 2 | `02_relatives.{R,py}` | plants a family (a duplicate, two children of one couple, a grandchild), then measures every pair with KING-robust kinship and with a GRM built from pooled allele frequencies; keeps one person of each close pair | `planted_family.tsv`, `kinship_pairs.tsv.gz`, `relatives_summary.tsv`, `relatives_real.tsv`, `keep_unrelated.txt`, `fig2-relatives.html` |
| 3 | `03_pca.{R,py}` | Hudson Fst between populations; PCA on the unrelated people, with the relatives projected onto it; the same PCA with Europeans only | `fst.tsv`, `pcs.tsv`, `pca_eigen.tsv`, `pcs_eur.tsv`, `pca_eur_eigen.tsv`, `fig1-pca.html` |
| 4 | `04_confounding.{R,py}` | a trait whose average differs by population, plus one real causal variant; genome-wide scans (plink2) with no correction, 1 to 10 PCs, the population labels, and genomic control | `causal.tsv`, `trait.tsv`, `confounding_models.tsv`, `fig3-lambda.html`, `fig4-manhattan.html` |

The KING cutoffs and the planted family are at the top of `02_relatives`; the population shifts
and the causal variant's share of variance are at the top of `04_confounding`. Change them and
rerun to see how much structure it takes to fool a scan.

## Run it

From the repository root, in the `statgen-r` environment:

```bash
bash posts/1.3-population-structure/run_all.sh data results/post-1.3               # R track
TRACK=python bash posts/1.3-population-structure/run_all.sh data results/post-1.3  # Python track
PYTHON=$(conda run -n statgen-py which python) \
  bash posts/1.3-population-structure/check.sh data results/post-1.3-check         # both, and compare
```

Step 4 runs eight genome-wide scans, so the whole post takes some minutes and a few GB of memory.
On a cluster, run it on a compute node: `sbatch posts/1.3-population-structure/run.sbatch data`
(edit `--constraint` to a node type of yours). It needs no internet.

## On the site

The post is `2026-12-12-finemap-1-3-population-structure.md` (goes in `src/content/blog/`). The
figures go in `public/finemap/1.3/`, using the Python pages, which load plotly.js from a CDN:

| Page | From |
|---|---|
| `pca.html` | `fig1-pca.html` |
| `relatives.html` | `fig2-relatives.html` |
| `lambda.html` | `fig3-lambda.html` |
| `manhattan.html` | `fig4-manhattan.html` |
