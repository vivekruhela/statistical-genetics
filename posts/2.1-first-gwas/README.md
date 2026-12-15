# Post 2.1: your first GWAS association test

Code for the post *GWAS: your first association test*. One variant is tested by hand first, with
linear regression for the trait and logistic regression for the disease. Then the same test runs
on every common variant in the genome with plink2, and we read the Manhattan plot, the QQ plot and
the genomic inflation factor λ. Last, the hits are checked against the answer key, in our 443
people and in the 10,000-person European GWAS cohort.

Our cohort is small: 443 people, five populations. Genome-wide genotypes exist only for them, so
the genome-wide scans run on them. The 10,000-person cohort exists as summary statistics at the
ten teaching loci (`data/gwas/EUR`), which is enough to show what a bigger sample finds. L10 stays
hidden for the capstone.

Each step has an R version (the main track) and a Python twin that writes the same tables. The
people and the first ten PCs come from post 1.3 (`pcs.tsv`, `keep_unrelated.txt`).

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `01_one_variant.{R,py}` | one variant, one test, by hand: the strong trait variant at L05 (linear regression) and the disease variant at L08 (logistic regression), each adjusted for sex and age, with and without 10 PCs | `people.tsv`, `one_variant.tsv`, `genotype_means.tsv`, `fig1-one-variant.html` |
| 2 | `02_scan.{R,py}` | three genome-wide scans with plink2 `--glm` (trait with PCs, trait without PCs, disease with PCs and Firth fallback), λ, hits at 5e-8 and 1e-5; then the same linear test written out by hand on the L05 chromosome, one fit per variant and in matrix form, against plink2 | `scan_summary.tsv`, `hits.tsv`, `locus_scan.tsv.gz`, `loop_vs_plink.tsv`, `fig2-manhattan.html`, `fig3-qq.html` |
| 3 | `03_answer_key.{R,py}` | each teaching locus L01 to L09 against the answer key: was it found in 443 people, in 10,000, and is the lead variant the planted one | `answer_key.tsv`, `fig4-loci.html` |

The thresholds (5e-8 and 1e-5), the MAF filter and the number of variants fitted one at a time
are at the top of `02_scan`. plink2 is told to test the ALT allele (`omit-ref`), because its
default is the minor allele, which flips from variant to variant; the scripts stop if it does not.

## Run it

From the repository root, in the `statgen-r` environment, after post 1.3:

```bash
bash posts/2.1-first-gwas/run_all.sh data results/post-2.1 results/post-1.3               # R track
TRACK=python bash posts/2.1-first-gwas/run_all.sh data results/post-2.1 results/post-1.3  # Python track
PYTHON=$(conda run -n statgen-py which python) \
  bash posts/2.1-first-gwas/check.sh data results/post-2.1-check results/post-1.3-check/r # both, and compare
```

If the PCs are not there, `run_all.sh` runs post 1.3's steps 1 to 3 first. On a cluster, run it on
a compute node: `sbatch posts/2.1-first-gwas/run.sbatch data results/post-2.1-check results/post-1.3-check/r`
(edit `--constraint` to a node type of yours). It needs no internet.

## On the site

The post is `2026-12-19-finemap-2-1-first-gwas.md` (goes in `src/content/blog/`). The figures go in
`public/finemap/2.1/`, using the Python pages, which load plotly.js from a CDN:

| Page | From |
|---|---|
| `one-variant.html` | `fig1-one-variant.html` |
| `manhattan.html` | `fig2-manhattan.html` |
| `qq.html` | `fig3-qq.html` |
| `loci.html` | `fig4-loci.html` |
