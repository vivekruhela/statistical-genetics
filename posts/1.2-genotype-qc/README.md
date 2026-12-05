# Post 1.2: genotype QC

Code for the post *Genotype QC: which variants and people to remove, and why*. Our cohort's
genotypes are already clean (they come from a carefully called, phased panel), so this post makes
a messy copy on purpose, the way a genotyping lab might hand it over, and then cleans it. Because
we planted every problem ourselves, we can score each QC step: what it caught, what it missed, and
which innocent people and variants it threw away.

Each step has an R version (the main track) and a Python twin that writes the same tables; the
messy chip of step 3 is byte-for-byte the same in both, because every "random" choice comes from
`det_unif()`, a small integer hash in `lib/statgen.R` and `lib/statgen.py`.

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `01_chip.sh` | a pretend genotyping chip: 250,000 autosomal variants at random from the cohort's genome-wide files, plus 8,000 chromosome X variants fetched once from the HGDP+1kG panel (the data build keeps only autosomes), with each person's recorded sex | `chip/clean.{bed,bim,fam}` |
| 2 | `02_clusters.{R,py}` | figure 1, an illustration of how a chip calls genotypes from two dyes, and how a probe fails | `fig1-clusters.html` |
| 3 | `03_messy_lab.{R,py}` | plants the problems: 5 poor DNA samples, 3 contaminated samples, 2 sex errors on the sample sheet; poor probes, probes that miscall heterozygotes, and probes that fail only in the batch that holds the cases; 0.2% failed calls everywhere | `chip/raw.{bed,bim,fam}`, `chip/batch_sheet.tsv`, `planted_samples.tsv`, `planted_variants.tsv` |
| 4 | `04_qc.{R,py}` | nine QC steps in the usual order (call rates, sex check, heterozygosity within ancestry, Hardy-Weinberg in controls and in cases within ancestry, missingness by case status, minor allele frequency), each scored against what was planted, and two tempting shortcuts | `qc_steps.tsv`, `qc_shortcuts.tsv`, `qc_planted.tsv`, `qc_people.tsv`, `qc_variants.tsv.gz`, `qc/keep_*.txt`, `fig2-missingness.html`, `fig3-people.html`, `fig4-hwe.html` |
| 5 | `05_payoff.{R,py}` | the same case-control scan (plink2 logistic regression) before and after QC | `gwas_summary.tsv`, `gwas_hits.tsv`, `fig5-gwas.html` |

The thresholds are at the top of `04_qc`; change them and rerun steps 4 and 5 to see what each
one buys. The planted problems and their sizes are at the top of `03_messy_lab`.

## Run it

From the repository root, in the `statgen-r` environment:

```bash
bash posts/1.2-genotype-qc/run_all.sh data results/post-1.2               # R track
TRACK=python bash posts/1.2-genotype-qc/run_all.sh data results/post-1.2  # Python track
PYTHON=$(conda run -n statgen-py which python) \
  bash posts/1.2-genotype-qc/check.sh data results/post-1.2-check         # both, and compare
```

The first run streams chromosome X from Google Cloud Storage (about 1 GB, a few minutes) and keeps
the result in `data/work/chrX/`. After that, both tracks take a few minutes and a few GB of memory.
On a cluster, run it on a compute node: `sbatch posts/1.2-genotype-qc/run.sbatch data` (edit
`--constraint` to a node type of yours). For a quick trial on the chromosome 22 test build, add
`STATGEN_CONFIG=tests/config_test.json`, `N_CHIP=60000 N_X=3000` and
`CHRX_REGION=chrX:10000000-40000000`.

## On the site

The post is `2026-12-05-finemap-1-2-genotype-qc.md` (goes in `src/content/blog/`). The figures go
in `public/finemap/1.2/`, using the Python pages, which load plotly.js from a CDN and stay small:

| Page | From |
|---|---|
| `clusters.html` | `fig1-clusters.html` |
| `missingness.html` | `fig2-missingness.html` |
| `people.html` | `fig3-people.html` |
| `hwe.html` | `fig4-hwe.html` |
| `gwas.html` | `fig5-gwas.html` |
