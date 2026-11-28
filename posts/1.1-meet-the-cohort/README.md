# Post 1.1: meet the cohort

Code for the post *Meet the cohort: one person, four files*. Every number and figure in the post
comes from these scripts, run on the series data (`simulate/run_all.sh`). Each step has an R
version (the main track) and a Python twin that writes the same tables.

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `01_inventory.{R,py}` | every file that describes our people: what a row and a column are, how many, how it writes a person's ID, and a check that every file holds the same people | `inventory.tsv` |
| 2 | `02_one_person.{R,py}` | joins genotypes, expression, methylation and clinical data by sample ID and draws one person (picked from a menu) against everyone else | `one_person.tsv`, `fig2-one-person.html` |
| 3 | `03_id_checks.{R,py}` | do the files belong to the same people? A sex check from XIST and Y-chromosome genes, and an identity check of every RNA sample against every genome at strong eQTLs, with three planted label swaps | `sex_check.tsv`, `identity_check.tsv`, `identity_one.tsv`, `fig3-id-checks.html` |
| 4 | `04_alleles.{R,py}` | the European GWAS at one locus rewritten with swapped alleles and flipped strands, then harmonised back against our own alleles, with A/T and C/G variants settled by allele frequency | `alleles.tsv`, `alleles_summary.tsv`, `fig4-alleles.html` |
| | `four-files.html` | figure 1, the shape of each file; plain HTML, no data | |
| | `person_picker.js` | the "pick a person" menu of figure 2, shared by R and Python | |

The identity check uses the strongest eQTL genes of the build's own genome-wide scan
(`data/work/loci/cis_scan_lead.tsv`, from step 5 of the build), so keep `data/work/loci/` if you
tidy up after building. Steps 3 and 4 call `plink2`, which is in both conda environments.

## Run it

From the repository root, in the `statgen-r` environment:

```bash
bash posts/1.1-meet-the-cohort/run_all.sh data results/post-1.1               # R track
TRACK=python bash posts/1.1-meet-the-cohort/run_all.sh data results/post-1.1  # Python track
PYTHON=$(conda run -n statgen-py which python) \
  bash posts/1.1-meet-the-cohort/check.sh data results/post-1.1-check         # both, and compare
```

It takes a few minutes and a few GB of memory (most of it reading the count matrix). On a
cluster, run it on a compute node: `sbatch posts/1.1-meet-the-cohort/run.sbatch data` (edit
`--constraint` to a node type of yours). Set `LOCUS` (default `L01`) for the locus drawn in
figures 2 and 4. For a quick trial on the chromosome 22 test build, add
`STATGEN_CONFIG=tests/config_test.json`; its mock expression data have few eQTLs, so the identity
check there is weak.

## On the site

The post is `2026-11-28-finemap-1-1-meet-the-cohort.md` (goes in `src/content/blog/`). The figures
go in `public/finemap/1.1/`, using the Python pages, which load plotly.js from a CDN and stay small:

| Page | From |
|---|---|
| `four-files.html` | `four-files.html` |
| `one-person.html` | `fig2-one-person.html` |
| `id-checks.html` | `fig3-id-checks.html` |
| `alleles.html` | `fig4-alleles.html` |
