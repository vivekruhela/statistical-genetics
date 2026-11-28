#!/usr/bin/env python
"""Post 1.1, step 1: an inventory of the files that describe our people, and an ID check.

For every file it records what one row and one column are, how many there are, and how the
file writes a person's ID. Then it checks that every file holds the same people as
cohort/samples.tsv, after turning each file's own ID style back into a plain sample ID.
  OUT/inventory.tsv   one row per file
Usage: python posts/1.1-meet-the-cohort/01_inventory.py data results/post-1.1 [L01]
R twin: 01_inventory.R (same table).
"""
import gzip
import os
import re
import sys

import pandas as pd

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402

D, OUT = sys.argv[1:3]
LOCUS = sys.argv[3] if len(sys.argv) > 3 else "L01"
C = f"{D}/cohort"
people = pd.read_csv(f"{C}/samples.tsv", sep="\t")["sample"].tolist()
everyone = set(people)


def lines(path, skip="#"):
    """Number of data lines in a (gzipped) text file, leaving out lines that start with `skip`."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return sum(1 for x in fh if not x.startswith(skip))


def header(path, prefix=None):
    """The header fields of a (gzipped) tab-separated file; with prefix, the first line that starts with it."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for x in fh:
            if prefix is None or x.startswith(prefix):
                return x.rstrip("\n").split("\t")


rows = []


def add(layer, path, fmt, rows_are, cols_are, n_rows, n_cols, ids, to_sample=lambda s: s):
    """ids: the person IDs exactly as this file writes them (None for files without people)."""
    rel = os.path.relpath(path, D)
    if ids is None:
        rows.append(dict(layer=layer, file=rel, format=fmt, rows_are=rows_are, columns_are=cols_are,
                         n_rows=n_rows, n_columns=n_cols, people=0, people_matched=0, id_as_written="",
                         id_rule=""))
        return
    clean = [to_sample(s) for s in ids]
    rows.append(dict(layer=layer, file=rel, format=fmt, rows_are=rows_are, columns_are=cols_are,
                     n_rows=n_rows, n_columns=n_cols, people=len(set(clean)),
                     people_matched=len(set(clean) & everyone), id_as_written=ids[0],
                     id_rule="as is" if clean == list(ids) else "rewritten"))


# ---- genotypes ----------------------------------------------------------------------------
g = f"{C}/genotypes/genome/cohort"
psam = pd.read_csv(g + ".psam", sep="\t")
add("genotypes", g + ".pgen", "PLINK 2 (.pgen + .pvar + .psam)", "variants", "people",
    lines(g + ".pvar"), len(psam), psam["#IID"].tolist())
vcf = f"{C}/genotypes/loci/{LOCUS}.vcf.gz"
vh = header(vcf, "#CHROM")
add("genotypes", vcf, "VCF (bgzipped)", "variants", "people (after 9 fixed columns)",
    lines(vcf), len(vh) - 9, vh[9:])
traw = f"{C}/genotypes/loci/{LOCUS}.traw"
th = header(traw)
add("genotypes", traw, "PLINK .traw (allele counts)", "variants", "people (after 6 fixed columns)",
    lines(traw, skip="CHR\t"), len(th) - 6, th[6:], lambda s: re.sub(r"^[^_]*_", "", s))
ev = pd.read_csv(g + "_pca.eigenvec", sep="\t")
add("genotypes", g + "_pca.eigenvec", "PLINK 2 eigenvectors", "people", "principal components",
    len(ev), ev.shape[1] - 1, ev["#IID"].tolist())

# ---- expression ---------------------------------------------------------------------------
raw = f"{D}/geuvadis/GD660.GeneQuantCount.txt.gz"
if os.path.exists(raw):  # as downloaded: one column per sequencing library
    rh = header(raw)
    libs = [x for x in rh if x not in ("TargetID", "Gene_Symbol", "Chr", "Coord")]
    add("expression", raw, "GEUVADIS count table", "genes (versioned Ensembl IDs)",
        "sequencing libraries (after 4 gene columns)", lines(raw, skip="TargetID"), len(libs), libs,
        lambda s: s.split(".")[0])
for f, what in [("counts.tsv.gz", "read counts"), ("expression_int.tsv.gz", "inverse-normal expression")]:
    p = f"{C}/expression/{f}"
    h = header(p)
    add("expression", p, f"tab-separated matrix, {what}", "genes", "people (after gene_id)",
        lines(p, skip="gene_id"), len(h) - 1, h[1:])
ep = pd.read_csv(f"{C}/expression/expression_pcs.tsv", sep="\t")
add("expression", f"{C}/expression/expression_pcs.tsv", "tab-separated table", "people",
    "expression PCs", len(ep), ep.shape[1] - 1, ep["sample"].tolist())

# ---- methylation --------------------------------------------------------------------------
p = f"{C}/methylation/methylation_m.tsv.gz"
h = header(p)
add("methylation", p, "tab-separated matrix, M-values", "CpG sites", "people (after cpg_id)",
    lines(p, skip="cpg_id"), len(h) - 1, h[1:])
cp = pd.read_csv(f"{C}/methylation/cpgs.tsv", sep="\t")
add("methylation", f"{C}/methylation/cpgs.tsv", "tab-separated table", "CpG sites",
    "position and nearby gene", len(cp), cp.shape[1], None)

# ---- clinical -----------------------------------------------------------------------------
cl = pd.read_csv(f"{C}/clinical/clinical.tsv", sep="\t")
add("clinical", f"{C}/clinical/clinical.tsv", "tab-separated table", "people", "measurements",
    len(cl), cl.shape[1] - 1, cl["sample"].tolist())

# ---- GWAS summary statistics: no people at all ----------------------------------------------
p = f"{D}/gwas/EUR/trait_q.sumstats.tsv.gz"
add("GWAS", p, "tab-separated summary statistics", "variants", "statistics",
    lines(p, skip="locus"), len(header(p)), None)

inv = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
sg.write_tsv(inv, f"{OUT}/inventory.tsv")
print(inv[["layer", "file", "n_rows", "n_columns", "people", "people_matched", "id_as_written"]].to_string(index=False))
bad = inv[(inv.people > 0) & ((inv.people_matched != len(people)) | (inv.people != len(people)))]
bad = bad[~bad.file.str.startswith("geuvadis")]  # the raw download has extra people by design
if len(bad):
    sys.exit(f"these files do not hold exactly the {len(people)} people of samples.tsv:\n{bad.file.tolist()}")
print(f"every cohort file holds the same {len(people)} people")
