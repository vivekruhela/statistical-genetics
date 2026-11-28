#!/usr/bin/env Rscript
# Post 1.1, step 1: an inventory of the files that describe our people, and an ID check.
#
# For every file it records what one row and one column are, how many there are, and how the
# file writes a person's ID. Then it checks that every file holds the same people as
# cohort/samples.tsv, after turning each file's own ID style back into a plain sample ID.
#   OUT/inventory.tsv   one row per file
# Usage: Rscript posts/1.1-meet-the-cohort/01_inventory.R data results/post-1.1 [L01]
# Python twin: 01_inventory.py (same table).
source("lib/statgen.R")
args <- commandArgs(trailingOnly = TRUE)
D <- args[1]; OUT <- args[2]; LOCUS <- if (length(args) > 2) args[3] else "L01"
C <- file.path(D, "cohort")
everyone <- fread(file.path(C, "samples.tsv"))$sample

# number of data lines in a (gzipped) text file, leaving out lines that start with `skip`
lines <- function(path, skip = "#") {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r")
  on.exit(close(con))
  n <- 0
  repeat {
    x <- readLines(con, n = 100000)
    if (!length(x)) break
    n <- n + sum(!startsWith(x, skip))
  }
  n
}
# header fields of a (gzipped) tab-separated file; with prefix, the first line that starts with it
header <- function(path, prefix = NULL) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r")
  on.exit(close(con))
  repeat {
    x <- readLines(con, n = 1)
    if (is.null(prefix) || startsWith(x, prefix)) return(strsplit(x, "\t", fixed = TRUE)[[1]])
  }
}
rel <- function(path) sub(paste0("^", normalizePath(D), "/"), "", normalizePath(path))

rows <- list()
# ids: the person IDs exactly as this file writes them (NULL for files without people)
add <- function(layer, path, fmt, rows_are, cols_are, n_rows, n_cols, ids, to_sample = identity) {
  if (is.null(ids)) {
    rows[[length(rows) + 1]] <<- data.table(layer, file = rel(path), format = fmt, rows_are,
      columns_are = cols_are, n_rows, n_columns = n_cols, people = 0L, people_matched = 0L,
      id_as_written = "", id_rule = "")
    return(invisible())
  }
  clean <- to_sample(ids)
  rows[[length(rows) + 1]] <<- data.table(layer, file = rel(path), format = fmt, rows_are,
    columns_are = cols_are, n_rows, n_columns = n_cols, people = length(unique(clean)),
    people_matched = length(intersect(unique(clean), everyone)), id_as_written = ids[1],
    id_rule = if (identical(clean, ids)) "as is" else "rewritten")
}

# ---- genotypes ----------------------------------------------------------------------------
g <- file.path(C, "genotypes", "genome", "cohort")
psam <- fread(paste0(g, ".psam"))
add("genotypes", paste0(g, ".pgen"), "PLINK 2 (.pgen + .pvar + .psam)", "variants", "people",
    lines(paste0(g, ".pvar")), nrow(psam), psam[["#IID"]])
vcf <- file.path(C, "genotypes", "loci", paste0(LOCUS, ".vcf.gz"))
vh <- header(vcf, "#CHROM")
add("genotypes", vcf, "VCF (bgzipped)", "variants", "people (after 9 fixed columns)",
    lines(vcf), length(vh) - 9, vh[-(1:9)])
traw <- file.path(C, "genotypes", "loci", paste0(LOCUS, ".traw"))
th <- header(traw)
add("genotypes", traw, "PLINK .traw (allele counts)", "variants", "people (after 6 fixed columns)",
    lines(traw, skip = "CHR\t"), length(th) - 6, th[-(1:6)], function(s) sub("^[^_]*_", "", s))
ev <- fread(paste0(g, "_pca.eigenvec"))
add("genotypes", paste0(g, "_pca.eigenvec"), "PLINK 2 eigenvectors", "people", "principal components",
    nrow(ev), ncol(ev) - 1, ev[["#IID"]])

# ---- expression ---------------------------------------------------------------------------
raw <- file.path(D, "geuvadis", "GD660.GeneQuantCount.txt.gz")
if (file.exists(raw)) {  # as downloaded: one column per sequencing library
  rh <- header(raw)
  libs <- setdiff(rh, c("TargetID", "Gene_Symbol", "Chr", "Coord"))
  add("expression", raw, "GEUVADIS count table", "genes (versioned Ensembl IDs)",
      "sequencing libraries (after 4 gene columns)", lines(raw, skip = "TargetID"), length(libs), libs,
      function(s) sub("\\..*", "", s))
}
for (f in list(c("counts.tsv.gz", "read counts"), c("expression_int.tsv.gz", "inverse-normal expression"))) {
  p <- file.path(C, "expression", f[1])
  h <- header(p)
  add("expression", p, paste0("tab-separated matrix, ", f[2]), "genes", "people (after gene_id)",
      lines(p, skip = "gene_id"), length(h) - 1, h[-1])
}
ep <- fread(file.path(C, "expression", "expression_pcs.tsv"))
add("expression", file.path(C, "expression", "expression_pcs.tsv"), "tab-separated table", "people",
    "expression PCs", nrow(ep), ncol(ep) - 1, ep$sample)

# ---- methylation --------------------------------------------------------------------------
p <- file.path(C, "methylation", "methylation_m.tsv.gz")
h <- header(p)
add("methylation", p, "tab-separated matrix, M-values", "CpG sites", "people (after cpg_id)",
    lines(p, skip = "cpg_id"), length(h) - 1, h[-1])
cp <- fread(file.path(C, "methylation", "cpgs.tsv"))
add("methylation", file.path(C, "methylation", "cpgs.tsv"), "tab-separated table", "CpG sites",
    "position and nearby gene", nrow(cp), ncol(cp), NULL)

# ---- clinical -----------------------------------------------------------------------------
cl <- fread(file.path(C, "clinical", "clinical.tsv"))
add("clinical", file.path(C, "clinical", "clinical.tsv"), "tab-separated table", "people", "measurements",
    nrow(cl), ncol(cl) - 1, cl$sample)

# ---- GWAS summary statistics: no people at all ----------------------------------------------
p <- file.path(D, "gwas", "EUR", "trait_q.sumstats.tsv.gz")
add("GWAS", p, "tab-separated summary statistics", "variants", "statistics",
    lines(p, skip = "locus"), length(header(p)), NULL)

inv <- rbindlist(rows)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_tsv(inv, file.path(OUT, "inventory.tsv"))
print(inv[, .(layer, file, n_rows, n_columns, people, people_matched, id_as_written)])
bad <- inv[people > 0 & (people_matched != length(everyone) | people != length(everyone)) & !startsWith(file, "geuvadis")]
if (nrow(bad)) stop(sprintf("these files do not hold exactly the %d people of samples.tsv: %s",
                            length(everyone), paste(bad$file, collapse = ", ")))
cat(sprintf("every cohort file holds the same %d people\n", length(everyone)))
