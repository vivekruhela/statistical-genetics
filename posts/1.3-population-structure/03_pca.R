#!/usr/bin/env Rscript
# Post 1.3, step 3: ancestry. How far apart are the populations, and where does each person sit?
#   Fst [Hudson 1992, as in Bhatia 2013]: for each pair of populations, how much of the allele
#     frequency variation lies between them rather than within them (ratio of averages over the
#     pruned variants, unrelated people only).
#   PCA [Patterson 2006; Price 2006]: on genotypes standardised by the unrelated people's allele
#     frequencies, from the people x people matrix K = Z'Z / m, built block by block. The dropped
#     relatives do not shape the axes; they are projected onto them afterwards, (Z_rel' Z / m) U / lambda.
#     The same again with Europeans only, to see the finer structure that the Yoruba-European axis hides.
# Scores are the unit eigenvectors U (each PC has length 1 over the unrelated people), with the
# sign chosen so that the largest score is positive.
# Outputs
#   OUT/fst.tsv, OUT/pcs.tsv, OUT/pca_eigen.tsv, OUT/pcs_eur.tsv, OUT/pca_eur_eigen.tsv, OUT/fig1-pca.html
# Usage: Rscript posts/1.3-population-structure/03_pca.R data results/post-1.3
# Python twin: 03_pca.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
BLOCK <- 20000L
K_ALL <- 10L; K_EUR <- 5L
POPS <- c("CEU", "GBR", "FIN", "TSI", "YRI")
POP_COLOR <- c(CEU = COLORS[["blue"]], GBR = COLORS[["aqua"]], FIN = COLORS[["magenta"]],
               TSI = COLORS[["yellow"]], YRI = COLORS[["orange"]])
POP_NAME <- c(CEU = "Utah, northern/western European ancestry", GBR = "British", FIN = "Finnish",
              TSI = "Tuscan", YRI = "Yoruba")
PR <- file.path(OUT, "pruned")

ids <- fread(paste0(PR, ".fam"), header = FALSE, colClasses = "character")$V2
n <- length(ids)
info <- fread(file.path(D, "cohort", "samples.tsv"), colClasses = c(sample = "character"))
info <- info[match(ids, sample)]
pop <- info$population
keep <- readLines(file.path(OUT, "keep_unrelated.txt"))
train <- ids %in% keep
m <- length(readLines(paste0(PR, ".bim")))
starts <- seq(1L, m, by = BLOCK)
block <- function(s) read_bed(PR, s, min(m, s + BLOCK - 1L))

# ---- Fst between populations (unrelated people) -----------------------------------------------
pp <- combn(POPS, 2)
num <- den <- numeric(ncol(pp))
for (st in starts) {
  g <- block(st)[, train, drop = FALSE]
  tp <- pop[train]
  cnt <- frq <- list()
  for (q in POPS) {
    gq <- g[, tp == q, drop = FALSE]
    cnt[[q]] <- 2 * rowSums(!is.na(gq))                   # allele count observed
    frq[[q]] <- rowSums(gq, na.rm = TRUE) / cnt[[q]]
  }
  for (j in seq_len(ncol(pp))) {
    a <- pp[1, j]; b <- pp[2, j]
    ok <- cnt[[a]] > 1 & cnt[[b]] > 1
    pa <- frq[[a]][ok]; pb <- frq[[b]][ok]
    num[j] <- num[j] + sum((pa - pb)^2 - pa * (1 - pa) / (cnt[[a]][ok] - 1) - pb * (1 - pb) / (cnt[[b]][ok] - 1))
    den[j] <- den[j] + sum(pa * (1 - pb) + pb * (1 - pa))
  }
}
fst <- data.table(pop1 = pp[1, ], pop2 = pp[2, ], fst = num / den)
write_tsv(fst, file.path(OUT, "fst.tsv"))
print(fst)

# ---- PCA ----------------------------------------------------------------------------------------
pca <- function(fit, project, k) {         # fitted on people `fit`; people `project` are projected
  K <- matrix(0, sum(fit), sum(fit)); P <- matrix(0, sum(project), sum(fit)); mm <- 0
  for (st in starts) {
    g <- block(st)
    gf <- g[, fit, drop = FALSE]
    p <- rowMeans(gf, na.rm = TRUE) / 2
    ok <- which(p > 0 & p < 1)
    mu <- 2 * p[ok]; sd <- sqrt(2 * p[ok] * (1 - p[ok]))
    zf <- (gf[ok, , drop = FALSE] - mu) / sd
    zf[is.na(zf)] <- 0
    K <- K + crossprod(zf)
    if (sum(project)) {
      zp <- (g[ok, project, drop = FALSE] - mu) / sd
      zp[is.na(zp)] <- 0
      P <- P + crossprod(zp, zf)
    }
    mm <- mm + length(ok)
  }
  K <- K / mm; P <- P / mm
  e <- eigen(K, symmetric = TRUE)
  lam <- e$values[seq_len(k)]; U <- e$vectors[, seq_len(k), drop = FALSE]
  for (j in seq_len(k)) if (U[which.max(abs(U[, j])), j] < 0) U[, j] <- -U[, j]
  eig <- data.table(pc = paste0("PC", seq_len(k)), eigenvalue = lam, variance_share = lam / sum(diag(K)))
  list(U = U, proj = sweep(P %*% U, 2, lam, "/"), eig = eig, m = mm)
}

score_table <- function(r, fit, project, k) {
  cols <- paste0("PC", seq_len(k))
  a <- data.table(sample = ids[fit], set = rep("unrelated", sum(fit)), r$U)
  b <- data.table(sample = ids[project], set = rep("projected", sum(project)), matrix(r$proj, ncol = k))
  setnames(a, c("sample", "set", cols)); setnames(b, c("sample", "set", cols))
  out <- rbind(a, b)
  out[, `:=`(population = info$population[match(sample, ids)], superpopulation = info$superpopulation[match(sample, ids)])]
  out <- out[order(match(sample, ids))]
  setcolorder(out, c("sample", "population", "superpopulation", "set", cols))
  out
}

r <- pca(train, !train, K_ALL)
pcs <- score_table(r, train, !train, K_ALL)
write_tsv(pcs, file.path(OUT, "pcs.tsv"))
write_tsv(r$eig, file.path(OUT, "pca_eigen.tsv"))
cat(sprintf("PCA on %d unrelated people and %d variants; %d projected\n", sum(train), r$m, sum(!train)))
print(r$eig)

eur <- pop != "YRI"
re <- pca(train & eur, !train & eur, K_EUR)
pcs_eur <- score_table(re, train & eur, !train & eur, K_EUR)
write_tsv(pcs_eur, file.path(OUT, "pcs_eur.tsv"))
write_tsv(re$eig, file.path(OUT, "pca_eur_eigen.tsv"))
print(re$eig)

# ---- figure 1: everyone, and Europeans only -----------------------------------------------------
share <- function(e, j) sprintf("PC%d (%.1f%% of variance)", j, 100 * e$variance_share[j])
f1 <- plot_ly()
for (panel in 1:2) {
  tab <- if (panel == 1) pcs else pcs_eur
  xa <- if (panel == 1) "x" else "x2"; ya <- if (panel == 1) "y" else "y2"
  for (q in POPS) for (st in c("unrelated", "projected")) {
    t <- tab[population == q & set == st]
    if (!nrow(t)) next
    proj <- st == "projected"
    f1 <- add_trace(f1, x = t$PC1, y = t$PC2, type = "scatter", mode = "markers", xaxis = xa, yaxis = ya,
                    legendgroup = q, name = paste0(POP_NAME[[q]], if (proj) " (relative, projected)" else ""),
                    showlegend = panel == 1 && (!proj || !nrow(tab[population == q & set == "unrelated"])),
                    marker = list(color = POP_COLOR[[q]], size = if (proj) 10 else 7,
                                  symbol = if (proj) "diamond-open" else "circle",
                                  line = list(width = if (proj) 1.5 else 0, color = POP_COLOR[[q]]), opacity = 0.8),
                    text = sprintf("%s (%s%s)", t$sample, q, if (proj) ", projected" else ""),
                    hovertemplate = "%{text}<br>PC1 %{x:.3f}, PC2 %{y:.3f}<extra></extra>")
  }
}
f1 <- base_layout(f1, legend = list(orientation = "h", y = -0.2),
  xaxis = list(domain = c(0, 0.46), title = share(r$eig, 1), gridcolor = LINE, zeroline = FALSE),
  yaxis = list(title = share(r$eig, 2), gridcolor = LINE, zeroline = FALSE),
  xaxis2 = list(domain = c(0.56, 1), title = share(re$eig, 1), gridcolor = LINE, zeroline = FALSE, anchor = "y2"),
  yaxis2 = list(title = share(re$eig, 2), gridcolor = LINE, zeroline = FALSE, anchor = "x2"),
  annotations = list(
    list(text = "Everyone", x = 0, y = 1.08, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE, font = list(size = 14)),
    list(text = "Europeans only", x = 0.56, y = 1.08, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE,
         font = list(size = 14, color = INK2))))
save_figure(f1, file.path(OUT, "fig1-pca.html"), "Ancestry at a glance")
