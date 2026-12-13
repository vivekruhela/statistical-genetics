#!/usr/bin/env Rscript
# Post 1.3, step 2: relatives. Who in the cohort shares more DNA than strangers do?
# We plant a small family of our own, so the check has an answer key, then compare every pair two ways:
#   KING-robust kinship [Manichaikul 2010], from counts of shared heterozygotes and of opposite
#     homozygotes. It needs no allele frequencies, so it is not fooled by ancestry.
#   the usual genetic relationship (GRM) kinship, from genotypes standardised by the allele
#     frequencies of everyone pooled. Between people of the same ancestry it runs high.
# The planted family (each parent passes on one allele per variant):
#   P13_DUP  the same YRI person again, with 0.1% of genotypes miscalled   (a duplicate)
#   P13_C1   child of two GBR people A and B
#   P13_C2   another child of A and B                                     (C1's full sibling)
#   P13_G    child of C1 and a TSI person                                  (A's and B's grandchild)
# Outputs
#   OUT/planted_family.tsv, OUT/kinship_pairs.tsv.gz, OUT/relatives_summary.tsv,
#   OUT/relatives_real.tsv, OUT/keep_unrelated.txt, OUT/fig2-relatives.html
# Usage: Rscript posts/1.3-population-structure/02_relatives.R data results/post-1.3
# Python twin: 02_relatives.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
DUP_ERROR <- 0.001                         # share of a duplicate's genotypes that are miscalled
CUTS <- c(0.0442, 0.0884, 0.177, 0.354)    # KING kinship: 3rd degree, 2nd, 1st, duplicate
DEGREES <- c("unrelated", "3rd degree", "2nd degree", "1st degree", "duplicate")
DROP_AT <- 0.0884                          # drop one of each pair this close or closer
PO_IBS0 <- 0.005                           # 1st degree with fewer opposite homozygotes: parent-offspring
BLOCK <- 20000L
PR <- file.path(OUT, "pruned")

ids <- fread(paste0(PR, ".fam"), header = FALSE, colClasses = "character")$V2
n <- length(ids)
info <- fread(file.path(D, "cohort", "samples.tsv"), colClasses = c(sample = "character"))
info <- info[match(ids, sample)]
pop <- info$population
m <- length(readLines(paste0(PR, ".bim")))
starts <- seq(1L, m, by = BLOCK)
block <- function(s) read_bed(PR, s, min(m, s + BLOCK - 1L))

pick <- function(population, stream, k) {   # k people of a population, in an order fixed by det_unif
  idx <- which(pop == population)
  idx[order(det_unif(stream, idx), method = "radix")][seq_len(k)]
}
a <- pick("GBR", 311, 2); b <- a[2]; a <- a[1]
d <- pick("TSI", 312, 1)
s <- pick("YRI", 313, 1)
parents <- c(a, b, d, s)
gp <- do.call(rbind, lapply(starts, function(st) block(st)[, parents, drop = FALSE]))
pos <- seq_len(m)
gamete <- function(g, stream)              # a heterozygote passes either allele
  ifelse(!is.na(g) & g == 1, as.numeric(det_unif(stream, pos) < 0.5), g / 2)
g_a <- gp[, 1]; g_b <- gp[, 2]; g_d <- gp[, 3]; g_s <- gp[, 4]
dup <- ifelse(det_unif(321, pos) < DUP_ERROR, (g_s + 1) %% 3, g_s)
c1 <- gamete(g_a, 331) + gamete(g_b, 332)
c2 <- gamete(g_a, 333) + gamete(g_b, 334)
gc <- gamete(c1, 335) + gamete(g_d, 336)
planted <- cbind(dup, c1, c2, gc)
new_ids <- c("P13_DUP", "P13_C1", "P13_C2", "P13_G")
all_ids <- c(ids, new_ids)
all_pop <- c(pop, "YRI", "GBR", "GBR", "GBR/TSI")
N <- length(all_ids)
A <- ids[a]; B <- ids[b]; Dd <- ids[d]; S <- ids[s]
family <- data.table(
  id1 = c(S, A, B, A, B, "P13_C1", "P13_C1", Dd, A, B, "P13_C2"),
  id2 = c("P13_DUP", "P13_C1", "P13_C1", "P13_C2", "P13_C2", "P13_C2", "P13_G", "P13_G", "P13_G", "P13_G", "P13_G"),
  relation = c("duplicate", rep("parent-offspring", 4), "full siblings", "parent-offspring", "parent-offspring",
               "grandparent", "grandparent", "aunt or uncle"),
  expected_kinship = c(0.5, rep(0.25, 7), 0.125, 0.125, 0.125))
write_tsv(family, file.path(OUT, "planted_family.tsv"))

# ---- pair counts, block by block ------------------------------------------------------------------
hethet <- ibs0 <- grm <- matrix(0, N, N)
nhet <- numeric(N); m_grm <- 0
for (st in starts) {
  en <- min(m, st + BLOCK - 1L)
  g <- cbind(block(st), planted[st:en, , drop = FALSE])
  is_g <- function(v) { x <- !is.na(g) & g == v; storage.mode(x) <- "double"; x }
  het <- is_g(1); hom2 <- is_g(2); hom0 <- is_g(0)
  hethet <- hethet + crossprod(het)
  ibs0 <- ibs0 + crossprod(hom2, hom0) + crossprod(hom0, hom2)
  nhet <- nhet + colSums(het)
  p <- rowMeans(g, na.rm = TRUE) / 2                    # pooled allele frequency
  ok <- which(p > 0 & p < 1)
  z <- (g[ok, , drop = FALSE] - 2 * p[ok]) / sqrt(2 * p[ok] * (1 - p[ok]))
  z[is.na(z)] <- 0                                       # a missing genotype counts as average
  grm <- grm + crossprod(z)
  m_grm <- m_grm + length(ok)
}
king <- (hethet - 2 * ibs0) / outer(nhet, nhet, "+")
grm_kin <- grm / m_grm / 2                               # GRM entries estimate twice the kinship

ut <- which(upper.tri(king), arr.ind = TRUE)
ut <- ut[order(ut[, 1], ut[, 2]), , drop = FALSE]        # row by row, as numpy's triu_indices
i1 <- ut[, 1]; i2 <- ut[, 2]
rel <- setNames(c(family$relation, family$relation),
                c(paste(family$id1, family$id2, sep = "|"), paste(family$id2, family$id1, sep = "|")))
pairs <- data.table(id1 = all_ids[i1], id2 = all_ids[i2], pop1 = all_pop[i1], pop2 = all_pop[i2],
                    king = king[ut], ibs0 = ibs0[ut] / m, grm = grm_kin[ut])
pairs[, degree := DEGREES[findInterval(king, CUTS) + 1L]]
pairs[degree == "1st degree", degree := ifelse(ibs0 < PO_IBS0, "1st degree, parent-offspring", "1st degree, siblings")]
pairs[, planted := unname(rel[paste(id1, id2, sep = "|")])]
pairs[is.na(planted), planted := ""]
pairs[, degree_grm := DEGREES[findInterval(grm, CUTS) + 1L]]
write_tsv(pairs, file.path(OUT, "kinship_pairs.tsv.gz"))

# ---- what each method calls related -----------------------------------------------------------------
is_planted <- pairs$planted != ""
both_real <- !startsWith(pairs$id1, "P13_") & !startsWith(pairs$id2, "P13_")
same <- pairs$pop1 == pairs$pop2
summ <- function(method, deg) {
  flagged <- deg != "unrelated"
  data.table(method = method, pairs_flagged = sum(flagged), planted_found = sum(flagged & is_planted),
             planted_pairs = sum(is_planted), real_pairs_flagged = sum(flagged & both_real),
             real_flagged_both_yri = sum(flagged & both_real & pairs$pop1 == "YRI" & same),
             real_flagged_both_eur = sum(flagged & both_real & same & pairs$pop1 != "YRI"),
             real_flagged_mixed = sum(flagged & both_real & !same))
}
summary <- rbind(summ("KING-robust", pairs$degree), summ("GRM, pooled allele frequencies", pairs$degree_grm))
write_tsv(summary, file.path(OUT, "relatives_summary.tsv"))

real <- pairs[both_real & degree != "unrelated"][order(-king)]
write_tsv(real[, .(id1, id2, pop1, pop2, king, ibs0, degree)], file.path(OUT, "relatives_real.tsv"))

# one of each close pair goes: whoever has the most close relatives first, then the later in samples.tsv
close <- real[king >= DROP_AT]
l1 <- close$id1; l2 <- close$id2
dropped <- character(0)
while (length(l1)) {
  cnt <- table(c(l1, l2))
  top <- names(cnt)[cnt == max(cnt)]
  out <- top[which.max(match(top, ids))]
  dropped <- c(dropped, out)
  keep_link <- l1 != out & l2 != out
  l1 <- l1[keep_link]; l2 <- l2[keep_link]
}
writeLines(setdiff(ids, dropped), file.path(OUT, "keep_unrelated.txt"))
print(summary)
cat(sprintf("real related pairs (3rd degree or closer): %d; dropped %d: %s\n", nrow(real), length(dropped),
            if (length(dropped)) paste(dropped, collapse = ", ") else "none"))
print(merge(family, pairs[, .(id1, id2, king, ibs0, degree)], by = c("id1", "id2"), sort = FALSE))

# ---- figure 2: KING kinship against opposite homozygotes, and GRM against KING -------------------
k <- pairs[king > 0.02 | planted != "" | (seq_len(.N) - 1L) %% 20L == 0L]
k[, group := fcase(planted == "", "unrelated pair", planted == "duplicate", "planted: duplicate",
                   planted == "parent-offspring", "planted: parent-offspring",
                   planted == "full siblings", "planted: full siblings", default = "planted: 2nd degree")]
k[, col := fcase(group == "planted: duplicate", COLORS[["magenta"]], group == "planted: parent-offspring", COLORS[["orange"]],
                 group == "planted: full siblings", COLORS[["green"]], group == "planted: 2nd degree", COLORS[["yellow"]],
                 pop1 != pop2, "rgba(82,81,78,0.35)", pop1 == "YRI", "rgba(27,175,122,0.55)", default = "rgba(42,120,214,0.45)")]
k[, text := sprintf("%s and %s (%s, %s)<br>%s", id1, id2, pop1, pop2, ifelse(planted == "", degree, planted))]
f2 <- plot_ly()
for (gname in c("unrelated pair", "planted: duplicate", "planted: parent-offspring", "planted: full siblings", "planted: 2nd degree")) {
  kk <- k[group == gname]
  if (!nrow(kk)) next
  sz <- if (gname == "unrelated pair") 4 else 10
  f2 <- add_trace(f2, x = kk$ibs0, y = kk$king, type = "scatter", mode = "markers", name = gname, legendgroup = gname,
                  marker = list(color = kk$col, size = sz), text = kk$text,
                  hovertemplate = "%{text}<br>KING %{y:.3f}, opposite homozygotes %{x:.3f}<extra></extra>")
  f2 <- add_trace(f2, x = kk$king, y = kk$grm, type = "scatter", mode = "markers", name = gname, legendgroup = gname,
                  showlegend = FALSE, xaxis = "x2", yaxis = "y2", marker = list(color = kk$col, size = sz), text = kk$text,
                  hovertemplate = "%{text}<br>KING %{x:.3f}, GRM %{y:.3f}<extra></extra>")
}
cut_lines <- c(lapply(unname(CUTS), function(c) list(type = "line", xref = "x domain", yref = "y", x0 = 0, x1 = 1, y0 = c, y1 = c,
                                             line = list(color = INK2, dash = "dot", width = 1))),
               list(list(type = "line", xref = "x2", yref = "y2", x0 = -0.1, x1 = 0.55, y0 = -0.1, y1 = 0.55,
                         line = list(color = INK2, dash = "dash", width = 1))))
labels <- c(mapply(function(lab, c) list(text = lab, x = 1, y = c, xref = "x domain", yref = "y", xanchor = "right",
                                         yanchor = "bottom", showarrow = FALSE, font = list(size = 10, color = INK2)),
                   c("3rd", "2nd", "1st", "duplicate"), CUTS, SIMPLIFY = FALSE, USE.NAMES = FALSE),
            list(list(text = "Who is related?", x = 0, y = 1.08, xref = "paper", yref = "paper", xanchor = "left",
                      showarrow = FALSE, font = list(size = 14)),
                 list(text = "Two ways to measure it", x = 0.56, y = 1.08, xref = "paper", yref = "paper",
                      xanchor = "left", showarrow = FALSE, font = list(size = 14))))
f2 <- base_layout(f2, legend = list(orientation = "h", y = -0.18),
  xaxis = list(domain = c(0, 0.46), title = "share of variants with opposite homozygotes", gridcolor = LINE, zeroline = FALSE),
  yaxis = list(title = "KING-robust kinship", gridcolor = LINE, zeroline = FALSE),
  xaxis2 = list(domain = c(0.56, 1), title = "KING-robust kinship", gridcolor = LINE, zeroline = FALSE, anchor = "y2"),
  yaxis2 = list(title = "GRM kinship, pooled frequencies", gridcolor = LINE, zeroline = FALSE, anchor = "x2"),
  shapes = cut_lines, annotations = labels)
save_figure(f2, file.path(OUT, "fig2-relatives.html"), "Who is related?")
