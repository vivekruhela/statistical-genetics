#!/usr/bin/env Rscript
# Post 1.1, step 3 (figure 3): do the files really belong to the same people?
#
# Two checks that use the data themselves rather than the labels.
#  - Sex check: XIST (expressed from the inactive X) against five Y-chromosome genes, from the
#    expression file, compared with the sex recorded in samples.tsv.
#  - Identity check: each RNA sample's expression at strong eQTL genes is compared with the
#    genotypes of every person. Its own genome should fit far better than anyone else's. To show
#    what a mix-up looks like, a copy of the expression file has three pairs of labels swapped.
#   OUT/sex_check.tsv, OUT/identity_check.tsv, OUT/identity_one.tsv, OUT/fig3-id-checks.html
# The eQTL genes come from the build's genome-wide scan (work/loci/cis_scan_lead.tsv, step 5).
# Needs plink2 on the PATH.
# Usage: Rscript posts/1.1-meet-the-cohort/03_id_checks.R data results/post-1.1
# Python twin: 03_id_checks.py (same tables).
source("lib/statgen.R")
source("lib/figures.R")
args <- commandArgs(trailingOnly = TRUE)
D <- args[1]; OUT <- args[2]
C <- file.path(D, "cohort")
N_GENES <- 300   # at most this many of the strongest eQTL genes (p < 1e-10) for the identity check
XIST <- "ENSG00000229807"
YGENES <- c(ENSG00000129824 = "RPS4Y1", ENSG00000067048 = "DDX3Y", ENSG00000012817 = "KDM5D",
            ENSG00000198692 = "EIF1AY", ENSG00000183878 = "UTY")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
samples <- fread(file.path(C, "samples.tsv"))
setorder(samples, sample)
ids <- samples$sample
n <- length(ids)

# ---- sex check --------------------------------------------------------------------------------
cnt <- fread(file.path(C, "expression", "counts.tsv.gz"))
cnt <- cnt[gene_id %in% c(XIST, names(YGENES))]
missing <- setdiff(c(XIST, names(YGENES)), cnt$gene_id)
if (length(missing)) stop("sex-check genes missing from counts.tsv.gz: ", paste(sort(missing), collapse = ", "))
sf <- fread(file.path(C, "expression", "size_factors.tsv"))
sf <- setNames(sf$size_factor, sf$sample)[ids]
lg <- log2(sweep(as.matrix(cnt[, ..ids]), 2, sf, "/") + 1)                  # log2 normalised counts
rownames(lg) <- cnt$gene_id
sex <- data.table(sample = ids, recorded_sex = samples$sex, xist = lg[XIST, ],
                  y_genes = colMeans(lg[names(YGENES), , drop = FALSE]))
sex[, expression_sex := ifelse(y_genes > xist, "male", "female")]
sex[, agree := expression_sex == recorded_sex]
write_tsv(sex, file.path(OUT, "sex_check.tsv"))
cat(sprintf("sex check: %d of %d people disagree with the recorded sex\n", sum(!sex$agree), n))

# ---- identity check ---------------------------------------------------------------------------
ex <- fread(file.path(C, "expression", "expression_int.tsv.gz"))
scan <- fread(file.path(D, "work", "loci", "cis_scan_lead.tsv"))
scan <- scan[gene_id %in% ex$gene_id & lead_mlog10p >= 10][order(-lead_mlog10p, gene_id)]
scan <- head(scan[!duplicated(lead_id)], N_GENES)
tmp <- file.path(OUT, "id_check_tmp")
writeLines(scan$lead_id, paste0(tmp, ".ids"))
status <- system2("plink2", c("--silent", "--pfile", file.path(C, "genotypes", "genome", "cohort"),
                              "--extract", paste0(tmp, ".ids"), "--export", "A-transpose", "--out", tmp))
if (status != 0) stop("plink2 failed")
tr <- read_traw(paste0(tmp, ".traw"))                                       # ALT allele counts
file.remove(paste0(tmp, c(".ids", ".traw", ".log")))
g <- tr$g[scan$lead_id, ids, drop = FALSE]

# standardise each row (gene or variant) across people
z <- function(m) {
  m <- m - rowMeans(m)
  m / sqrt(rowMeans(m^2))
}
# what each genome predicts for each gene: its lead variant's dosage, standardised and multiplied
# by the eQTL's correlation (so strong eQTLs count most). score[j, i] = how well RNA sample j fits
# genome i: the average, over genes, of (expression of j) x (prediction from i). Around 0 for a
# stranger, clearly above for a match.
G <- z(g) * scan$lead_r                                                    # genes x genomes
scores <- function(E) crossprod(z(E), G) / nrow(G)                         # RNA samples x genomes
summarise <- function(S, swapped) {
  own <- diag(S)
  other <- S
  diag(other) <- -Inf
  best <- apply(other, 1, which.max)
  data.table(sample = ids, swapped = swapped, own_score = own, best_other_score = apply(other, 1, max),
             best_other_genome = ids[best], flagged = apply(other, 1, max) > own)
}
E <- as.matrix(ex[match(scan$gene_id, gene_id), ..ids])
real <- summarise(scores(E), FALSE)
# three planted mix-ups: RNA samples k and m trade labels (positions as in the Python twin, plus 1)
pairs <- rbind(c(0.05, 0.55), c(0.25, 0.75), c(0.45, 0.95))
pairs <- matrix(round(n * pairs) + 1, ncol = 2)
perm <- seq_len(n)
for (p in seq_len(nrow(pairs))) perm[pairs[p, ]] <- pairs[p, 2:1]
Es <- E[, perm]                     # column j now holds the RNA of person perm[j], labelled ids[j]
swap <- summarise(scores(Es), perm != seq_len(n))
tab <- rbind(real[, data := "as built"], swap[, data := "three pairs swapped"])
write_tsv(tab, file.path(OUT, "identity_check.tsv"))
one <- pairs[1, 1]
S <- scores(E)
write_tsv(data.table(rna_sample = ids[one], genome = ids, score = S[one, ]), file.path(OUT, "identity_one.tsv"))
cat(sprintf(paste0("identity check on %d eQTL genes: as built, %d of %d RNA samples fit another genome ",
                   "better; with 3 swapped pairs, %d flagged (%d of %d swapped)\n"),
            nrow(G), sum(real$flagged), n, sum(swap$flagged), sum(swap$flagged & swap$swapped), sum(swap$swapped)))
cat(sprintf("own-genome score: median %.3f, lowest %.3f; best other: median %.3f, highest %.3f\n",
            median(real$own_score), min(real$own_score), median(real$best_other_score), max(real$best_other_score)))

# ---- figure -----------------------------------------------------------------------------------
title <- function(text) list(text = text, x = 0.5, y = 1, xref = "paper", yref = "paper", xanchor = "center",
                             yanchor = "bottom", yshift = 6, showarrow = FALSE, font = list(size = 15))
noz <- list(zeroline = FALSE)
p1 <- plot_ly()
for (s in list(c("female", "magenta"), c("male", "blue"))) {
  k <- sex$recorded_sex == s[1]
  p1 <- add_trace(p1, type = "scatter", mode = "markers", x = sex$xist[k], y = sex$y_genes[k],
                  name = paste("recorded", s[1]), legendgroup = s[1],
                  marker = list(color = COLORS[[s[2]]], size = 6, opacity = 0.6), text = sex$sample[k],
                  hovertemplate = "%{text}<br>XIST %{x:.1f}, Y genes %{y:.1f}<extra></extra>")
}
bad <- sex[agree == FALSE]
p1 <- add_trace(p1, type = "scatter", mode = "markers", x = bad$xist, y = bad$y_genes, name = "disagrees",
                marker = list(color = "rgba(0,0,0,0)", size = 14, line = list(color = COLORS[["orange"]], width = 2)),
                text = bad$sample, hoverinfo = "text") |>
  layout(xaxis = c(noz, list(title = "XIST, log2 normalised count")),
         yaxis = c(noz, list(title = "Y-chromosome genes, log2")), annotations = list(title("Sex check")))
sc <- S[one, ]
p2 <- plot_ly() |>
  add_trace(type = "histogram", x = sc[-one], nbinsx = 40, marker = list(color = "rgba(120,120,120,0.55)"),
            name = "other people's genomes", hovertemplate = "score %{x}<br>%{y} genomes<extra></extra>") |>
  add_trace(type = "scatter", mode = "markers+text", x = sc[one], y = 1, text = "its own genome",
            textposition = "top center", textfont = list(color = COLORS[["orange"]]), showlegend = FALSE,
            marker = list(color = COLORS[["orange"]], size = 13, symbol = "triangle-down"), hoverinfo = "skip") |>
  layout(xaxis = c(noz, list(title = "how well the RNA fits each genome",
                             range = c(min(sc, 0) - 0.02, max(sc) + 0.05))),
         yaxis = c(noz, list(title = "genomes")),
         annotations = list(title(sprintf("Whose genome is RNA %s?", ids[one]))))
lo <- min(swap$own_score, swap$best_other_score) - 0.03
hi <- max(swap$own_score, swap$best_other_score) + 0.03
p3 <- plot_ly()
for (f in list(list(FALSE, "rgba(120,120,120,0.5)", "label correct", 5), list(TRUE, COLORS[["orange"]], "label swapped", 8))) {
  k <- swap$swapped == f[[1]]
  p3 <- add_trace(p3, type = "scatter", mode = "markers", x = swap$own_score[k], y = swap$best_other_score[k],
                  name = f[[3]], marker = list(color = f[[2]], size = f[[4]]), text = swap$sample[k],
                  customdata = swap$best_other_genome[k],
                  hovertemplate = paste0("RNA labelled %{text}<br>fits own label %{x:.2f}<br>",
                                         "best other: %{customdata} (%{y:.2f})<extra></extra>"))
}
p3 <- add_trace(p3, type = "scatter", mode = "lines", x = c(lo, hi), y = c(lo, hi),
                line = list(color = LINE, dash = "dot"), hoverinfo = "skip", showlegend = FALSE) |>
  layout(xaxis = c(noz, list(title = "fit to the genome it is labelled with", range = c(lo, hi))),
         yaxis = c(noz, list(title = "best fit to anyone else", range = c(lo, hi))),
         annotations = list(title("Every RNA sample")))
fig <- subplot(p1, p2, p3, nrows = 1, titleX = TRUE, titleY = TRUE, margin = c(0.045, 0.045, 0, 0)) |>
  base_layout(height = 460, barmode = "overlay",
              legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.25)) |>
  layout(margin = list(l = 60, r = 20, t = 40, b = 110))
save_figure(fig, file.path(OUT, "fig3-id-checks.html"), "Do the files belong to the same people?", min_width = 900)
