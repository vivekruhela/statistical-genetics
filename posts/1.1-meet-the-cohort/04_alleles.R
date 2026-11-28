#!/usr/bin/env Rscript
# Post 1.1, step 4 (figure 4): lining up alleles between two files.
#
# Takes the European GWAS summary statistics at one locus and writes them the way another group
# might have: for every 3rd variant the effect is reported for the other allele, and every 4th
# variant is written on the opposite DNA strand (both can happen to the same variant). Then it
# harmonises that file against the cohort's own alleles, the way you would with a file you
# downloaded, and checks the result against the untouched statistics.
#   OUT/alleles.tsv          one row per variant: what the file says, what we decided, and why
#   OUT/alleles_summary.tsv  counts per decision, and how many decisions were wrong
#   OUT/fig4-alleles.html
# Usage: Rscript posts/1.1-meet-the-cohort/04_alleles.R data results/post-1.1 [L01]
# Python twin: 04_alleles.py (same tables).
source("lib/statgen.R")
source("lib/figures.R")
args <- commandArgs(trailingOnly = TRUE)
D <- args[1]; OUT <- args[2]; LOCUS <- if (length(args) > 2) args[3] else "L01"
C <- file.path(D, "cohort")
AMBIGUOUS <- 0.10   # A/T and C/G variants with allele frequency within this of 50% are dropped
COMP <- c(A = "T", T = "A", C = "G", G = "C")
comp <- function(a) unname(COMP[a])
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# the cohort's own alleles and the European (and Yoruba) frequency of the ALT allele
samples <- fread(file.path(C, "samples.tsv"))
tr <- read_traw(file.path(C, "genotypes", "loci", paste0(LOCUS, ".traw")))
ours <- tr$info[, .(chr, pos, ref, alt)]
ours[, af_cohort := rowMeans(tr$g[, samples[superpopulation == "EUR", sample], drop = FALSE]) / 2]
ours[, af_yoruba := rowMeans(tr$g[, samples[superpopulation == "AFR", sample], drop = FALSE]) / 2]

# the GWAS as built, and the same GWAS as "someone else" wrote it
ss <- fread(file.path(D, "gwas", "EUR", "trait_q.sumstats.tsv.gz"))[locus == LOCUS][order(pos)]
i <- seq_len(nrow(ss))
swap <- i %% 3 == 0; strand <- i %% 4 == 0
theirs <- data.table(row = i, pos = ss$pos,
                     effect_allele = ifelse(swap, ss$ref, ss$effect_allele),
                     other_allele = ifelse(swap, ss$effect_allele, ss$ref),
                     eaf = ifelse(swap, 1 - ss$af, ss$af), z = ifelse(swap, -ss$z, ss$z))
theirs[strand, `:=`(effect_allele = comp(effect_allele), other_allele = comp(other_allele))]

# ---- harmonise: match on position, then decide allele by allele ----------------------------
# (a position can hold more than one variant, so a row of theirs can meet several of ours)
m <- merge(theirs, ours, by = "pos")
setorder(m, row, alt)
m[, `:=`(cea = comp(effect_allele), coa = comp(other_allele))]
# A/T or C/G: the other strand looks exactly like a swap
m[, palin := effect_allele == coa & ((effect_allele == ref & other_allele == alt) |
                                     (effect_allele == alt & other_allele == ref))]
m[, near_half := abs(eaf - 0.5) < AMBIGUOUS]
# for A/T and C/G, only the allele frequency can tell: keep the reading that agrees with ours
m[, freq_says_same := abs(eaf - af_cohort) <= abs((1 - eaf) - af_cohort)]
m[, decision := fcase(
  palin & near_half, "A/T or C/G near 50%: dropped",
  palin & freq_says_same, "A/T or C/G: kept, frequency agrees",
  palin, "A/T or C/G: flipped, frequency disagrees",
  effect_allele == alt & other_allele == ref, "same alleles",
  effect_allele == ref & other_allele == alt, "alleles swapped: flipped",
  cea == alt & coa == ref, "other strand",
  cea == ref & coa == alt, "other strand and swapped: flipped",
  default = "alleles do not match: dropped")]
# a row of theirs that fits one of our variants at that position drops its other pairings
ok_rows <- m[decision != "alleles do not match: dropped", unique(row)]
m <- m[!(decision == "alleles do not match: dropped" & row %in% ok_rows)]
flip <- m$decision %in% c("A/T or C/G: flipped, frequency disagrees", "alleles swapped: flipped",
                          "other strand and swapped: flipped")
keep <- !endsWith(m$decision, "dropped")
m[, eaf_harmonised := ifelse(keep, ifelse(flip, 1 - eaf, eaf), NA_real_)]
m[, z_harmonised := ifelse(keep, ifelse(flip, -z, z), NA_real_)]
m[, `:=`(z_true = ss$z[row], af_gwas = ss$af[row], was_swapped = swap[row], was_other_strand = strand[row])]
# wrong: kept, but the harmonised effect is not the one the GWAS really measured
m[, wrong := keep & abs(z_harmonised - z_true) > 1e-9]
m[is.na(wrong), wrong := FALSE]
out <- m[, .(chr, pos, ref, alt, effect_allele, other_allele, eaf, af_cohort, af_yoruba, z, was_swapped,
             was_other_strand, decision, eaf_harmonised, z_harmonised, z_true, af_gwas, wrong)]
write_tsv(out, file.path(OUT, "alleles.tsv"))
summ <- m[, .(variants = .N, wrong = sum(wrong)), by = decision][order(decision, method = "radix")]
# the same A/T and C/G calls, made with the wrong ancestry's frequencies (our Yoruba people)
pk <- m[palin & !near_half]
yri_z <- ifelse(abs(pk$eaf - pk$af_yoruba) <= abs((1 - pk$eaf) - pk$af_yoruba), pk$z, -pk$z)
summ <- rbind(summ, data.table(decision = "total", variants = nrow(m), wrong = sum(m$wrong)),
              data.table(decision = "A/T or C/G settled with Yoruba frequencies instead", variants = nrow(pk),
                         wrong = sum(abs(yri_z - pk$z_true) > 1e-9)))
write_tsv(summ, file.path(OUT, "alleles_summary.tsv"))
print(summ)
cat(sprintf("A/T or C/G variants: %.1f%% of %d\n", 100 * mean(m$palin), nrow(m)))

# ---- figure -------------------------------------------------------------------------------
title <- function(text) list(text = text, x = 0.5, y = 1, xref = "paper", yref = "paper", xanchor = "center",
                             yanchor = "bottom", yshift = 6, showarrow = FALSE, font = list(size = 15))
noz <- list(zeroline = FALSE)
groups <- list(
  list("same allele (either strand)", c("same alleles", "other strand"), COLORS[["blue"]]),
  list("other allele: flipped", c("alleles swapped: flipped", "other strand and swapped: flipped"), COLORS[["orange"]]),
  list("A/T or C/G: settled by frequency",
       c("A/T or C/G: kept, frequency agrees", "A/T or C/G: flipped, frequency disagrees"), COLORS[["aqua"]]),
  list("A/T or C/G near 50%, dropped", "A/T or C/G near 50%: dropped", "rgba(120,120,120,0.6)"))
p1 <- plot_ly(); p2 <- plot_ly()
for (gr in groups) {
  k <- m$decision %in% gr[[2]]
  hov <- sprintf("%d: %s/%s in their file, %s/%s in ours<br>%s", m$pos[k], m$effect_allele[k],
                 m$other_allele[k], m$ref[k], m$alt[k], m$decision[k])
  mk <- list(color = gr[[3]], size = 4, opacity = 0.6)
  p1 <- add_trace(p1, type = "scattergl", mode = "markers", x = m$af_cohort[k], y = m$eaf[k], name = gr[[1]],
                  legendgroup = gr[[1]], marker = mk, text = hov, hoverinfo = "text")
  if (gr[[1]] != "A/T or C/G near 50%, dropped")
    p2 <- add_trace(p2, type = "scattergl", mode = "markers", x = m$af_cohort[k], y = m$eaf_harmonised[k],
                    name = gr[[1]], legendgroup = gr[[1]], showlegend = FALSE, marker = mk, text = hov,
                    hoverinfo = "text")
}
bad <- m[wrong == TRUE]
if (nrow(bad))
  p2 <- add_trace(p2, type = "scattergl", mode = "markers", x = bad$af_cohort, y = bad$eaf_harmonised,
                  name = "wrong call", hoverinfo = "skip",
                  marker = list(color = "rgba(0,0,0,0)", size = 11, line = list(color = COLORS[["magenta"]], width = 2)))
diag_line <- function(p) add_trace(p, type = "scatter", mode = "lines", x = c(0, 1), y = c(0, 1),
                                   line = list(color = LINE, dash = "dot"), hoverinfo = "skip", showlegend = FALSE)
xa <- c(noz, list(title = "ALT allele frequency in our Europeans", range = c(0, 1)))
p1 <- diag_line(p1) |> layout(xaxis = xa, annotations = list(title("Their file, as it arrived")),
                              yaxis = c(noz, list(title = "effect allele frequency in their file", range = c(0, 1))))
p2 <- diag_line(p2) |> layout(xaxis = xa, annotations = list(title("After lining up the alleles")),
                              yaxis = c(noz, list(title = "after harmonising", range = c(0, 1))))
fig <- subplot(p1, p2, nrows = 1, titleX = TRUE, titleY = TRUE, margin = c(0.05, 0.05, 0, 0)) |>
  base_layout(height = 470, legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.22)) |>
  layout(margin = list(l = 60, r = 20, t = 40, b = 110))
save_figure(fig, file.path(OUT, "fig4-alleles.html"), "Lining up alleles between two files", min_width = 700)
