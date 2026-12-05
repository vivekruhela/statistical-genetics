#!/usr/bin/env Rscript
# Post 1.2, step 5: why it matters. The same case-control association scan (disease against every
# autosomal chip variant, logistic regression with sex and ancestry as covariates, by plink2), on
# the messy chip as it came from the lab and again after the QC of step 4.
#   OUT/gwas_summary.tsv   per scan: people, variants, genomic inflation, hits and planted hits
#   OUT/gwas_hits.tsv      every variant with p < 1e-5 in either scan
#   OUT/fig5-gwas.html     the two Manhattan plots
# Needs plink2 on the PATH.
# Usage: Rscript posts/1.2-genotype-qc/05_payoff.R data results/post-1.2
# Python twin: 05_payoff.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
CH <- file.path(OUT, "chip"); Q <- file.path(OUT, "qc")
GWS <- 5e-8; SUGGESTIVE <- 1e-5

clin <- fread(file.path(D, "cohort", "clinical", "clinical.tsv"))
ph <- data.table(FID = 0, IID = clin$sample, disease = clin$disease + 1L, afr = as.integer(clin$superpopulation == "AFR"))
setnames(ph, "FID", "#FID")
fwrite(ph, file.path(Q, "pheno.txt"), sep = "\t")
qcv <- fread(file.path(OUT, "qc_variants.tsv.gz"))

scan <- function(tag, extra) {
  system2("plink2", c("--silent", "--bfile", file.path(CH, "raw"), "--autosome", extra,
                      "--pheno", file.path(Q, "pheno.txt"), "--pheno-name", "disease",
                      "--covar", file.path(Q, "pheno.txt"), "--covar-name", "afr",
                      "--glm", "hide-covar", "firth-fallback", "sex", "--out", file.path(Q, tag)))
  f <- file.path(Q, paste0(tag, ".disease.glm.logistic.hybrid"))
  r <- fread(f)[!is.na(P), .(id = ID, chr = `#CHROM`, pos = POS, n = OBS_CT, p = P)]
  file.remove(f, file.path(Q, paste0(tag, ".log")))
  r[, planted := qcv$planted[match(id, qcv$id)]]
  r
}
before <- scan("gwas_before", character(0))
after <- scan("gwas_after", c("--keep", file.path(Q, "keep_people.txt"), "--extract", file.path(Q, "keep_variants.txt")))

summ <- function(r, label, people) data.table(
  scan = label, people = people, variants = nrow(r),
  lambda = round(median(qchisq(r$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), 4),
  hits_gws = sum(r$p < GWS), hits_suggestive = sum(r$p < SUGGESTIVE),
  planted_suggestive = sum(r$p < SUGGESTIVE & r$planted != "none"))
n_before <- length(readLines(file.path(CH, "raw.fam"))); n_after <- length(readLines(file.path(Q, "keep_people.txt")))
summary <- rbind(summ(before, "before QC", n_before), summ(after, "after QC", n_after))
write_tsv(summary, file.path(OUT, "gwas_summary.tsv"))
hits <- merge(before[, .(id, chr, pos, p_before = signif(p, 6), planted)],
              after[, .(id, p_after = signif(p, 6))], by = "id", all.x = TRUE)[p_before < SUGGESTIVE | (!is.na(p_after) & p_after < SUGGESTIVE)]
hits[, removed_at := qcv$removed_at[match(id, qcv$id)]]
setorder(hits, p_before)
write_tsv(hits, file.path(OUT, "gwas_hits.tsv"))
print(summary)
print(hits)

# ---- figure 5: Manhattan plots (every point with p < 0.01, every 50th of the rest) --------------
chr_n <- function(x) as.integer(sub("^chr", "", x))
lens <- before[, .(len = max(pos)), by = .(c = chr_n(chr))][order(c)]
lens[, offset := cumsum(c(0, head(as.numeric(len), -1)))]
place <- function(r) {
  r <- copy(r)[, c := chr_n(chr)][lens, on = "c"][, x := pos + offset]
  r[order(c, pos)][p < 0.01 | seq_len(.N) %% 50 == 0]
}
f5 <- plot_ly()
for (i in 1:2) {
  r <- place(if (i == 1) before else after)
  ya <- if (i == 1) "y" else "y2"
  for (pl in c(FALSE, TRUE)) {
    k <- r[(planted != "none") == pl]
    col <- if (pl) rep(COLORS[["orange"]], nrow(k)) else ifelse(k$c %% 2 == 1, "rgba(42,120,214,0.6)", "rgba(16,66,129,0.6)")
    f5 <- add_markers(f5, data = k, x = ~x, y = ~-log10(p), xaxis = "x", yaxis = ya, showlegend = i == 1,
                      name = if (pl) "planted bad probe" else "variant", legendgroup = if (pl) "p" else "v",
                      marker = list(color = col, size = if (pl) 7 else 4), text = ~paste0(id, "<br>", planted),
                      hovertemplate = "%{text}<br>-log10 p %{y:.1f}<extra></extra>")
  }
}
mid <- lens[, offset + len / 2]
hl <- function(ya, y, dash) list(type = "line", xref = "paper", yref = ya, x0 = 0, x1 = 1, y0 = y, y1 = y, line = list(color = INK2, dash = dash))
top <- max(-log10(c(before$p, after$p))) * 1.08
f5 <- base_layout(f5, legend = list(orientation = "h", y = -0.12),
  xaxis = list(anchor = "y2", tickvals = mid, ticktext = lens$c, title = "chromosome", showgrid = FALSE, zeroline = FALSE),
  yaxis = list(domain = c(0.55, 1), title = "-log10 p", range = c(0, top), gridcolor = LINE),
  yaxis2 = list(domain = c(0, 0.45), title = "-log10 p", range = c(0, top), gridcolor = LINE),
  shapes = list(hl("y", -log10(GWS), "dash"), hl("y", -log10(SUGGESTIVE), "dot"), hl("y2", -log10(GWS), "dash"), hl("y2", -log10(SUGGESTIVE), "dot")),
  annotations = list(list(text = "As it came from the lab", x = 0, y = 1.04, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE, font = list(size = 14)),
                     list(text = "After QC", x = 0, y = 0.49, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE, font = list(size = 14))))
save_figure(f5, file.path(OUT, "fig5-gwas.html"), "Association scan before and after QC")
