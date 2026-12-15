#!/usr/bin/env Rscript
# Post 2.1, step 3: check the scans against the answer key.
#
# For each teaching locus L01-L09 (L10 stays hidden for the capstone) and each trait, what the
# simulation planted (data/truth/truth.tsv) against what a scan found:
#   - in our 443 people (the genome-wide scans of step 2, with PCs), and
#   - in the 10,000-person European GWAS cohort (data/gwas/EUR, summary statistics at the loci only,
#     adjusted for age and sex).
# "Found" means some variant in the locus reached p < 5e-8. The main causal variant is the planted
# variant that explains the most variance (|effect| x sqrt(2 af (1 - af)), European frequency).
# Outputs
#   OUT/answer_key.tsv
#   OUT/fig4-loci.html   -log10 p across the nine loci: our 443 people against 10,000, causal variants marked
# Usage: Rscript posts/2.1-first-gwas/03_answer_key.R data results/post-2.1
# Python twin: 03_answer_key.py (same table).
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(plotly)})
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
GWS <- 5e-8; THR <- -log10(GWS)
TRAITS <- data.table(trait = c("trait_q", "disease"), endpoint = c("trait_q", "disease_liability"),
                     scan = c("trait_pcs", "disease_pcs"))

loci <- fread(file.path(D, "cohort", "loci.tsv"))[locus != "L10"]
truth <- fread(file.path(D, "truth", "truth.tsv"), colClasses = c(variant_id = "character"))[locus != "L10"]
scale <- fromJSON(file.path(D, "truth", "model.json"))$trait_q$scale
small <- fread(file.path(OUT, "locus_scan.tsv.gz"), colClasses = c(id = "character", chr = "character"))
big <- setNames(lapply(TRAITS$trait, function(tr)
  fread(file.path(D, "gwas", "EUR", paste0(tr, ".sumstats.tsv.gz")), colClasses = c(variant_id = "character"))),
  TRAITS$trait)

rows <- list()
for (L in loci$locus) for (k in seq_len(nrow(TRAITS))) {
  tr <- TRAITS$trait[k]; ep <- TRAITS$endpoint[k]; tag <- TRAITS$scan[k]
  t <- truth[locus == L & endpoint == ep, .(effect = sum(endpoint_effect), af_eur = af_eur[1]), by = variant_id]
  t <- t[effect != 0]
  if (tr == "trait_q") t[, effect := effect * scale]          # per ALT allele, in trait units
  s <- small[scan == tag & locus == L]
  b <- big[[tr]][locus == L]
  r <- data.table(locus = L, scenario = loci[locus == L]$scenario, trait = tr, n_causal = nrow(t), causal_id = "",
                  causal_af_eur = NA_real_, true_effect = NA_real_, small_variants = nrow(s),
                  small_best_mlog10p = if (nrow(s)) max(s$mlog10p) else NA_real_, small_found = 0L,
                  small_causal_mlog10p = NA_real_, small_causal_beta = NA_real_,
                  big_n = if (nrow(b)) as.integer(max(b$n)) else 0L, big_variants = nrow(b),
                  big_best_mlog10p = if (nrow(b)) max(b$mlog10p) else NA_real_, big_found = 0L,
                  big_lead_is_causal = 0L, big_causal_rank = NA_integer_, big_causal_mlog10p = NA_real_,
                  big_causal_beta = NA_real_)
  r$small_found <- as.integer(nrow(s) > 0 && r$small_best_mlog10p >= THR)
  r$big_found <- as.integer(nrow(b) > 0 && r$big_best_mlog10p >= THR)
  if (nrow(t)) {
    m <- t[which.max(abs(effect) * sqrt(2 * af_eur * (1 - af_eur)))]
    r[, `:=`(causal_id = m$variant_id, causal_af_eur = m$af_eur, true_effect = m$effect)]
    x <- s[id == m$variant_id]
    if (nrow(x)) r[, `:=`(small_causal_mlog10p = x$mlog10p[1], small_causal_beta = x$beta[1])]
    if (nrow(b)) {
      rk <- rank(-b$mlog10p, ties.method = "min")
      j <- which(b$variant_id == m$variant_id)
      if (length(j)) r[, `:=`(big_causal_rank = as.integer(rk[j[1]]), big_causal_mlog10p = b$mlog10p[j[1]],
                              big_causal_beta = b$beta[j[1]])]
      r$big_lead_is_causal <- as.integer(b$variant_id[which.max(b$mlog10p)] %in% t$variant_id)
    }
  }
  rows[[length(rows) + 1]] <- r
}
key <- rbindlist(rows)
write_tsv(key, file.path(OUT, "answer_key.tsv"))
print(key)

# ---- figure 4: the nine loci side by side, 443 people against 10,000 --------------------------------------------
# the loci laid end to end, each window from its start, with a 0.3 Mb gap between them
width <- as.numeric(loci$end - loci$start)
off <- c(0, cumsum(width + 3e5)[-length(width)])
mid <- off + width / 2
panel <- function(tr, which, title, legend) {
  causal <- truth[endpoint == TRAITS[trait == tr]$endpoint]$variant_id
  f <- plot_ly()
  for (i in seq_len(nrow(loci))) {
    L <- loci$locus[i]
    if (which == "small") {
      x <- small[scan == "trait_pcs" & locus == L]; ids <- x$id
    } else {
      x <- big[[tr]][locus == L]; ids <- x$variant_id
    }
    gx <- x$pos - loci$start[i] + off[i]
    cc <- ids %in% causal
    for (g in list(list(!cc, COLORS[["blue"]], "variant", 4), list(cc, COLORS[["orange"]], "planted causal variant", 8))) {
      k <- g[[1]]
      f <- add_trace(f, x = gx[k], y = x$mlog10p[k], type = "scattergl", mode = "markers", name = g[[3]],
                     legendgroup = g[[3]], showlegend = legend && i == 1L, marker = list(color = g[[2]], size = g[[4]]),
                     text = paste(L, ids[k]), hovertemplate = "%{text}<br>-log10 p %{y:.1f}<extra></extra>")
    }
  }
  layout(f, shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = THR, y1 = THR,
                               line = list(color = INK2, dash = "dot", width = 1))),
         yaxis = list(title = "-log10 p", gridcolor = LINE, zeroline = FALSE, rangemode = "tozero"),
         xaxis = list(tickvals = mid, ticktext = loci$locus, gridcolor = LINE, zeroline = FALSE),
         annotations = list(list(text = title, x = 0, y = 1.07, xref = "paper", yref = "paper", xanchor = "left",
                                 showarrow = FALSE, font = list(size = 14))))
}
f4 <- subplot(panel("trait_q", "small", "The trait, our 443 people", TRUE),
              panel("trait_q", "big", "The trait, 10,000 people", FALSE),
              panel("disease", "big", "The disease, 10,000 people", FALSE),
              nrows = 3, shareX = TRUE, titleY = TRUE, margin = 0.05) |>
  base_layout(legend = list(orientation = "h", y = -0.08), height = 780)
save_figure(f4, file.path(OUT, "fig4-loci.html"), "Nine loci, 443 people against 10,000")
