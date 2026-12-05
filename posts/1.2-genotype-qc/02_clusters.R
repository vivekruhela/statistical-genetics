#!/usr/bin/env Rscript
# Post 1.2, step 2 (figure 1): how a genotyping chip turns light into a genotype, and how it fails.
# An illustration, not data: each dot is one person at one probe, placed by the brightness of the
# two dyes (one per allele). Three clouds make three genotypes. A good probe, a poor probe whose
# clouds smear into each other (the dots in between get no call), and a probe that drifts in one
# genotyping batch only, so that its heterozygotes are miscalled there.
#   OUT/fig1-clusters.html
# Usage: Rscript posts/1.2-genotype-qc/02_clusters.R results/post-1.2
# Python twin: 02_clusters.py (the same figure).
source("lib/statgen.R")
source("lib/figures.R")
OUT <- commandArgs(TRUE)[1]
N <- 300
k <- seq_len(N)
gt <- (det_unif(21, k) < 0.4) + (det_unif(22, k) < 0.4)           # B alleles, frequency 0.4
batch_b <- det_unif(23, k) < 0.4
z <- function(s) sqrt(-2 * log(det_unif(s, k))) * cos(2 * pi * det_unif(s + 1, k))
call_of <- function(th) ifelse(th < 0.25, "AA", ifelse(th > 0.35 & th < 0.65, "AB", ifelse(th > 0.75, "BB", "no call")))
probe <- function(sd_th, sd_r, shift_b = 0, s = 30) {
  th <- c(0.08, 0.5, 0.92)[gt + 1] + sd_th * z(s) + ifelse(batch_b & gt == 1, shift_b, 0)
  th <- pmin(pmax(th, 0), 1)
  r <- 1 + sd_r * z(s + 2)
  data.frame(a = r * cos(th * pi / 2), b = r * sin(th * pi / 2), call = call_of(th), truth = c("AA", "AB", "BB")[gt + 1],
             batch = ifelse(batch_b, "B", "A"))
}
panels <- list(list(d = probe(0.03, 0.08), t = "A good probe"),
               list(d = probe(0.11, 0.18, s = 40), t = "A poor probe"),
               list(d = probe(0.03, 0.08, shift_b = 0.3, s = 50), t = "Fails in batch B only"))
col <- c(AA = COLORS[["blue"]], AB = COLORS[["aqua"]], BB = COLORS[["magenta"]], "no call" = "rgba(120,120,120,0.8)")
fig <- plot_ly(); ann <- list()
for (i in seq_along(panels)) {
  d <- panels[[i]]$d
  xa <- if (i == 1) "x" else paste0("x", i); ya <- if (i == 1) "y" else paste0("y", i)
  for (cl in names(col)) {
    s <- d[d$call == cl, ]
    if (!nrow(s)) s <- data.frame(a = NA_real_, b = NA_real_, truth = "", batch = "")   # keep the legend entry
    fig <- add_markers(fig, x = s$a, y = s$b, xaxis = xa, yaxis = ya, name = paste("called", cl), legendgroup = cl,
                       showlegend = i == 1, marker = list(color = col[[cl]], size = 6, opacity = 0.75,
                                                          symbol = if (cl == "no call") "x" else "circle"),
                       text = paste0("true genotype ", s$truth, ", batch ", s$batch),
                       hovertemplate = paste0("%{text}<br>called ", cl, "<extra></extra>"))
  }
  if (i == 3) {
    s <- d[d$batch == "B" & d$truth == "AB", ]
    fig <- add_markers(fig, x = s$a, y = s$b, xaxis = xa, yaxis = ya, name = "batch B heterozygote",
                       marker = list(color = "rgba(0,0,0,0)", size = 11, line = list(color = COLORS[["orange"]], width = 1.5)),
                       hoverinfo = "skip")
  }
  ann[[i]] <- list(text = panels[[i]]$t, x = (i - 0.5) / 3, y = 1.1, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14))
}
ax <- function(dom, a, t) list(domain = dom, anchor = a, title = t, range = c(-0.05, 1.45), gridcolor = LINE, zeroline = FALSE)
fig <- base_layout(fig, annotations = ann, legend = list(orientation = "h", y = -0.25),
  xaxis = ax(c(0, 0.28), "y", "dye for allele A"), yaxis = ax(c(0, 1), "x", "dye for allele B"),
  xaxis2 = ax(c(0.36, 0.64), "y2", "dye for allele A"), yaxis2 = ax(c(0, 1), "x2", ""),
  xaxis3 = ax(c(0.72, 1), "y3", "dye for allele A"), yaxis3 = ax(c(0, 1), "x3", ""))
save_figure(fig, file.path(OUT, "fig1-clusters.html"), "How a chip calls a genotype")
