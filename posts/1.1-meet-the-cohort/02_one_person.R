#!/usr/bin/env Rscript
# Post 1.1, step 2 (figure 2): one person, read from every file at once.
#
# Joins the genotype, expression, methylation and clinical files by sample ID and draws one person
# against everyone else: their genotype at the lead eQTL variant of the locus's anchor gene and
# that gene's expression, their place on the genotype PC map, their clinical measurements, and
# their methylation at the promoter CpGs of the locus's teaching gene. A menu picks the person.
#   OUT/one_person.tsv, OUT/fig2-one-person.html
# Usage: Rscript posts/1.1-meet-the-cohort/02_one_person.R data results/post-1.1 [L01]
# Python twin: 02_one_person.py (same table, same figure).
source("lib/statgen.R")
source("lib/figures.R")
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
D <- args[1]; OUT <- args[2]; LOCUS <- if (length(args) > 2) args[3] else "L01"
C <- file.path(D, "cohort")
POP <- c(GBR = "British", FIN = "Finnish", TSI = "Tuscan", CEU = "Utah (CEPH)", YRI = "Yoruba")
pop_name <- function(p) ifelse(p %in% names(POP), POP[p], p)

# ---- read each file and line them all up on the same people, in the same order --------------
cl <- fread(file.path(C, "clinical", "clinical.tsv"))
setorder(cl, sample)
ids <- cl$sample
locus <- fread(file.path(C, "loci.tsv"))[locus == LOCUS]

tr <- read_traw(file.path(C, "genotypes", "loci", paste0(LOCUS, ".traw")))   # ALT allele counts
row <- which(tr$info$id == locus$anchor_lead_id)[1]
dosage <- unname(tr$g[row, ids])
ref <- tr$info$ref[row]; alt <- tr$info$alt[row]

ex <- fread(file.path(C, "expression", "expression_int.tsv.gz"))
expr <- unlist(ex[gene_id == locus$anchor_gene_id, ..ids], use.names = FALSE)

pcs <- fread(file.path(C, "genotypes", "genome", "cohort_pca.eigenvec"))
pcs <- pcs[match(ids, pcs[["#IID"]])]

teach <- paste0("SIMG", substr(LOCUS, 2, 3))
cpg <- fread(file.path(C, "methylation", "cpgs.tsv"))[promoter_of == teach][order(pos)]
me <- fread(file.path(C, "methylation", "methylation_m.tsv.gz"))
meth <- as.matrix(me[match(cpg$cpg_id, cpg_id), ..ids])                       # CpGs x people

# percentile of each person, 0 to 100 (ties share the average rank)
pct <- function(x) 100 * (rank(x, ties.method = "average") - 0.5) / length(x)

tab <- copy(cl)
tab[, `:=`(pc1 = pcs$PC1, pc2 = pcs$PC2, lead_variant = locus$anchor_lead_id, lead_dosage = dosage,
           anchor_gene = locus$anchor_gene, expression = expr)]
for (k in seq_len(nrow(cpg))) tab[[sprintf("cpg%d_m", k)]] <- meth[k, ]
for (v in c("age", "bmi", "trait_q")) tab[[paste0(v, "_percentile")]] <- pct(tab[[v]])
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_tsv(tab, file.path(OUT, "one_person.tsv"))
cat(sprintf("%s: %s, lead variant %s; %d CpGs at %s; %d people\n", LOCUS, locus$anchor_gene,
            locus$anchor_lead_id, nrow(cpg), teach, length(ids)))

# ---- figure ---------------------------------------------------------------------------------
n <- length(ids)
jit <- ((seq_len(n) * 0.6180339887) %% 1 - 0.5) * 0.5                       # fixed jitter, same in Python
geno_lab <- c(paste0(ref, ref), paste0(ref, alt), paste0(alt, alt))
grey <- list(color = "rgba(120,120,120,0.35)", size = 5)
hi <- list(color = COLORS[["orange"]], size = 14, line = list(color = SURFACE, width = 2))
ncpg <- nrow(cpg)
clin <- list(c("age", "Age", "years"), c("bmi", "BMI", "kg/m&sup2;"), c("trait_q", "trait_q", ""))
title <- function(text) list(text = text, x = 0.5, y = 1, xref = "paper", yref = "paper", xanchor = "center",
                             yanchor = "bottom", yshift = 6, showarrow = FALSE, font = list(size = 15))
noz <- list(zeroline = FALSE)

# A: expression by genotype at the lead variant
means <- sapply(0:2, function(k) if (any(dosage == k)) mean(expr[dosage == k]) else NA)
pA <- plot_ly() |>
  add_trace(type = "scatter", mode = "markers", x = dosage + jit, y = expr, marker = grey,
            text = sprintf("%s<br>%s, expression %.2f", ids, geno_lab[dosage + 1], expr), hoverinfo = "text",
            showlegend = FALSE) |>
  add_trace(type = "scatter", mode = "lines", x = c(rbind(0:2 - 0.32, 0:2 + 0.32, NA)),
            y = c(rbind(means, means, NA)), line = list(color = INK2, width = 2), hoverinfo = "skip",
            showlegend = FALSE) |>
  add_trace(type = "scatter", mode = "markers", x = 0, y = 0, marker = hi, hoverinfo = "skip",
            showlegend = FALSE, meta = "person") |>
  layout(xaxis = c(noz, list(tickvals = 0:2, ticktext = geno_lab, range = c(-0.6, 2.6),
                             title = paste("genotype at", locus$anchor_lead_id))),
         yaxis = c(noz, list(title = "expression (normal scores)")),
         annotations = list(title(paste("Genotype file + expression file:", locus$anchor_gene))))
# B: genotype PCs
pB <- plot_ly()
lab <- list()
for (sp in list(c("EUR", "blue", "European"), c("AFR", "aqua", "Yoruba"))) {
  k <- tab$superpopulation == sp[1]
  pB <- add_trace(pB, type = "scatter", mode = "markers", x = tab$pc1[k], y = tab$pc2[k], name = sp[3],
                  marker = list(color = COLORS[[sp[2]]], size = 5, opacity = 0.5),
                  text = sprintf("%s (%s)", tab$sample[k], tab$population[k]), hoverinfo = "text",
                  showlegend = FALSE)
  lab[[length(lab) + 1]] <- list(text = sp[3], x = mean(tab$pc1[k]), y = max(tab$pc2[k]), yshift = 14,
                                 showarrow = FALSE)
}
pB <- add_trace(pB, type = "scatter", mode = "markers", x = 0, y = 0, marker = hi, hoverinfo = "skip",
                showlegend = FALSE, meta = "person") |>
  layout(xaxis = c(noz, list(title = "PC1")), yaxis = c(noz, list(title = "PC2")),
         annotations = c(list(title("Genotype file: ancestry map (PCs)")), lab))
# C: clinical percentiles
pC <- plot_ly()
for (j in seq_along(clin)) {
  v <- clin[[j]]
  pC <- add_trace(pC, type = "scatter", mode = "markers", x = tab[[paste0(v[1], "_percentile")]],
                  y = j - 1 + jit * 0.8, marker = grey, hoverinfo = "text", showlegend = FALSE,
                  text = sprintf("%s: %s %s %s", ids, v[2], sprintf("%g", tab[[v[1]]]), v[3]))
}
pC <- add_trace(pC, type = "scatter", mode = "markers", x = c(0, 0, 0), y = 0:2, marker = hi,
                hoverinfo = "skip", showlegend = FALSE, meta = "person") |>
  layout(xaxis = c(noz, list(title = "percentile among the cohort", range = c(0, 100))),
         yaxis = c(noz, list(tickvals = 0:2, ticktext = sapply(clin, `[`, 2), range = c(-0.6, 2.6))),
         annotations = list(title("Clinical file: where they sit among everyone")))
# D: methylation, everyone as boxes, the person as a line
pD <- plot_ly()
for (k in seq_len(ncpg)) {
  pD <- add_trace(pD, type = "box", y = meth[k, ], x = rep(k, n), boxpoints = FALSE, hoverinfo = "skip",
                  showlegend = FALSE, width = 0.5, fillcolor = "rgba(0,0,0,0)",
                  marker = list(color = "rgba(120,120,120,0.5)", size = 3),
                  line = list(color = "rgba(120,120,120,0.7)", width = 1))
}
pD <- add_trace(pD, type = "scatter", mode = "lines+markers", x = seq_len(ncpg), y = rep(0, ncpg),
                line = list(color = COLORS[["orange"]], width = 3),
                marker = list(color = COLORS[["orange"]], size = 9), hoverinfo = "skip", showlegend = FALSE,
                meta = "person") |>
  layout(xaxis = c(noz, list(tickvals = seq_len(ncpg), title = "CpG, in order along the promoter")),
         yaxis = c(noz, list(title = "methylation (M-value)")),
         annotations = list(title(paste("Methylation file: CpGs at", teach))))

fig <- subplot(pA, pB, pC, pD, nrows = 2, titleX = TRUE, titleY = TRUE, margin = c(0.06, 0.06, 0.1, 0.1)) |>
  base_layout(height = 700, showlegend = FALSE) |>
  layout(margin = list(l = 70, r = 20, t = 40, b = 60))

people <- lapply(seq_len(n), function(i) {
  r <- tab[i]
  status <- if (r$disease == 1) "case" else "control"
  card <- sprintf("<b>%s</b> &middot; %s &middot; %s &middot; %s years &middot; BMI %s &middot; trait_q %s &middot; %s",
                  r$sample, pop_name(r$population), r$sex, sprintf("%g", r$age), sprintf("%g", r$bmi),
                  sprintf("%g", r$trait_q), status)
  list(group = unname(pop_name(r$population)), label = sprintf("%s (%s, %s)", r$sample, r$sex, sprintf("%g", r$age)),
       card = card,
       x = list(I(dosage[i] + jit[i]), I(r$pc1), I(sapply(clin, function(v) r[[paste0(v[1], "_percentile")]])),
                I(seq_len(ncpg))),
       y = list(I(expr[i]), I(r$pc2), I(0:2 + jit[i] * 0.8), I(unname(meth[, i]))))
})
grp <- vapply(people, `[[`, "", "group")
order_ <- order(grp, ids, method = "radix")
js <- paste(readLines("posts/1.1-meet-the-cohort/person_picker.js"), collapse = "\n")
js <- paste0(js, "\npersonPicker(gd, ", toJSON(people[order_], auto_unbox = TRUE, digits = NA), ", 0);\n")
save_figure(fig, file.path(OUT, "fig2-one-person.html"), "One person across every file", extra_js = js)
