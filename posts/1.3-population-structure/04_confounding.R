#!/usr/bin/env Rscript
# Post 1.3, step 4: the payoff. A trait whose average differs between populations, one real causal
# variant, and a genome-wide scan with and without corrections for ancestry.
# The trait, for the unrelated people only:
#   y = population shift + b * x + e
#   population shift: Yoruba +1.0, Finnish +0.5, Tuscan -0.5, others 0 (diet, climate, measurement:
#     anything that differs between populations and is not genetic)
#   x: one causal variant, standardised; picked (det_unif stream 401) among pruned variants that are
#     common in both Europeans and Yoruba with nearly the same frequency (MAF >= 0.25, frequency
#     difference < 0.02), so that it is not itself confounded; b makes it explain 10% of the variance
#   e: normal noise, variance 1 (Box-Muller from det_unif streams 402 and 403)
# The scans (plink2 --glm, linear, every genome-wide variant with MAF >= 5% among the unrelated):
#   no correction; PC1, PC1-2, PC1-3, PC1-5, PC1-10; the population labels; and genomic control.
# Outputs
#   OUT/causal.tsv, OUT/trait.tsv, OUT/confounding_models.tsv, OUT/fig3-lambda.html, OUT/fig4-manhattan.html
# Needs plink2 on the PATH. Usage: Rscript posts/1.3-population-structure/04_confounding.R data results/post-1.3
# Python twin: 04_confounding.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
C <- file.path(D, "cohort", "genotypes", "genome", "cohort")
G <- file.path(OUT, "gwas")
dir.create(G, recursive = TRUE, showWarnings = FALSE)
SHIFT <- c(YRI = 1.0, FIN = 0.5, TSI = -0.5)
H2_CAUSAL <- 0.10
GWS <- 5e-8
WINDOW <- 1e6
BLOCK <- 20000L
MODELS <- list(none = list("no correction", character(0)), pc1 = list("PC1", "PC1"),
               pc2 = list("PC1-2", paste0("PC", 1:2)), pc3 = list("PC1-3", paste0("PC", 1:3)),
               pc5 = list("PC1-5", paste0("PC", 1:5)), pc10 = list("PC1-10", paste0("PC", 1:10)),
               pop = list("population labels", c("pop_FIN", "pop_GBR", "pop_TSI", "pop_YRI")))
PR <- file.path(OUT, "pruned")
var0 <- function(v) mean((v - mean(v))^2)          # variance with divisor n, as numpy's var()

ids <- fread(paste0(PR, ".fam"), header = FALSE, colClasses = "character")$V2
n <- length(ids)
info <- fread(file.path(D, "cohort", "samples.tsv"), colClasses = c(sample = "character"))
info <- info[match(ids, sample)]
pop <- info$population
train <- ids %in% readLines(file.path(OUT, "keep_unrelated.txt"))
bim <- fread(paste0(PR, ".bim"), header = FALSE, col.names = c("chr", "id", "cm", "pos", "a1", "a2"),
             colClasses = list(character = c(1, 2, 5, 6)))
m <- nrow(bim)

# ---- the causal variant ---------------------------------------------------------------------------
eur <- train & pop != "YRI"; yri <- train & pop == "YRI"
f_eur <- f_yri <- numeric(m)
for (st in seq(1L, m, by = BLOCK)) {
  en <- min(m, st + BLOCK - 1L)
  g <- read_bed(PR, st, en)
  f_eur[st:en] <- rowMeans(g[, eur, drop = FALSE], na.rm = TRUE) / 2
  f_yri[st:en] <- rowMeans(g[, yri, drop = FALSE], na.rm = TRUE) / 2
}
common <- function(f) f >= 0.25 & f <= 0.75
cand <- which(common(f_eur) & common(f_yri) & abs(f_eur - f_yri) < 0.02)
k <- cand[which.min(det_unif(401, cand))]
x <- as.numeric(read_bed(PR, k, k)[1, ])[train]
x[is.na(x)] <- mean(x, na.rm = TRUE)
x <- (x - mean(x)) / sqrt(var0(x))

# ---- the trait ----------------------------------------------------------------------------------------
idx <- which(train)
shift <- ifelse(pop[train] %in% names(SHIFT), SHIFT[pop[train]], 0)
shift <- unname(shift)
e <- sqrt(-2 * log(det_unif(402, idx))) * cos(2 * pi * det_unif(403, idx))
b <- sqrt(H2_CAUSAL * (var0(shift) + 1) / (1 - H2_CAUSAL))
y <- shift + b * x + e
causal <- bim[k, .(id, chr, pos, a1)]
causal[, `:=`(freq_eur = f_eur[k], freq_yri = f_yri[k], candidates = length(cand), beta_per_sd = b,
              variance_share = var0(b * x) / var0(y))]
write_tsv(causal, file.path(OUT, "causal.tsv"))
trait <- data.table(sample = ids[train], population = pop[train], shift = shift, causal_part = b * x, noise = e, trait = y)
write_tsv(trait, file.path(OUT, "trait.tsv"))
print(causal)
print(trait[, .(mean_trait = round(mean(trait), 3)), by = population])

# ---- the scans -----------------------------------------------------------------------------------------
pcs <- fread(file.path(OUT, "pcs.tsv"), colClasses = c(sample = "character"))
pcs <- pcs[match(trait$sample, sample)]
cov <- data.table(IID = trait$sample, trait = y)
for (j in 1:10) cov[[paste0("PC", j)]] <- pcs[[paste0("PC", j)]]
for (q in c("FIN", "GBR", "TSI", "YRI")) cov[[paste0("pop_", q)]] <- as.integer(trait$population == q)
setnames(cov, "IID", "#IID")
fwrite(cov, file.path(G, "pheno_covar.tsv"), sep = "\t")
writeLines(trait$sample, file.path(G, "keep.txt"))

scan <- function(tag, covars) {
  extra <- if (length(covars)) c("--covar", file.path(G, "pheno_covar.tsv"), "--covar-name", covars,
                                 "--covar-variance-standardize", "--glm", "hide-covar", "cols=chrom,pos,p")
           else c("--glm", "allow-no-covars", "cols=chrom,pos,p")
  st <- system2("plink2", c("--silent", "--threads", Sys.getenv("THREADS", "2"), "--pfile", C,
                            "--keep", file.path(G, "keep.txt"), "--maf", "0.05", "--pheno", file.path(G, "pheno_covar.tsv"),
                            "--pheno-name", "trait", extra, "--out", file.path(G, tag)))
  if (st != 0) stop("plink2 failed for ", tag)
  f <- file.path(G, paste0(tag, ".trait.glm.linear"))
  r <- fread(f, select = c("#CHROM", "POS", "ID", "P"), colClasses = list(character = "#CHROM"))
  file.remove(f)
  r <- r[!is.na(P), .(chr = sub("^chr", "", `#CHROM`), pos = POS, id = ID, p = P)]   # plink2 may write 1 or chr1
  r
}

loci <- function(chrom, pos) {   # groups of hits, a new group wherever the gap to the previous hit exceeds 1 Mb
  if (!length(pos)) return(0L)
  o <- order(chrom, pos, method = "radix")
  cc <- chrom[o]; pp <- pos[o]
  as.integer(1L + sum(cc[-1] != cc[-length(cc)] | diff(pp) > WINDOW))
}

cid <- causal$id; cpos <- causal$pos; cchr <- sub("^chr", "", causal$chr)
rows <- list(); keepers <- list(); lam_none <- NA
for (tag in c(names(MODELS), "gc")) {
  if (tag == "gc") {
    r <- copy(keepers$none)
    r[, p := pchisq(qchisq(p, 1, lower.tail = FALSE) / lam_none, 1, lower.tail = FALSE)]
    label <- "genomic control"
  } else {
    r <- scan(tag, MODELS[[tag]][[2]])
    label <- MODELS[[tag]][[1]]
  }
  lam <- median(qchisq(r$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  if (tag == "none") lam_none <- lam
  near <- r$chr == cchr & abs(r$pos - cpos) <= WINDOW
  hit <- r$p < GWS
  pc <- r$p[r$id == cid]
  rows[[tag]] <- data.table(model = tag, correction = label, variants = nrow(r), lambda = lam,
                            hits = sum(hit), false_hits = sum(hit & !near),
                            false_loci = loci(r$chr[hit & !near], r$pos[hit & !near]),
                            causal_mlog10p = if (length(pc)) -log10(pc[1]) else NA_real_,
                            causal_found = as.integer(any(hit & near)))
  if (tag %in% c("none", "pc10", "pop", "gc")) keepers[[tag]] <- r
  print(rows[[tag]])
}
models <- rbindlist(rows)
write_tsv(models, file.path(OUT, "confounding_models.tsv"))

# ---- figure 3: inflation and false hits as PCs are added; QQ plots ------------------------------------
pcm <- models[model %in% c("none", "pc1", "pc2", "pc3", "pc5", "pc10")]
npc <- c(0, 1, 2, 3, 5, 10)
p_left <- plot_ly() |>
  add_trace(x = npc, y = pcm$lambda, type = "scatter", mode = "lines+markers", name = "lambda (inflation)",
            marker = list(color = COLORS[["blue"]], size = 8), line = list(color = COLORS[["blue"]]),
            text = paste(pcm$false_loci, "false loci"),
            hovertemplate = "%{x} PCs: lambda %{y:.2f}, %{text}<extra></extra>") |>
  layout(xaxis = list(title = "principal components in the model", tickvals = npc, gridcolor = LINE, zeroline = FALSE),
         yaxis = list(title = "lambda", gridcolor = LINE, zeroline = FALSE))
p_right <- plot_ly()
top <- -log10(min(keepers$none$p))
for (qq in list(c("none", "no correction", COLORS[["orange"]]), c("gc", "genomic control", COLORS[["yellow"]]),
                c("pc10", "10 PCs", COLORS[["blue"]]), c("pop", "population labels", COLORS[["aqua"]]))) {
  obs <- sort(-log10(keepers[[qq[1]]]$p), decreasing = TRUE)
  ex <- -log10((seq_along(obs) - 0.5) / length(obs))
  sel <- seq_along(obs) <= 2000 | (seq_along(obs) - 1) %% 500 == 0
  p_right <- add_trace(p_right, x = ex[sel], y = obs[sel], type = "scattergl", mode = "markers", name = qq[2],
                       marker = list(color = qq[3], size = 4),
                       hovertemplate = paste0(qq[2], ": expected %{x:.2f}, observed %{y:.2f}<extra></extra>"))
}
p_right <- add_trace(p_right, x = c(0, ex[1]), y = c(0, ex[1]), type = "scatter", mode = "lines", showlegend = FALSE,
                     hoverinfo = "skip", line = list(color = INK2, dash = "dash", width = 1)) |>
  layout(xaxis = list(title = "expected -log10 p", gridcolor = LINE, zeroline = FALSE),
         yaxis = list(title = "observed -log10 p", range = c(0, top * 1.05), gridcolor = LINE, zeroline = FALSE))
f3 <- subplot(p_left, p_right, nrows = 1, margin = 0.06, titleX = TRUE, titleY = TRUE) |>
  base_layout(legend = list(orientation = "h", y = -0.2),
              annotations = list(
                list(text = "Adding principal components", x = 0, y = 1.08, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE, font = list(size = 14)),
                list(text = "Observed against expected p", x = 0.53, y = 1.08, xref = "paper", yref = "paper", xanchor = "left", showarrow = FALSE, font = list(size = 14))))
save_figure(f3, file.path(OUT, "fig3-lambda.html"), "Correcting for ancestry")

# ---- figure 4: Manhattan plots, no correction against 10 PCs -------------------------------------------
r0 <- keepers$none
chroms <- unique(r0$chr)
chroms <- chroms[order(suppressWarnings(ifelse(is.na(as.integer(chroms)), 99L, as.integer(chroms))))]
size <- r0[, .(len = max(pos)), by = chr][match(chroms, chr), as.numeric(len)]
offset <- setNames(c(0, cumsum(size)[-length(size)]), chroms)
mid <- offset + size / 2
panel <- function(tag, title) {
  r <- keepers[[tag]]
  mlp <- -log10(r$p)
  # millions of points will not fit in a web page: keep one variant per 2 Mb x 0.2 (-log10 p) cell,
  # which draws the same picture, and every variant near the causal one
  near <- r$chr == cchr & abs(r$pos - cpos) <= WINDOW
  sel <- near | !duplicated(data.frame(r$chr, r$pos %/% 2e6, round(mlp / 0.2)))
  r <- r[sel]; mlp <- mlp[sel]; near <- near[sel]
  gx <- r$pos + offset[r$chr]
  odd <- (match(r$chr, chroms) - 1L) %% 2L
  f <- plot_ly()
  for (grp in list(list(odd == 0 & !near, COLORS[["blue"]], "variant", 3), list(odd == 1 & !near, "#6da7ec", "variant", 3),
                   list(near, COLORS[["orange"]], "within 1 Mb of the causal variant", 6))) {
    w <- grp[[1]]
    f <- add_trace(f, x = gx[w], y = mlp[w], type = "scattergl", mode = "markers", name = grp[[3]],
                   showlegend = tag == "none" && grp[[2]] != "#6da7ec",
                   marker = list(color = grp[[2]], size = grp[[4]]), text = r$id[w],
                   hovertemplate = "%{text}<br>-log10 p %{y:.1f}<extra></extra>")
  }
  layout(f, shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = -log10(GWS), y1 = -log10(GWS),
                                line = list(color = INK2, dash = "dot", width = 1))),
         yaxis = list(title = "-log10 p", gridcolor = LINE, zeroline = FALSE),
         xaxis = list(tickvals = unname(mid), ticktext = chroms, gridcolor = LINE, zeroline = FALSE),
         annotations = list(list(text = title, x = 0, y = 1.05, xref = "paper", yref = "paper", xanchor = "left",
                                 showarrow = FALSE, font = list(size = 14))))
}
f4 <- subplot(panel("none", "No correction"), panel("pc10", "Ten principal components"), nrows = 2, shareX = TRUE,
              titleY = TRUE, margin = 0.06) |>
  base_layout(legend = list(orientation = "h", y = -0.12), height = 620)
save_figure(f4, file.path(OUT, "fig4-manhattan.html"), "Manhattan plots")
print(models)
