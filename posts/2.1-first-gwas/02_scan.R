#!/usr/bin/env Rscript
# Post 2.1, step 2: now every variant. Three genome-wide scans with plink2 --glm over every variant
# with MAF >= 5% among the people of step 1:
#   trait_pcs     trait_q, linear, adjusted for sex, age and PC1-10
#   trait_nopcs   trait_q, linear, adjusted for sex and age only
#   disease_pcs   disease, logistic (Firth regression where the logistic fit fails), sex, age, PC1-10
# and, to show that plink2 does nothing magic, the same linear test written out by hand for every
# variant on the chromosome of the L05 variant: first one lm() per variant for the 200 variants
# nearest to it, then the whole chromosome at once with the same formula in matrix form
# (assoc_stats() in lib/statgen.R). Both should agree with plink2 to the digits it prints.
# Outputs
#   OUT/scan_summary.tsv   for each scan: variants, lambda (genomic inflation), genome-wide hits
#                          (p < 5e-8) and suggestive hits (p < 1e-5) and the loci they fall in, top variant
#   OUT/hits.tsv           every variant with p < 1e-5 in each scan, and the teaching locus it sits in, if any
#   OUT/locus_scan.tsv.gz  every tested variant in the teaching loci L01-L09 (scans with PCs), for step 3
#   OUT/loop_vs_plink.tsv  the hand-written tests against plink2
#   OUT/fig2-manhattan.html, OUT/fig3-qq.html
# Needs plink2 on the PATH. Usage: Rscript posts/2.1-first-gwas/02_scan.R data results/post-2.1
# Python twin: 02_scan.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
C <- file.path(D, "cohort", "genotypes", "genome", "cohort")
G <- file.path(OUT, "gwas")
dir.create(G, recursive = TRUE, showWarnings = FALSE)
GWS <- 5e-8; SUGG <- 1e-5; MAF <- 0.05; WINDOW <- 1e6; BLOCK <- 20000L; N_LOOP <- 200L
THREADS <- Sys.getenv("THREADS", "2")

people <- fread(file.path(OUT, "people.tsv"), colClasses = c(sample = "character"))
pc_cols <- grep("^PC[0-9]+$", names(people), value = TRUE)
loci <- fread(file.path(D, "cohort", "loci.tsv"))[locus != "L10"]      # L10 stays hidden for the capstone
loci[, chr := sub("^chr", "", chr)]
truth <- fread(file.path(D, "truth", "truth.tsv"))
anchor <- truth[scenario == "gwas_only" & endpoint == "trait_q"][which.max(abs(endpoint_effect))]
achr <- sub("^chr", "", anchor$chr)

SCANS <- list(
  trait_pcs   = list(pheno = "trait_q", covars = c("male", "age", pc_cols), label = "trait: sex, age, 10 PCs"),
  trait_nopcs = list(pheno = "trait_q", covars = c("male", "age"), label = "trait: sex and age only"),
  disease_pcs = list(pheno = "disease", covars = c("male", "age", pc_cols), label = "disease: sex, age, 10 PCs"))

# plink2 reads case/control as 1 = control, 2 = case
pc <- data.table(IID = people$sample, trait_q = people$trait_q, disease = people$disease + 1L,
                 male = people$male, age = people$age)
for (j in pc_cols) pc[[j]] <- people[[j]]
setnames(pc, "IID", "#IID")
fwrite(pc, file.path(G, "pheno_covar.tsv"), sep = "\t")
writeLines(people$sample, file.path(G, "keep.txt"))

# ---- the scans -------------------------------------------------------------------------------------
# omit-ref: test the ALT allele (plink2's default A1 is the minor allele, which flips between variants)
run_scan <- function(tag) {
  s <- SCANS[[tag]]
  binary <- s$pheno == "disease"
  glm <- if (binary) c("--glm", "firth-fallback", "hide-covar", "omit-ref", "cols=chrom,pos,ref,alt,a1freq,firth,nobs,beta,se,tz,p")
         else c("--glm", "hide-covar", "omit-ref", "cols=chrom,pos,ref,alt,a1freq,nobs,orbeta,se,tz,p")
  st <- system2("plink2", c("--silent", "--threads", THREADS, "--pfile", C, "--keep", file.path(G, "keep.txt"),
                            "--maf", MAF, "--pheno", file.path(G, "pheno_covar.tsv"), "--pheno-name", s$pheno,
                            "--covar", file.path(G, "pheno_covar.tsv"), "--covar-name", s$covars,
                            "--covar-variance-standardize", glm, "--out", file.path(G, tag)))
  if (st != 0) stop("plink2 failed for ", tag)
  f <- file.path(G, paste0(tag, ".", s$pheno, if (binary) ".glm.logistic.hybrid" else ".glm.linear"))
  r <- fread(f, colClasses = list(character = c("#CHROM", "ID", "REF", "ALT", "A1")))
  setnames(r, intersect(c("SE", "LOG(OR)_SE"), names(r)), "se")
  setnames(r, intersect(c("T_STAT", "Z_STAT"), names(r)), "stat")
  setnames(r, c("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_FREQ", "OBS_CT", "BETA", "P"),
           c("chr", "pos", "id", "ref", "alt", "a1", "alt_freq", "n", "beta", "p"))
  if (any(r$a1 != r$alt)) stop(tag, ": plink2 tested a non-ALT allele")
  r <- r[!is.na(p), .(chr = sub("^chr", "", chr), pos, id, ref, alt, alt_freq, n, beta, se, stat, p)]
  r[, mlog10p := -log10(p)]
  file.remove(f)
  r
}

in_locus <- function(chrom, pos) {         # the teaching locus (L01-L09) a variant sits in, or ""
  out <- rep("", length(pos))
  for (k in seq_len(nrow(loci))) out[chrom == loci$chr[k] & pos >= loci$start[k] & pos <= loci$end[k]] <- loci$locus[k]
  out
}
count_loci <- function(chrom, pos) {       # groups of hits, a new group wherever the gap exceeds 1 Mb
  if (!length(pos)) return(0L)
  o <- order(chrom, pos, method = "radix")
  cc <- chrom[o]; pp <- pos[o]
  as.integer(1L + sum(cc[-1] != cc[-length(cc)] | diff(pp) > WINDOW))
}
chr_num <- function(x) suppressWarnings(ifelse(is.na(as.integer(x)), 99L, as.integer(x)))

res <- list(); summ <- list(); hits <- list(); lscan <- list()
for (tag in names(SCANS)) {
  cat("== scan", tag, "\n")
  r <- run_scan(tag)
  lam <- median(qchisq(r$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  g <- r$p < GWS; s <- r$p < SUGG
  top <- r[which.max(mlog10p)]
  summ[[tag]] <- data.table(scan = tag, model = SCANS[[tag]]$label, people = max(r$n), variants = nrow(r), lambda = lam,
                            hits = sum(g), hit_loci = count_loci(r$chr[g], r$pos[g]),
                            suggestive = sum(s), suggestive_loci = count_loci(r$chr[s], r$pos[s]),
                            top_id = top$id, top_mlog10p = top$mlog10p, top_locus = in_locus(top$chr, top$pos))
  h <- r[s, .(scan = tag, chr, pos, id, ref, alt, alt_freq, beta, se, mlog10p)]
  h[, locus := in_locus(chr, pos)]
  hits[[tag]] <- h
  if (tag != "trait_nopcs") {
    w <- in_locus(r$chr, r$pos)
    lscan[[tag]] <- r[w != "", .(scan = tag, locus = w[w != ""], chr, pos, id, alt_freq, beta, se, mlog10p)]
  }
  res[[tag]] <- r[, .(chr, pos, id, alt, beta, se, p, mlog10p)]
  print(summ[[tag]])
}
summ <- rbindlist(summ)
write_tsv(summ, file.path(OUT, "scan_summary.tsv"))
hits <- rbindlist(hits)
hits <- hits[order(match(scan, names(SCANS)), chr_num(chr), pos, id)]
write_tsv(hits, file.path(OUT, "hits.tsv"))
lscan <- rbindlist(lscan)
lscan <- lscan[order(match(scan, names(SCANS)), locus, pos, id)]
write_tsv(lscan, file.path(OUT, "locus_scan.tsv.gz"))

# ---- the same test by hand, on the chromosome of the L05 variant -------------------------------------------
cat("== by hand, chromosome", achr, "\n")
sub_prefix <- file.path(G, paste0("chr", achr))
st <- system2("plink2", c("--silent", "--threads", THREADS, "--pfile", C, "--keep", file.path(G, "keep.txt"),
                          "--indiv-sort", "f", file.path(G, "keep.txt"), "--chr", achr, "--maf", MAF,
                          "--make-bed", "--out", sub_prefix))
if (st != 0) stop("plink2 failed to extract chromosome ", achr)
bim <- fread(paste0(sub_prefix, ".bim"), header = FALSE, col.names = c("chr", "id", "cm", "pos", "a1", "a2"),
             colClasses = list(character = c(1, 2, 5, 6)))
pl <- res$trait_pcs[match(bim$id, id)]
alt <- pl$alt
y <- people$trait_q
Xc <- as.matrix(people[, c("male", "age", pc_cols), with = FALSE])
X <- cbind(1, Xc)
df <- length(y) - ncol(X) - 1
t_mlog10p <- function(t) -(pt(-abs(t), df, log.p = TRUE) + log(2)) / log(10)
oriented <- function(from, to) {           # genotypes as ALT allele counts; missing calls get the variant mean
  g <- read_bed(sub_prefix, from, to)
  flip <- bim$a1[from:to] != alt[from:to]
  g[flip, ] <- 2 - g[flip, ]
  if (anyNA(g)) for (i in which(rowSums(is.na(g)) > 0)) g[i, is.na(g[i, ])] <- mean(g[i, ], na.rm = TRUE)
  g
}
# (a) one lm() per variant, for the variants nearest the L05 variant
near <- sort(order(abs(bim$pos - anchor$pos))[seq_len(min(N_LOOP, nrow(bim)))])
gl <- oriented(min(near), max(near))
t0 <- proc.time()[["elapsed"]]
loop <- rbindlist(lapply(seq_len(nrow(gl)), function(i) {
  s <- summary(lm(y ~ gl[i, ] + Xc))$coefficients[2, ]
  data.table(id = bim$id[min(near) + i - 1L], beta = s[[1]], se = s[[2]], stat = s[[3]])
}))
t_loop <- proc.time()[["elapsed"]] - t0
# (b) the whole chromosome at once, in matrix form
t0 <- proc.time()[["elapsed"]]
mat <- list()
for (st in seq(1L, nrow(bim), by = BLOCK)) {
  en <- min(nrow(bim), st + BLOCK - 1L)
  a <- assoc_stats(oriented(st, en), y, X)
  mat[[length(mat) + 1]] <- data.table(id = bim$id[st:en], beta = a$beta, se = a$se, stat = a$z)
}
mat <- rbindlist(mat)
t_mat <- proc.time()[["elapsed"]] - t0
cat(sprintf("  %d lm() fits: %.1f s; %d variants in matrix form: %.1f s\n", nrow(loop), t_loop, nrow(mat), t_mat))
compare <- function(method, h) {
  p <- pl[match(h$id, pl$id)]
  ok <- !is.na(h$se) & !is.na(p$se)
  a <- h[id == anchor$variant_id]
  data.table(method = method, chr = achr, variants = sum(ok),
             max_abs_beta_diff = max(abs(h$beta[ok] - p$beta[ok])),
             max_rel_se_diff = max(abs(h$se[ok] - p$se[ok]) / p$se[ok]),
             max_abs_mlog10p_diff = max(abs(t_mlog10p(h$stat[ok]) - p$mlog10p[ok])),
             anchor_beta = if (nrow(a)) a$beta else NA_real_,
             anchor_mlog10p = if (nrow(a)) t_mlog10p(a$stat) else NA_real_)
}
pa <- pl[id == anchor$variant_id]
lvp <- rbind(data.table(method = "plink2", chr = achr, variants = sum(!is.na(pl$se)), max_abs_beta_diff = 0,
                        max_rel_se_diff = 0, max_abs_mlog10p_diff = 0,
                        anchor_beta = if (nrow(pa)) pa$beta else NA_real_, anchor_mlog10p = if (nrow(pa)) pa$mlog10p else NA_real_),
             compare("one lm() per variant", loop), compare("matrix form", mat))
write_tsv(lvp, file.path(OUT, "loop_vs_plink.tsv"))
print(lvp)
file.remove(paste0(sub_prefix, c(".bed", ".bim", ".fam")))

# ---- figure 2: Manhattan plots, trait and disease -------------------------------------------------------------
r0 <- res$trait_pcs
chroms <- unique(r0$chr)
chroms <- chroms[order(chr_num(chroms))]
size <- r0[, .(len = max(pos)), by = chr][match(chroms, chr), as.numeric(len)]
offset <- setNames(c(0, cumsum(size)[-length(size)]), chroms)
mid <- offset + size / 2
panel <- function(tag, title, legend) {
  r <- res[[tag]]
  w <- in_locus(r$chr, r$pos) != ""
  # millions of points will not fit in a web page: keep one variant per 2 Mb x 0.2 (-log10 p) cell,
  # which draws the same picture, and every variant in a teaching locus
  sel <- w | !duplicated(data.frame(r$chr, r$pos %/% 2e6, round(r$mlog10p / 0.2)))
  r <- r[sel]; w <- w[sel]
  gx <- r$pos + offset[r$chr]
  odd <- (match(r$chr, chroms) - 1L) %% 2L
  f <- plot_ly()
  for (grp in list(list(odd == 0 & !w, COLORS[["blue"]], "variant", 3), list(odd == 1 & !w, "#6da7ec", "variant", 3),
                   list(w, COLORS[["orange"]], "in a teaching locus (L01 to L09)", 5))) {
    k <- grp[[1]]
    f <- add_trace(f, x = gx[k], y = r$mlog10p[k], type = "scattergl", mode = "markers", name = grp[[3]],
                   showlegend = legend && grp[[2]] != "#6da7ec",
                   marker = list(color = grp[[2]], size = grp[[4]]), text = r$id[k],
                   hovertemplate = "%{text}<br>-log10 p %{y:.1f}<extra></extra>")
  }
  hl <- function(y, dash) list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = y, y1 = y,
                                line = list(color = INK2, dash = dash, width = 1))
  layout(f, shapes = list(hl(-log10(GWS), "dot"), hl(-log10(SUGG), "dash")),
         yaxis = list(title = "-log10 p", gridcolor = LINE, zeroline = FALSE, rangemode = "tozero"),
         xaxis = list(tickvals = unname(mid), ticktext = chroms, gridcolor = LINE, zeroline = FALSE),
         annotations = list(list(text = title, x = 0, y = 1.05, xref = "paper", yref = "paper", xanchor = "left",
                                 showarrow = FALSE, font = list(size = 14))))
}
f2 <- subplot(panel("trait_pcs", "The trait (linear regression)", TRUE),
              panel("disease_pcs", "The disease (logistic regression)", FALSE),
              nrows = 2, shareX = TRUE, titleY = TRUE, margin = 0.06) |>
  base_layout(legend = list(orientation = "h", y = -0.12), height = 620)
save_figure(f2, file.path(OUT, "fig2-manhattan.html"), "Manhattan plots")

# ---- figure 3: QQ plots and lambda ----------------------------------------------------------------------------
f3 <- plot_ly()
qq <- list(c("trait_nopcs", "trait, no PCs", COLORS[["orange"]]), c("trait_pcs", "trait, 10 PCs", COLORS[["blue"]]),
           c("disease_pcs", "disease, 10 PCs", COLORS[["aqua"]]))
top <- 0
for (k in qq) {
  obs <- sort(res[[k[1]]]$mlog10p, decreasing = TRUE)
  ex <- -log10((seq_along(obs) - 0.5) / length(obs))
  sel <- seq_along(obs) <= 2000 | (seq_along(obs) - 1) %% 500 == 0
  nm <- sprintf("%s (lambda %.2f)", k[2], summ[scan == k[1]]$lambda)
  f3 <- add_trace(f3, x = ex[sel], y = obs[sel], type = "scattergl", mode = "markers", name = nm,
                  marker = list(color = k[3], size = 4),
                  hovertemplate = paste0(k[2], ": expected %{x:.2f}, observed %{y:.2f}<extra></extra>"))
  top <- max(top, obs[1], ex[1])
}
f3 <- add_trace(f3, x = c(0, top), y = c(0, top), type = "scatter", mode = "lines", showlegend = FALSE,
                hoverinfo = "skip", line = list(color = INK2, dash = "dash", width = 1)) |>
  layout(xaxis = list(title = "expected -log10 p", gridcolor = LINE, zeroline = FALSE),
         yaxis = list(title = "observed -log10 p", gridcolor = LINE, zeroline = FALSE)) |>
  base_layout(legend = list(orientation = "h", y = -0.2))
save_figure(f3, file.path(OUT, "fig3-qq.html"), "QQ plots")
print(summ)
