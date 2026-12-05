#!/usr/bin/env Rscript
# Post 1.2, step 4: genotype QC of the messy chip from step 3, one check at a time, in the usual
# order, and a scorecard against what was planted.
#   1  variants with call rate < 95% (a loose first pass, so bad variants don't sink good people)
#   2  people with call rate < 98%
#   3  variants with call rate < 98%
#   4  sex check: chromosome X heterozygosity (F) against the recorded sex
#   5  heterozygosity outliers (mean +- 3 SD), within each ancestry
#   6  Hardy-Weinberg in controls, within each ancestry, p < 1e-6
#   7  Hardy-Weinberg in cases, within each ancestry, p < 1e-10
#   8  call rate that differs between cases and controls, p < 1e-5
#   9  minor allele frequency < 1%
# Also how two tempting shortcuts would do: one heterozygosity rule for everyone, and
# Hardy-Weinberg on everyone at once.
#   OUT/qc_steps.tsv, qc_shortcuts.tsv, qc_people.tsv, qc_variants.tsv.gz, qc_planted.tsv
#   OUT/qc/keep_people.txt, OUT/qc/keep_variants.txt   (for plink2 --keep / --extract)
#   OUT/fig2-missingness.html, fig3-people.html, fig4-hwe.html
# Needs plink2 on the PATH (for the Hardy-Weinberg tests).
# Usage: Rscript posts/1.2-genotype-qc/04_qc.R data results/post-1.2
# Python twin: 04_qc.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
CH <- file.path(OUT, "chip"); Q <- file.path(OUT, "qc")
dir.create(Q, recursive = TRUE, showWarnings = FALSE)
VAR_CALL_LOOSE <- 0.95; PERSON_CALL <- 0.98; VAR_CALL <- 0.98
FEMALE_MAX_F <- 0.2; MALE_MIN_F <- 0.8
HET_SD <- 3
HWE_CONTROLS <- 1e-6; HWE_CASES <- 1e-10
DIFF_MISS <- 1e-5
MAF_MIN <- 0.01

fam <- fread(file.path(CH, "raw.fam"), header = FALSE)
bim <- fread(file.path(CH, "raw.bim"), header = FALSE, colClasses = list(character = 1))
ids <- fam$V2; n <- length(ids); m <- nrow(bim)
truth_s <- fread(file.path(OUT, "planted_samples.tsv"))[match(ids, sample)]
truth_v <- fread(file.path(OUT, "planted_variants.tsv"))
vplant <- truth_v$problem[match(bim$V2, truth_v$id)]; vplant[is.na(vplant)] <- "none"
anc <- fread(file.path(D, "cohort", "samples.tsv"))[match(ids, sample), superpopulation]
case <- fread(file.path(D, "cohort", "clinical", "clinical.tsv"))[match(ids, sample), disease] == 1
recorded <- ifelse(fam$V5 == 1, "male", "female")
isx <- bim$V1 %in% c("X", "23")

g <- read_bed(file.path(CH, "raw"))           # variants x people, A1 counts, NA = failed call
called <- !is.na(g)
removed_p <- rep(NA_integer_, n); removed_v <- rep(NA_integer_, m)   # step at which each was removed
keep_p <- function() is.na(removed_p)
keep_v <- function() is.na(removed_v)

# 1-3: call rates
cr_v_all <- rowMeans(called)
removed_v[cr_v_all < VAR_CALL_LOOSE] <- 1L
cr_p <- colMeans(called[keep_v(), , drop = FALSE])
removed_p[cr_p < PERSON_CALL] <- 2L
cr_v <- rowMeans(called[, keep_p(), drop = FALSE])
removed_v[keep_v() & cr_v < VAR_CALL] <- 3L

# heterozygosity (share of a person's calls that are heterozygous) and chromosome X F, with
# allele frequencies from the person's own ancestry
het_rate <- colSums(g[keep_v() & !isx, , drop = FALSE] == 1L, na.rm = TRUE) /
            colSums(called[keep_v() & !isx, , drop = FALSE])
x_f <- rep(NA_real_, n)
for (a in sort(unique(anc))) {
  s <- anc == a & keep_p()
  gx <- g[keep_v() & isx, s, drop = FALSE]
  p <- rowMeans(gx, na.rm = TRUE) / 2
  e <- colSums(2 * p * (1 - p) * !is.na(gx))
  x_f[s] <- 1 - colSums(gx == 1L, na.rm = TRUE) / e
}
# 4: sex check
x_sex <- ifelse(x_f < FEMALE_MAX_F, "female", ifelse(x_f > MALE_MIN_F, "male", "unclear"))
sex_flag <- keep_p() & ((recorded == "female" & x_f > MALE_MIN_F) | (recorded == "male" & x_f < FEMALE_MAX_F))
removed_p[sex_flag] <- 4L
# 5: heterozygosity outliers within ancestry (and, for comparison, with one rule for everyone)
band <- function(s) { mu <- mean(het_rate[s]); sdv <- sd(het_rate[s]); c(mu - HET_SD * sdv, mu + HET_SD * sdv) }
het_lo <- het_hi <- rep(NA_real_, n)
for (a in sort(unique(anc))) {
  s <- anc == a & keep_p(); b <- band(s)
  het_lo[anc == a] <- b[1]; het_hi[anc == a] <- b[2]
}
het_flag <- keep_p() & (het_rate < het_lo | het_rate > het_hi)
pooled <- band(keep_p())
het_flag_pooled <- keep_p() & (het_rate < pooled[1] | het_rate > pooled[2])
removed_p[het_flag] <- 5L

# 6-7: Hardy-Weinberg exact tests by plink2, in each ancestry x status group, on the people kept
hardy <- function(people, tag) {
  pf <- file.path(Q, paste0(tag, ".keep")); vf <- file.path(Q, "hwe.extract")
  fwrite(data.table(0, ids[people]), pf, sep = "\t", col.names = FALSE)
  writeLines(bim$V2[keep_v() & !isx], vf)
  system2("plink2", c("--silent", "--bfile", file.path(CH, "raw"), "--keep", pf, "--extract", vf,
                      "--hardy", "--out", file.path(Q, tag)))
  h <- fread(file.path(Q, paste0(tag, ".hardy")))
  file.remove(pf, file.path(Q, paste0(tag, c(".hardy", ".log"))))
  out <- rep(NA_real_, m); out[match(h$ID, bim$V2)] <- h$P; out
}
hwe <- list()
for (a in sort(unique(anc))) for (st in c("controls", "cases")) {
  hwe[[paste(a, st)]] <- hardy(keep_p() & anc == a & (case == (st == "cases")), paste0("hwe_", a, "_", st))
}
hwe_everyone <- hardy(keep_p(), "hwe_everyone")
min_p <- function(cols) { x <- do.call(pmin, c(hwe[cols], na.rm = TRUE)); x }
hwe_controls <- min_p(grep("controls$", names(hwe)))
hwe_cases <- min_p(grep("cases$", names(hwe)))
removed_v[keep_v() & !isx & hwe_controls < HWE_CONTROLS] <- 6L
removed_v[keep_v() & !isx & hwe_cases < HWE_CASES] <- 7L

# 8: does the call rate differ between cases and controls? Fisher's exact test (two-sided)
fisher_p <- function(x, t, n1, N) {
  # x failed calls among n1 cases, t failed calls among all N people
  key <- paste(x, t); u <- !duplicated(key); out <- numeric(length(x))
  pu <- mapply(function(xi, ti) {
    lo <- max(0, ti - (N - n1)); hi <- min(ti, n1)
    d <- dhyper(lo:hi, ti, N - ti, n1)
    min(1, sum(d[d <= dhyper(xi, ti, N - ti, n1) * (1 + 1e-7)]))
  }, x[u], t[u])
  pu[match(key, key[u])]
}
kp <- keep_p()
miss_cases <- rowSums(!called[, kp & case, drop = FALSE])
miss_all <- rowSums(!called[, kp, drop = FALSE])
diff_miss <- fisher_p(miss_cases, miss_all, sum(kp & case), sum(kp))
removed_v[keep_v() & diff_miss < DIFF_MISS] <- 8L
# 9: minor allele frequency
af <- rowSums(g[, kp, drop = FALSE], na.rm = TRUE) / (2 * rowSums(called[, kp, drop = FALSE]))
maf <- pmin(af, 1 - af)
removed_v[keep_v() & maf < MAF_MIN] <- 9L

# ---- tables -----------------------------------------------------------------------------------
steps <- data.table(step = 1:9,
  check = c("variant call rate below 95%", "person call rate below 98%", "variant call rate below 98%",
            "sex check (chromosome X)", "heterozygosity outlier, within ancestry",
            "Hardy-Weinberg in controls, p < 1e-6", "Hardy-Weinberg in cases, p < 1e-10",
            "call rate differs in cases and controls, p < 1e-5", "minor allele frequency below 1%"),
  unit = c("variants", "people", "variants", "people", "people", "variants", "variants", "variants", "variants"))
steps[, removed := mapply(function(s, u) if (u == "people") sum(removed_p == s, na.rm = TRUE) else sum(removed_v == s, na.rm = TRUE), step, unit)]
steps[, planted := mapply(function(s, u) if (u == "people") sum(removed_p == s & truth_s$problem != "none", na.rm = TRUE)
                                         else sum(removed_v == s & vplant != "none", na.rm = TRUE), step, unit)]
steps[, innocent := removed - planted]
steps[, left := mapply(function(s, u) if (u == "people") sum(is.na(removed_p) | removed_p > s) else sum(is.na(removed_v) | removed_v > s), step, unit)]
write_tsv(steps, file.path(OUT, "qc_steps.tsv"))

hwe_pooled_flag <- keep_v() | removed_v %in% 6:9
hwe_pooled_flag <- !is.na(removed_v) & removed_v >= 6 | is.na(removed_v)          # variants that reached step 6
shortcuts <- data.table(
  shortcut = c("one heterozygosity rule for everyone (mean +- 3 SD)", "the within-ancestry rule (step 5)",
               "Hardy-Weinberg on everyone at once, p < 1e-6", "Hardy-Weinberg in controls within ancestry (step 6)"),
  unit = c("people", "people", "variants", "variants"),
  flagged = c(sum(het_flag_pooled), sum(het_flag),
              sum(hwe_pooled_flag & !isx & hwe_everyone < HWE_CONTROLS, na.rm = TRUE),
              sum(hwe_pooled_flag & !isx & hwe_controls < HWE_CONTROLS, na.rm = TRUE)),
  planted = c(sum(het_flag_pooled & truth_s$problem == "contaminated"), sum(het_flag & truth_s$problem == "contaminated"),
              sum(hwe_pooled_flag & !isx & hwe_everyone < HWE_CONTROLS & vplant != "none", na.rm = TRUE),
              sum(hwe_pooled_flag & !isx & hwe_controls < HWE_CONTROLS & vplant != "none", na.rm = TRUE)))
shortcuts[, innocent := flagged - planted]
write_tsv(shortcuts, file.path(OUT, "qc_shortcuts.tsv"))

people <- data.table(sample = ids, superpopulation = anc, disease = as.integer(case), recorded_sex = recorded,
                     call_rate = round(cr_p, 6), het_rate = round(het_rate, 6), het_low = round(het_lo, 6),
                     het_high = round(het_hi, 6), x_f = round(x_f, 6), x_sex = x_sex,
                     removed_at = removed_p, planted = truth_s$problem)
write_tsv(people, file.path(OUT, "qc_people.tsv"))
r6 <- function(x) signif(x, 6)
variants <- data.table(id = bim$V2, chr = bim$V1, pos = bim$V4, call_rate = round(cr_v_all, 6),
                       hwe_everyone = r6(hwe_everyone), hwe_controls = r6(hwe_controls), hwe_cases = r6(hwe_cases),
                       hwe_eur_controls = r6(hwe[["EUR controls"]]), hwe_eur_cases = r6(hwe[["EUR cases"]]),
                       diff_miss = r6(diff_miss), maf = round(maf, 6), removed_at = removed_v, planted = vplant)
write_tsv(variants, file.path(OUT, "qc_variants.tsv.gz"))
planted <- rbind(
  data.table(unit = "people", problem = truth_s$problem, step = removed_p)[problem != "none"],
  data.table(unit = "variants", problem = vplant, step = removed_v)[problem != "none"])
planted <- planted[, .(planted = .N, caught = sum(!is.na(step)),
                       caught_at = paste(sort(unique(step[!is.na(step)])), collapse = ",")), by = .(unit, problem)]
setorder(planted, unit, problem)
write_tsv(planted, file.path(OUT, "qc_planted.tsv"))
fwrite(data.table(0, ids[keep_p()]), file.path(Q, "keep_people.txt"), sep = "\t", col.names = FALSE)
writeLines(bim$V2[keep_v()], file.path(Q, "keep_variants.txt"))
print(steps)
print(shortcuts)
print(planted)
cat(sprintf("after QC: %d of %d people, %d of %d variants\n", sum(keep_p()), n, sum(keep_v()), m))

# ---- figures ----------------------------------------------------------------------------------
GREY <- "rgba(120,120,120,0.55)"
# figure 2: call rates
pp <- people[order(call_rate)][, rank := .I]
low <- pp$planted == "low_dna"
f2 <- plot_ly()
f2 <- add_markers(f2, data = pp[!low], x = ~rank, y = ~100 * call_rate, name = "person", xaxis = "x", yaxis = "y",
                  marker = list(color = GREY, size = 5), text = ~sample,
                  hovertemplate = "%{text}<br>call rate %{y:.2f}%<extra></extra>")
f2 <- add_markers(f2, data = pp[low], x = ~rank, y = ~100 * call_rate, name = "planted: poor DNA", xaxis = "x", yaxis = "y",
                  marker = list(color = COLORS[["orange"]], size = 9), text = ~sample,
                  hovertemplate = "%{text}<br>call rate %{y:.2f}%<extra></extra>")
brk <- seq(0.70, 1, by = 0.005)
cnt <- function(x) as.numeric(table(cut(pmax(x, 0.70), brk, include.lowest = TRUE)))
mid <- 100 * (brk[-1] + brk[-length(brk)]) / 2
f2 <- add_bars(f2, x = mid, y = cnt(cr_v_all[vplant == "none"]), name = "variant", xaxis = "x2", yaxis = "y2",
               marker = list(color = GREY), hovertemplate = "call rate %{x:.2f}%<br>%{y} variants<extra></extra>")
f2 <- add_bars(f2, x = mid, y = cnt(cr_v_all[vplant != "none"]), name = "planted: bad probe", xaxis = "x2", yaxis = "y2",
               marker = list(color = COLORS[["orange"]]), hovertemplate = "call rate %{x:.2f}%<br>%{y} planted variants<extra></extra>")
f2 <- base_layout(f2, barmode = "stack", bargap = 0.05,
  xaxis = list(domain = c(0, 0.42), title = "people, from worst to best", zeroline = FALSE, showgrid = FALSE),
  yaxis = list(title = "call rate (%)", gridcolor = LINE),
  xaxis2 = list(domain = c(0.55, 1), anchor = "y2", title = "variant call rate (%)", range = c(70, 100.3)),
  yaxis2 = list(anchor = "x2", type = "log", dtick = 1, title = "variants", gridcolor = LINE),
  shapes = list(list(type = "line", xref = "x domain", yref = "y", x0 = 0, x1 = 1, y0 = 98, y1 = 98, line = list(dash = "dot", color = INK2)),
                list(type = "line", xref = "x2", yref = "y2 domain", x0 = 95, x1 = 95, y0 = 0, y1 = 1, line = list(dash = "dot", color = INK2)),
                list(type = "line", xref = "x2", yref = "y2 domain", x0 = 98, x1 = 98, y0 = 0, y1 = 1, line = list(dash = "dot", color = INK2))),
  annotations = list(list(text = "People", x = 0.21, y = 1.08, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14)),
                     list(text = "Variants", x = 0.775, y = 1.08, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14))),
  legend = list(orientation = "h", y = -0.2))
save_figure(f2, file.path(OUT, "fig2-missingness.html"), "Call rates of people and variants")

# figure 3: heterozygosity, and the sex check
f3 <- plot_ly()
ac <- c(EUR = COLORS[["blue"]], AFR = COLORS[["aqua"]])
an <- c(EUR = "European", AFR = "Yoruba")
st <- people[!is.na(het_rate)]
for (a in names(ac)) {
  s <- st[superpopulation == a]
  f3 <- add_markers(f3, data = s, x = ~100 * call_rate, y = ~100 * het_rate, name = an[[a]], xaxis = "x", yaxis = "y",
                    marker = list(color = ac[[a]], size = 6, opacity = 0.7), text = ~paste0(sample, " (", planted, ")"),
                    hovertemplate = "%{text}<br>call rate %{x:.2f}%<br>heterozygous %{y:.2f}%<extra></extra>")
}
pl <- st[planted == "contaminated"]
f3 <- add_markers(f3, data = pl, x = ~100 * call_rate, y = ~100 * het_rate, name = "planted: contaminated", xaxis = "x", yaxis = "y",
                  marker = list(color = "rgba(0,0,0,0)", size = 15, line = list(color = COLORS[["orange"]], width = 2)),
                  hoverinfo = "skip")
bands <- unique(people[, .(superpopulation, het_low, het_high)])
shp <- list()
for (a in names(ac)) {
  b <- bands[superpopulation == a]
  shp[[length(shp) + 1]] <- list(type = "rect", xref = "x domain", yref = "y", x0 = 0, x1 = 1, y0 = 100 * b$het_low,
                                 y1 = 100 * b$het_high, fillcolor = ac[[a]], opacity = 0.10, line = list(width = 0), layer = "below")
}
for (y in 100 * pooled) shp[[length(shp) + 1]] <- list(type = "line", xref = "x domain", yref = "y", x0 = 0, x1 = 1, y0 = y, y1 = y,
                                                       line = list(dash = "dash", color = INK2))
sx <- people[!is.na(x_f)]
sx[, xpos := ifelse(recorded_sex == "female", 0, 1) + (det_unif(11, .I) - 0.5) * 0.5]
for (s in c("female", "male")) {
  k <- sx[recorded_sex == s]
  f3 <- add_markers(f3, data = k, x = ~xpos, y = ~x_f, name = paste("recorded", s), xaxis = "x2", yaxis = "y2",
                    marker = list(color = if (s == "female") COLORS[["magenta"]] else COLORS[["blue"]], size = 6, opacity = 0.6),
                    text = ~paste0(sample, " (", planted, ")"), hovertemplate = "%{text}<br>X F = %{y:.2f}<extra></extra>")
}
bad <- sx[removed_at == 4]
f3 <- add_markers(f3, data = bad, x = ~xpos, y = ~x_f, name = "sex check fails", xaxis = "x2", yaxis = "y2",
                  marker = list(color = "rgba(0,0,0,0)", size = 15, line = list(color = COLORS[["orange"]], width = 2)), hoverinfo = "skip")
for (y in c(FEMALE_MAX_F, MALE_MIN_F)) shp[[length(shp) + 1]] <- list(type = "line", xref = "x2 domain", yref = "y2", x0 = 0, x1 = 1,
                                                                      y0 = y, y1 = y, line = list(dash = "dot", color = INK2))
f3 <- base_layout(f3, shapes = shp,
  xaxis = list(domain = c(0, 0.55), title = "call rate (%)", gridcolor = LINE),
  yaxis = list(title = "heterozygous calls (%)", gridcolor = LINE),
  xaxis2 = list(domain = c(0.68, 1), anchor = "y2", tickvals = c(0, 1), ticktext = c("recorded female", "recorded male"), range = c(-0.6, 1.6)),
  yaxis2 = list(anchor = "x2", title = "chromosome X inbreeding F", gridcolor = LINE),
  annotations = list(list(text = "Heterozygosity", x = 0.275, y = 1.08, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14)),
                     list(text = "Sex check", x = 0.84, y = 1.08, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14))),
  legend = list(orientation = "h", y = -0.2))
save_figure(f3, file.path(OUT, "fig3-people.html"), "Heterozygosity and the sex check")

# figure 4: Hardy-Weinberg QQ plots (all points with p < 0.01, every 100th of the rest)
qq <- function(p, plant) {
  ok <- !is.na(p); p <- p[ok]; plant <- plant[ok]
  o <- order(p); p <- p[o]; plant <- plant[o]
  e <- -log10(seq_along(p) / (length(p) + 1)); y <- -log10(pmax(p, 1e-300))
  keep <- p < 0.01 | seq_along(p) %% 100 == 0
  data.table(e = round(e, 3), y = round(y, 3), plant = plant)[keep]
}
reach6 <- is.na(removed_v) | removed_v >= 6
panels <- list(list(p = hwe_everyone, t = "Everyone together"), list(p = hwe[["EUR controls"]], t = "European controls"),
               list(p = hwe[["EUR cases"]], t = "European cases"))
f4 <- plot_ly(); ann <- list(); shp <- list()
for (i in seq_along(panels)) {
  d <- qq(ifelse(reach6 & !isx, panels[[i]]$p, NA), vplant)
  xa <- if (i == 1) "x" else paste0("x", i); ya <- if (i == 1) "y" else paste0("y", i)
  for (pl in c(TRUE, FALSE)) {             # planted first, so the ordinary variants sit on top
    k <- d[(plant != "none") == pl]
    f4 <- add_markers(f4, data = k, x = ~e, y = ~y, xaxis = xa, yaxis = ya, showlegend = i == 1,
                      name = if (pl) "planted bad probe" else "variant", legendgroup = if (pl) "p" else "v",
                      marker = list(color = if (pl) COLORS[["orange"]] else GREY, size = if (pl) 6 else 4),
                      text = ~plant, hovertemplate = "expected %{x:.1f}<br>observed %{y:.1f}<br>%{text}<extra></extra>")
  }
  mx <- max(d$e)
  f4 <- add_lines(f4, x = c(0, mx), y = c(0, mx), xaxis = xa, yaxis = ya, showlegend = FALSE,
                  line = list(color = LINE, dash = "dot"), hoverinfo = "skip")
  ann[[i]] <- list(text = panels[[i]]$t, x = (i - 0.5) / 3, y = 1.08, xref = "paper", yref = "paper", showarrow = FALSE, font = list(size = 14))
}
f4 <- base_layout(f4, annotations = ann, legend = list(orientation = "h", y = -0.22),
  xaxis = list(domain = c(0, 0.28), title = "expected -log10 p", gridcolor = LINE),
  yaxis = list(title = "observed -log10 p", gridcolor = LINE),
  xaxis2 = list(domain = c(0.36, 0.64), anchor = "y2", title = "expected -log10 p", gridcolor = LINE),
  yaxis2 = list(anchor = "x2", gridcolor = LINE),
  xaxis3 = list(domain = c(0.72, 1), anchor = "y3", title = "expected -log10 p", gridcolor = LINE),
  yaxis3 = list(anchor = "x3", gridcolor = LINE))
save_figure(f4, file.path(OUT, "fig4-hwe.html"), "Hardy-Weinberg tests")
