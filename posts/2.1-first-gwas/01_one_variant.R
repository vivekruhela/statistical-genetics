#!/usr/bin/env Rscript
# Post 2.1, step 1: one variant, one test, by hand. Before scanning the genome, test a single variant
# the long way and read off everything the scan will later report for millions of them.
#   - the people: everyone post 1.3 kept, with sex, age and the first 10 PCs from post 1.3
#   - the quantitative trait at the strong planted locus (L05, scenario gwas_only), by linear regression:
#       trait_q ~ ALT dosage + sex + age (+ PC1-10)
#   - the disease at the planted disease locus (L08, scenario binary), by logistic regression:
#       disease ~ ALT dosage + sex + age (+ PC1-10)
#   Each model is fitted with and without the PCs, to show how little they move a variant that is
#   not tied to ancestry. We cheat once here and take the two variants from the answer key; step 3
#   checks whether the scan finds them without help.
# Outputs
#   OUT/people.tsv           the people and covariates every later step uses
#   OUT/one_variant.tsv      beta, standard error, test statistic, p for each variant and model
#   OUT/genotype_means.tsv   people, mean trait and share of cases by genotype (0, 1, 2 ALT alleles)
#   OUT/fig1-one-variant.html
# Usage: Rscript posts/2.1-first-gwas/01_one_variant.R data results/post-2.1 results/post-1.3
# (the third argument is the folder with post 1.3's pcs.tsv and keep_unrelated.txt)
# Python twin: 01_one_variant.py (same tables).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")
source("lib/figures.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]; PCS <- if (length(args) >= 3) args[3] else "results/post-1.3"
N_PCS <- 10L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- the people -------------------------------------------------------------------------------------
clin <- fread(file.path(D, "cohort", "clinical", "clinical.tsv"), colClasses = c(sample = "character"))
pcs <- fread(file.path(PCS, "pcs.tsv"), colClasses = c(sample = "character"))
kf <- file.path(PCS, "keep_unrelated.txt")
keep <- if (file.exists(kf)) readLines(kf) else pcs$sample
pc_cols <- paste0("PC", seq_len(N_PCS))
clin <- clin[sample %in% keep & sample %in% pcs$sample]
people <- clin[, .(sample, population, male = as.integer(sex == "male"), age, trait_q, disease)]
people <- cbind(people, pcs[match(people$sample, sample), ..pc_cols])
write_tsv(people, file.path(OUT, "people.tsv"))
n <- nrow(people)
cat(sprintf("%d people, %d cases of the disease\n", n, sum(people$disease)))

# ---- the two variants, from the answer key ------------------------------------------------------------
truth <- fread(file.path(D, "truth", "truth.tsv"))
model <- jsonlite::fromJSON(file.path(D, "truth", "model.json"))
strongest <- function(sc, ep) {
  t <- truth[scenario == sc & endpoint == ep, .(effect = sum(endpoint_effect)), by = .(locus, variant_id)]
  t[which.max(abs(effect))]
}
TESTS <- list(
  list(trait = "trait_q", v = strongest("gwas_only", "trait_q"), binary = FALSE,
       true_beta = function(e) model$trait_q$scale * e),          # trait_q = 50 + 10 x the latent trait
  list(trait = "disease", v = strongest("binary", "disease_liability"), binary = TRUE,
       true_beta = function(e) NA_real_))                            # liability scale: not an odds ratio
COVARS <- list(age_sex = c("male", "age"), age_sex_pcs = c("male", "age", pc_cols))

dosage <- function(locus, id) {      # ALT allele dosage of one variant, in the order of people;
  tr <- read_traw(file.path(D, "cohort", "genotypes", "loci", paste0(locus, ".traw")))
  g <- tr$g[id, ]
  g <- as.numeric(g[match(people$sample, names(g))])
  g[is.na(g)] <- mean(g, na.rm = TRUE)  # a missing call gets the average dosage, as plink2 does
  g
}

fit_one <- function(y, g, cv, binary) {
  X <- as.matrix(people[, ..cv])
  if (!binary) {
    f <- lm(y ~ g + X)
    s <- summary(f)$coefficients["g", ]
    df <- f$df.residual
    mlp <- -(pt(-abs(s[[3]]), df, log.p = TRUE) + log(2)) / log(10)
  } else {
    f <- glm(y ~ g + X, family = binomial, control = glm.control(epsilon = 1e-14, maxit = 100))
    s <- summary(f)$coefficients["g", ]
    df <- NA_real_
    mlp <- -(pnorm(-abs(s[[3]]), log.p = TRUE) + log(2)) / log(10)
  }
  data.table(beta = s[[1]], se = s[[2]], stat = s[[3]], df = df, p = 10^-mlp, mlog10p = mlp)
}

rows <- list(); means <- list(); geno <- list()
for (tt in TESTS) {
  id <- tt$v$variant_id; lid <- tt$v$locus
  g <- dosage(lid, id)
  y <- people[[tt$trait]]
  geno[[tt$trait]] <- g
  for (cv in names(COVARS)) {
    r <- fit_one(y, g, COVARS[[cv]], tt$binary)
    rows[[length(rows) + 1]] <- cbind(
      data.table(trait = tt$trait, locus = lid, variant_id = id, covariates = cv, n = n, alt_freq = mean(g) / 2),
      r, data.table(odds_ratio = if (tt$binary) exp(r$beta) else NA_real_, true_beta = tt$true_beta(tt$v$effect)))
  }
  gr <- round(g)
  means[[tt$trait]] <- data.table(trait = tt$trait, locus = lid, variant_id = id, genotype = 0:2,
                                  people = vapply(0:2, function(k) sum(gr == k), 0L),
                                  mean = vapply(0:2, function(k) if (any(gr == k)) mean(y[gr == k]) else NA_real_, 0))
}
one <- rbindlist(rows)
gm <- rbindlist(means)
write_tsv(one, file.path(OUT, "one_variant.tsv"))
write_tsv(gm, file.path(OUT, "genotype_means.tsv"))
print(one[, .(trait, locus, covariates, beta = signif(beta, 4), se = signif(se, 3), stat = round(stat, 2),
              p = signif(p, 3), odds_ratio = signif(odds_ratio, 3), true_beta = signif(true_beta, 3))])
print(gm)

# ---- figure 1: the trait by genotype at L05, and the share of cases by genotype at L08 ---------------------
q <- one[trait == "trait_q" & covariates == "age_sex_pcs"]
gq <- geno$trait_q; yq <- people$trait_q
jit <- (det_unif(501, seq_len(n)) - 0.5) * 0.5                 # the same jitter in R and Python
mq <- gm[trait == "trait_q"]
line_x <- c(-0.3, 2.3)
line_y <- mean(yq) + q$beta * (line_x - mean(gq))
p_left <- plot_ly() |>
  add_trace(x = gq + jit, y = yq, type = "scatter", mode = "markers", name = "one person",
            marker = list(color = COLORS[["blue"]], size = 5, opacity = 0.45),
            hovertemplate = "%{y:.1f}<extra></extra>") |>
  add_trace(x = mq$genotype, y = mq$mean, type = "scatter", mode = "markers", name = "average of each genotype",
            marker = list(color = COLORS[["orange"]], size = 12, symbol = "diamond"),
            text = paste(mq$people, "people"), hovertemplate = "%{x} copies: average %{y:.1f} (%{text})<extra></extra>") |>
  add_trace(x = line_x, y = line_y, type = "scatter", mode = "lines", name = "fitted slope (beta)",
            line = list(color = INK2, dash = "dash", width = 1.5), hoverinfo = "skip") |>
  layout(xaxis = list(title = "copies of the ALT allele (L05 variant)", tickvals = 0:2, gridcolor = LINE, zeroline = FALSE),
         yaxis = list(title = "trait", gridcolor = LINE, zeroline = FALSE))
md <- gm[trait == "disease"]
p_right <- plot_ly() |>
  add_trace(x = md$genotype, y = md$mean, type = "bar", name = "share of cases",
            marker = list(color = COLORS[["aqua"]]), text = paste(md$people, "people"),
            hovertemplate = "%{x} copies: %{y:.0%} cases (%{text})<extra></extra>") |>
  layout(xaxis = list(title = "copies of the ALT allele (L08 variant)", tickvals = 0:2, gridcolor = LINE, zeroline = FALSE),
         yaxis = list(title = "share of cases", tickformat = ".0%", rangemode = "tozero", gridcolor = LINE, zeroline = FALSE))
f1 <- subplot(p_left, p_right, nrows = 1, margin = 0.08, titleX = TRUE, titleY = TRUE, widths = c(0.6, 0.4)) |>
  base_layout(legend = list(orientation = "h", y = -0.22),
              annotations = list(
                list(text = "A quantitative trait: linear regression", x = 0, y = 1.08, xref = "paper", yref = "paper",
                     xanchor = "left", showarrow = FALSE, font = list(size = 14)),
                list(text = "A disease: logistic regression", x = 0.64, y = 1.08, xref = "paper", yref = "paper",
                     xanchor = "left", showarrow = FALSE, font = list(size = 14))))
save_figure(f1, file.path(OUT, "fig1-one-variant.html"), "One variant, one test")
