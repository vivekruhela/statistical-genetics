#!/usr/bin/env Rscript
# Post 1.2, step 3: the "messy lab". Takes the clean chip genotypes from step 1 and plants the
# problems that real genotyping data have, so that the QC in step 4 has something to find, and so
# that we can score it, because we know exactly what was planted.
#   people:   5 low-quality DNA samples (many failed calls), 3 contaminated samples (DNA of two
#             people mixed), 2 sample-sheet sex errors (data fine, recorded sex wrong)
#   variants: poor probes (many failed calls), probes that miscall heterozygotes as homozygotes,
#             and probes that fail only in the second genotyping batch, which holds the cases
#   all:      0.2% of calls fail at random
# Every "random" choice comes from det_unif() in lib/statgen.R, so the R and Python versions
# write byte-identical files.
#   OUT/chip/raw.{bed,bim,fam}     what the lab hands over (sex as recorded on the sample sheet)
#   OUT/chip/batch_sheet.tsv       which batch each person was genotyped in (the lab knows this)
#   OUT/planted_samples.tsv, OUT/planted_variants.tsv   the answer key
# Usage: Rscript posts/1.2-genotype-qc/03_messy_lab.R data results/post-1.2
# Python twin: 03_messy_lab.py (same files).
suppressPackageStartupMessages(library(data.table))
source("lib/statgen.R")

args <- commandArgs(TRUE)
D <- args[1]; OUT <- args[2]
CH <- file.path(OUT, "chip")
BLOCK <- 20000L
BASE_MISSING <- 0.002          # every call fails with this probability
# planted variant problems, as shares of autosomal variants
POOR_PROBE <- 0.012            # extra failed calls, 3% to 25%
HET_DROPOUT <- 0.004           # heterozygotes called homozygous, 25% to 85% of them
CASE_BATCH <- 0.003            # in batch B only: heterozygotes called A1/A1 (20% to 90%), extra failures

fam <- fread(file.path(CH, "clean.fam"), header = FALSE)
bim <- fread(file.path(CH, "clean.bim"), header = FALSE, colClasses = list(character = 1))
ids <- fam$V2; n <- length(ids); m <- nrow(bim)
samples <- fread(file.path(D, "cohort", "samples.tsv"))[match(ids, sample)]
clinical <- fread(file.path(D, "cohort", "clinical", "clinical.tsv"))[match(ids, sample)]
stopifnot(!anyNA(samples$sample), !anyNA(clinical$disease))

# ---- people ---------------------------------------------------------------------------------
# rank people within each ancestry by a fixed hash, and take problems from the top of each list
u1 <- det_unif(1, seq_len(n))
rank_in <- function(anc) { k <- which(samples$superpopulation == anc); k[order(u1[k])] }
eur <- rank_in("EUR"); afr <- rank_in("AFR")
problem <- rep("none", n); detail <- rep("", n)
extra_missing <- rep(0, n)
low <- c(eur[1:4], afr[1])
problem[low] <- "low_dna"
extra_missing[low] <- 0.025 + 0.075 * det_unif(3, low)
detail[low] <- sprintf("%.1f%% extra failed calls", 100 * extra_missing[low])
contam <- data.table(who = c(eur[5], eur[7], afr[2]), from = c(eur[6], eur[8], afr[3]),
                     fraction = c(0.15, 0.08, 0.15))
problem[contam$who] <- "contaminated"
extra_missing[contam$who] <- 0.005
detail[contam$who] <- sprintf("%.0f%% DNA of %s", 100 * contam$fraction, ids[contam$from])
sheet_error <- c(eur[9], afr[4])
problem[sheet_error] <- "sex_sheet_error"
detail[sheet_error] <- "sex recorded the wrong way round"
recorded_sex <- fam$V5
recorded_sex[sheet_error] <- 3L - recorded_sex[sheet_error]
# the cases came from a clinic and were genotyped later, in a batch of their own
batch <- ifelse(clinical$disease == 1, "B", "A")
inB <- as.numeric(batch == "B")

# ---- variants -------------------------------------------------------------------------------
auto <- !(bim$V1 %in% c("X", "23"))
uv <- det_unif(5, seq_len(m)); uv2 <- det_unif(6, seq_len(m)); uv3 <- det_unif(7, seq_len(m))
vprob <- ifelse(!auto, "none",
         ifelse(uv < POOR_PROBE, "poor_probe",
         ifelse(uv < POOR_PROBE + HET_DROPOUT, "het_dropout",
         ifelse(uv < POOR_PROBE + HET_DROPOUT + CASE_BATCH, "case_batch", "none"))))
poor_extra <- ifelse(vprob == "poor_probe", 0.03 + 0.22 * uv2, 0)
drop_p <- ifelse(vprob == "het_dropout", 0.25 + 0.6 * uv2, 0)
drop_to <- ifelse(uv3 < 0.5, 0L, 2L)
batch_p <- ifelse(vprob == "case_batch", 0.2 + 0.7 * uv2, 0)
batch_extra <- ifelse(vprob == "case_batch", 0.01 + 0.08 * uv2, 0)
severity <- ifelse(vprob == "poor_probe", poor_extra, ifelse(vprob == "het_dropout", drop_p, batch_p))

# ---- the genotypes, block by block ------------------------------------------------------------
con <- bed_open(file.path(CH, "raw"))
q_contam <- pmin(1, 3 * contam$fraction)      # chance a call flips to heterozygous where the two people differ
n_changed <- 0; n_missing <- 0
for (from in seq(1L, m, by = BLOCK)) {
  to <- min(m, from + BLOCK - 1L); v <- from:to
  g <- read_bed(file.path(CH, "clean"), from, to)
  K <- outer((v - 1) * n, seq_len(n), "+")    # one number per call: (variant - 1) * n + person
  ue <- matrix(det_unif(8, K), length(v)); ue2 <- matrix(det_unif(9, K), length(v))
  g0 <- g
  for (i in seq_len(nrow(contam))) {           # contamination: homozygous calls pulled to heterozygous
    j <- contam$who[i]; own <- g0[, j]; other <- g0[, contam$from[i]]
    flip <- own != 1L & other != own & det_unif(10, K[, j]) < q_contam[i]
    g[flip, j] <- 1L
  }
  r <- which(drop_p[v] > 0)                    # heterozygotes miscalled as homozygotes
  if (length(r)) {
    hit <- g[r, , drop = FALSE] == 1L & ue2[r, , drop = FALSE] < drop_p[v][r]
    g[r, ][hit] <- matrix(drop_to[v][r], length(r), n)[hit]
  }
  r <- which(batch_p[v] > 0)                   # batch B only: heterozygotes called A1/A1
  if (length(r)) {
    hit <- g[r, , drop = FALSE] == 1L & ue2[r, , drop = FALSE] < batch_p[v][r] &
           matrix(inB == 1, length(r), n, byrow = TRUE)
    g[r, ][hit] <- 2L
  }
  miss <- outer(poor_extra[v], BASE_MISSING + extra_missing, "+") + outer(batch_extra[v], inB)
  g[ue < miss] <- NA
  n_changed <- n_changed + sum(g != g0, na.rm = TRUE); n_missing <- n_missing + sum(is.na(g))
  write_bed(g, con)
}
close(con)
invisible(file.copy(file.path(CH, "clean.bim"), file.path(CH, "raw.bim"), overwrite = TRUE))
raw_fam <- copy(fam)[, V5 := recorded_sex][, V6 := -9L]
fwrite(raw_fam, file.path(CH, "raw.fam"), sep = " ", col.names = FALSE)
write_tsv(data.table(sample = ids, batch = batch), file.path(CH, "batch_sheet.tsv"))

ps <- data.table(sample = ids, superpopulation = samples$superpopulation,
                 true_sex = ifelse(fam$V5 == 1, "male", "female"),
                 recorded_sex = ifelse(recorded_sex == 1, "male", "female"),
                 disease = clinical$disease, batch = batch, problem = problem, detail = detail)
write_tsv(ps, file.path(OUT, "planted_samples.tsv"))
pv <- data.table(id = bim$V2, chr = bim$V1, problem = vprob, severity = round(severity, 6))[problem != "none"]
write_tsv(pv, file.path(OUT, "planted_variants.tsv"))
cat(sprintf("messy lab: %d people, %d variants; %s calls changed, %s failed (%.2f%%)\n", n, m,
            format(n_changed, big.mark = ","), format(n_missing, big.mark = ","), 100 * n_missing / (n * m)))
cat("planted people:", paste(names(table(problem[problem != "none"])), table(problem[problem != "none"]), collapse = ", "), "\n")
cat("planted variants:", paste(names(table(pv$problem)), table(pv$problem), collapse = ", "), "\n")
cat(sprintf("batch B (the cases): %d people; batch A: %d\n", sum(batch == "B"), sum(batch == "A")))
