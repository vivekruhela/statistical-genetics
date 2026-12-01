#!/usr/bin/env python
"""Post 1.2, step 3: the "messy lab". Takes the clean chip genotypes from step 1 and plants the
problems that real genotyping data have, so that the QC in step 4 has something to find, and so
that we can score it, because we know exactly what was planted.
  people:   5 low-quality DNA samples (many failed calls), 3 contaminated samples (DNA of two
            people mixed), 2 sample-sheet sex errors (data fine, recorded sex wrong)
  variants: poor probes (many failed calls), probes that miscall heterozygotes as homozygotes,
            and probes that fail only in the second genotyping batch, which holds the cases
  all:      0.2% of calls fail at random
Every "random" choice comes from det_unif() in lib/statgen.py, so the R and Python versions
write byte-identical files.
  OUT/chip/raw.{bed,bim,fam}     what the lab hands over (sex as recorded on the sample sheet)
  OUT/chip/batch_sheet.tsv       which batch each person was genotyped in (the lab knows this)
  OUT/planted_samples.tsv, OUT/planted_variants.tsv   the answer key
Usage: python posts/1.2-genotype-qc/03_messy_lab.py data results/post-1.2
R twin: 03_messy_lab.R (same files).
"""
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402

D, OUT = sys.argv[1:3]
CH = f"{OUT}/chip"
BLOCK = 20000
BASE_MISSING = 0.002          # every call fails with this probability
POOR_PROBE = 0.012            # extra failed calls, 3% to 25%
HET_DROPOUT = 0.004           # heterozygotes called homozygous, 25% to 85% of them
CASE_BATCH = 0.003            # in batch B only: heterozygotes called A1/A1 (20% to 90%), extra failures

fam = pd.read_csv(f"{CH}/clean.fam", sep=r"\s+", header=None)
bim = pd.read_csv(f"{CH}/clean.bim", sep="\t", header=None, dtype={0: str})
ids = fam[1].tolist()
n, m = len(ids), len(bim)
samples = pd.read_csv(f"{D}/cohort/samples.tsv", sep="\t").set_index("sample").loc[ids].reset_index()
clinical = pd.read_csv(f"{D}/cohort/clinical/clinical.tsv", sep="\t").set_index("sample").loc[ids].reset_index()

# ---- people ---------------------------------------------------------------------------------
u1 = sg.det_unif(1, np.arange(1, n + 1))


def rank_in(anc):
    k = np.flatnonzero(samples.superpopulation.to_numpy() == anc)
    return k[np.argsort(u1[k], kind="stable")]


eur, afr = rank_in("EUR"), rank_in("AFR")
problem = np.array(["none"] * n, dtype=object)
detail = np.array([""] * n, dtype=object)
extra_missing = np.zeros(n)
low = np.array([eur[0], eur[1], eur[2], eur[3], afr[0]])
problem[low] = "low_dna"
extra_missing[low] = 0.025 + 0.075 * sg.det_unif(3, low + 1)
detail[low] = [f"{100 * x:.1f}% extra failed calls" for x in extra_missing[low]]
contam = pd.DataFrame({"who": [eur[4], eur[6], afr[1]], "frm": [eur[5], eur[7], afr[2]],
                       "fraction": [0.15, 0.08, 0.15]})
problem[contam.who] = "contaminated"
extra_missing[contam.who] = 0.005
detail[contam.who] = [f"{100 * f:.0f}% DNA of {ids[c]}" for f, c in zip(contam.fraction, contam.frm)]
sheet_error = np.array([eur[8], afr[3]])
problem[sheet_error] = "sex_sheet_error"
detail[sheet_error] = "sex recorded the wrong way round"
recorded_sex = fam[4].to_numpy().copy()
recorded_sex[sheet_error] = 3 - recorded_sex[sheet_error]
# the cases came from a clinic and were genotyped later, in a batch of their own
batch = np.where(clinical.disease.to_numpy() == 1, "B", "A")
inB = (batch == "B").astype(float)

# ---- variants -------------------------------------------------------------------------------
auto = ~bim[0].isin(["X", "23"]).to_numpy()
vi = np.arange(1, m + 1)
uv, uv2, uv3 = sg.det_unif(5, vi), sg.det_unif(6, vi), sg.det_unif(7, vi)
vprob = np.where(~auto, "none",
        np.where(uv < POOR_PROBE, "poor_probe",
        np.where(uv < POOR_PROBE + HET_DROPOUT, "het_dropout",
        np.where(uv < POOR_PROBE + HET_DROPOUT + CASE_BATCH, "case_batch", "none"))))
poor_extra = np.where(vprob == "poor_probe", 0.03 + 0.22 * uv2, 0)
drop_p = np.where(vprob == "het_dropout", 0.25 + 0.6 * uv2, 0)
drop_to = np.where(uv3 < 0.5, 0.0, 2.0)
batch_p = np.where(vprob == "case_batch", 0.2 + 0.7 * uv2, 0)
batch_extra = np.where(vprob == "case_batch", 0.01 + 0.08 * uv2, 0)
severity = np.where(vprob == "poor_probe", poor_extra, np.where(vprob == "het_dropout", drop_p, batch_p))

# ---- the genotypes, block by block ------------------------------------------------------------
fh = sg.bed_open(f"{CH}/raw")
q_contam = np.minimum(1, 3 * contam.fraction.to_numpy())
n_changed = n_missing = 0
for start in range(0, m, BLOCK):
    stop = min(m, start + BLOCK)
    v = np.arange(start, stop)                              # 0-based; the hash uses 1-based numbers
    g = sg.read_bed(f"{CH}/clean", start, stop, n=n)
    K = (v[:, None] * n) + np.arange(1, n + 1)[None, :]      # (variant - 1) * n + person
    ue, ue2 = sg.det_unif(8, K), sg.det_unif(9, K)
    g0 = g.copy()
    for i, (j, c) in enumerate(zip(contam.who, contam.frm)):
        own, other = g0[:, j], g0[:, c]
        flip = (own != 1) & (other != own) & (sg.det_unif(10, K[:, j]) < q_contam[i])
        g[flip, j] = 1
    r = np.flatnonzero(drop_p[v] > 0)
    if len(r):
        sub = g[r]
        hit = (sub == 1) & (ue2[r] < drop_p[v][r][:, None])
        sub[hit] = np.broadcast_to(drop_to[v][r][:, None], sub.shape)[hit]
        g[r] = sub
    r = np.flatnonzero(batch_p[v] > 0)
    if len(r):
        sub = g[r]
        hit = (sub == 1) & (ue2[r] < batch_p[v][r][:, None]) & (inB[None, :] == 1)
        sub[hit] = 2
        g[r] = sub
    miss = (poor_extra[v][:, None] + (BASE_MISSING + extra_missing)[None, :]) + batch_extra[v][:, None] * inB[None, :]
    g[ue < miss] = np.nan
    both = ~np.isnan(g)
    n_changed += int((g[both] != g0[both]).sum())
    n_missing += int((~both).sum())
    sg.write_bed(g, fh)
fh.close()
shutil.copyfile(f"{CH}/clean.bim", f"{CH}/raw.bim")
raw_fam = fam.copy()
raw_fam[4] = recorded_sex
raw_fam[5] = -9
raw_fam.to_csv(f"{CH}/raw.fam", sep=" ", header=False, index=False)
sg.write_tsv(pd.DataFrame({"sample": ids, "batch": batch}), f"{CH}/batch_sheet.tsv")

ps = pd.DataFrame({"sample": ids, "superpopulation": samples.superpopulation,
                   "true_sex": np.where(fam[4] == 1, "male", "female"),
                   "recorded_sex": np.where(recorded_sex == 1, "male", "female"),
                   "disease": clinical.disease, "batch": batch, "problem": problem, "detail": detail})
sg.write_tsv(ps, f"{OUT}/planted_samples.tsv")
pv = pd.DataFrame({"id": bim[1], "chr": bim[0], "problem": vprob, "severity": np.round(severity, 6)})
pv = pv[pv.problem != "none"]
sg.write_tsv(pv, f"{OUT}/planted_variants.tsv")
print(f"messy lab: {n} people, {m} variants; {n_changed:,} calls changed, {n_missing:,} failed "
      f"({100 * n_missing / (n * m):.2f}%)")
pp = pd.Series(problem[problem != "none"]).value_counts().sort_index()
print("planted people:", ", ".join(f"{k} {v}" for k, v in pp.items()))
print("planted variants:", ", ".join(f"{k} {v}" for k, v in pv.problem.value_counts().sort_index().items()))
print(f"batch B (the cases): {(batch == 'B').sum()} people; batch A: {(batch == 'A').sum()}")
