#!/usr/bin/env python
"""Post 2.1, step 1: one variant, one test, by hand.

Before scanning the genome, test a single variant the long way and read off everything the scan
will later report for millions of them.
  - the people: everyone post 1.3 kept, with sex, age and the first 10 PCs from post 1.3
  - the quantitative trait at the strong planted locus (L05, scenario gwas_only), by linear
    regression: trait_q ~ ALT dosage + sex + age (+ PC1-10)
  - the disease at the planted disease locus (L08, scenario binary), by logistic regression:
    disease ~ ALT dosage + sex + age (+ PC1-10)
Each model is fitted with and without the PCs. We cheat once here and take the two variants from
the answer key; step 3 checks whether the scan finds them without help.
Outputs
  OUT/people.tsv           the people and covariates every later step uses
  OUT/one_variant.tsv      beta, standard error, test statistic, p for each variant and model
  OUT/genotype_means.tsv   people, mean trait and share of cases by genotype (0, 1, 2 ALT alleles)
  OUT/fig1-one-variant.html
Usage: python posts/2.1-first-gwas/01_one_variant.py data results/post-2.1 results/post-1.3
R twin: 01_one_variant.R (same tables). The fits are written out with NumPy so that every step is
visible: least squares for the trait, Newton's method (what R's glm() does) for the disease.
"""
import json
import math
import os
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy import stats

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
PCS = sys.argv[3] if len(sys.argv) > 3 else "results/post-1.3"
N_PCS = 10
os.makedirs(OUT, exist_ok=True)

# ---- the people -------------------------------------------------------------------------------------
clin = pd.read_csv(f"{D}/cohort/clinical/clinical.tsv", sep="\t", dtype={"sample": str})
pcs = pd.read_csv(f"{PCS}/pcs.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
kf = f"{PCS}/keep_unrelated.txt"
keep = set(open(kf).read().split()) if os.path.exists(kf) else set(pcs.index)
pc_cols = [f"PC{j}" for j in range(1, N_PCS + 1)]
clin = clin[clin["sample"].isin(keep) & clin["sample"].isin(pcs.index)]
people = pd.DataFrame({"sample": clin["sample"].to_numpy(), "population": clin.population.to_numpy(),
                       "male": (clin.sex == "male").astype(int).to_numpy(), "age": clin.age.to_numpy(),
                       "trait_q": clin.trait_q.to_numpy(), "disease": clin.disease.to_numpy()})
for c in pc_cols:
    people[c] = pcs.loc[people["sample"], c].to_numpy()
sg.write_tsv(people, f"{OUT}/people.tsv")
n = len(people)
print(f"{n} people, {people.disease.sum()} cases of the disease")

# ---- the two variants, from the answer key ------------------------------------------------------------
truth = pd.read_csv(f"{D}/truth/truth.tsv", sep="\t")
with open(f"{D}/truth/model.json") as fh:
    model = json.load(fh)


def strongest(sc, ep):
    t = truth[(truth.scenario == sc) & (truth.endpoint == ep)]
    t = t.groupby(["locus", "variant_id"], sort=False, as_index=False).endpoint_effect.sum()
    return t.iloc[int(np.argmax(np.abs(t.endpoint_effect.to_numpy())))]


TESTS = [("trait_q", strongest("gwas_only", "trait_q"), False),
         ("disease", strongest("binary", "disease_liability"), True)]
COVARS = {"age_sex": ["male", "age"], "age_sex_pcs": ["male", "age"] + pc_cols}


def dosage(locus, vid):
    """ALT allele dosage of one variant, in the order of people; missing calls get the mean."""
    info, g, ids = sg.read_traw(f"{D}/cohort/genotypes/loci/{locus}.traw")
    row = g[int(np.where(info["id"].to_numpy() == vid)[0][0])]
    pos = {s: i for i, s in enumerate(ids)}
    g = row[[pos[s] for s in people["sample"]]].astype(float)
    g[np.isnan(g)] = np.nanmean(g)      # a missing call gets the average dosage, as plink2 does
    return g


def fit_one(y, g, cv, binary):
    X = np.column_stack([np.ones(n), g, people[cv].to_numpy(float)])
    if not binary:
        # least squares: beta = (X'X)^-1 X'y, and its standard error from the residual variance
        xtx_inv = np.linalg.inv(X.T @ X)
        b = xtx_inv @ X.T @ y
        df = n - X.shape[1]
        s2 = np.sum((y - X @ b) ** 2) / df
        beta, se = b[1], math.sqrt(s2 * xtx_inv[1, 1])
        stat = beta / se
        mlp = -(stats.t.logsf(abs(stat), df) + math.log(2)) / math.log(10)
    else:
        # logistic regression by Newton's method: repeat b <- b + (X'WX)^-1 X'(y - mu) until it stops moving
        b = np.zeros(X.shape[1])
        for _ in range(100):
            mu = 1 / (1 + np.exp(-(X @ b)))
            w = mu * (1 - mu)
            step = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (y - mu))
            b += step
            if np.max(np.abs(step)) < 1e-12:
                break
        mu = 1 / (1 + np.exp(-(X @ b)))
        info = np.linalg.inv(X.T @ (X * (mu * (1 - mu))[:, None]))
        beta, se = b[1], math.sqrt(info[1, 1])
        stat, df = beta / se, np.nan
        mlp = -(stats.norm.logsf(abs(stat)) + math.log(2)) / math.log(10)
    return {"beta": beta, "se": se, "stat": stat, "df": df, "p": 10 ** -mlp, "mlog10p": mlp}


rows, means, geno = [], [], {}
for trait, v, binary in TESTS:
    g = dosage(v.locus, v.variant_id)
    y = people[trait].to_numpy(float)
    geno[trait] = g
    for cv, cols in COVARS.items():
        r = fit_one(y, g, cols, binary)
        rows.append({"trait": trait, "locus": v.locus, "variant_id": v.variant_id, "covariates": cv, "n": n,
                     "alt_freq": g.mean() / 2, **r, "odds_ratio": math.exp(r["beta"]) if binary else np.nan,
                     # trait_q = 50 + 10 x the latent trait; the disease is on the liability scale, not an odds ratio
                     "true_beta": model["trait_q"]["scale"] * v.endpoint_effect if not binary else np.nan})
    gr = np.round(g)
    for k in range(3):
        means.append({"trait": trait, "locus": v.locus, "variant_id": v.variant_id, "genotype": k,
                      "people": int((gr == k).sum()), "mean": y[gr == k].mean() if (gr == k).any() else np.nan})
one = pd.DataFrame(rows)
gm = pd.DataFrame(means)
sg.write_tsv(one, f"{OUT}/one_variant.tsv")
sg.write_tsv(gm, f"{OUT}/genotype_means.tsv")
print(one[["trait", "locus", "covariates", "beta", "se", "stat", "p", "odds_ratio", "true_beta"]].to_string(index=False))
print(gm.to_string(index=False))

# ---- figure 1: the trait by genotype at L05, and the share of cases by genotype at L08 ---------------------
q = one[(one.trait == "trait_q") & (one.covariates == "age_sex_pcs")].iloc[0]
gq, yq = geno["trait_q"], people.trait_q.to_numpy(float)
jit = (sg.det_unif(501, np.arange(1, n + 1)) - 0.5) * 0.5        # the same jitter in R and Python
mq, md = gm[gm.trait == "trait_q"], gm[gm.trait == "disease"]
line_x = np.array([-0.3, 2.3])
line_y = yq.mean() + q.beta * (line_x - gq.mean())
f1 = make_subplots(rows=1, cols=2, column_widths=[0.6, 0.4], horizontal_spacing=0.1,
                   subplot_titles=("A quantitative trait: linear regression", "A disease: logistic regression"))
f1.add_trace(go.Scatter(x=gq + jit, y=yq, mode="markers", name="one person",
                        marker=dict(color=COLORS["blue"], size=5, opacity=0.45),
                        hovertemplate="%{y:.1f}<extra></extra>"), 1, 1)
f1.add_trace(go.Scatter(x=mq.genotype, y=mq["mean"], mode="markers", name="average of each genotype",
                        marker=dict(color=COLORS["orange"], size=12, symbol="diamond"),
                        text=[f"{k} people" for k in mq.people],
                        hovertemplate="%{x} copies: average %{y:.1f} (%{text})<extra></extra>"), 1, 1)
f1.add_trace(go.Scatter(x=line_x, y=line_y, mode="lines", name="fitted slope (beta)", hoverinfo="skip",
                        line=dict(color=INK2, dash="dash", width=1.5)), 1, 1)
f1.add_trace(go.Bar(x=md.genotype, y=md["mean"], name="share of cases", marker=dict(color=COLORS["aqua"]),
                    text=[f"{k} people" for k in md.people], textposition="none",
                    hovertemplate="%{x} copies: %{y:.0%} cases (%{text})<extra></extra>"), 1, 2)
f1.update_layout(**base_layout(legend=dict(orientation="h", y=-0.22)))
f1.update_xaxes(tickvals=[0, 1, 2], gridcolor=LINE, zeroline=False)
f1.update_yaxes(gridcolor=LINE, zeroline=False)
f1.update_xaxes(title_text="copies of the ALT allele (L05 variant)", row=1, col=1)
f1.update_xaxes(title_text="copies of the ALT allele (L08 variant)", row=1, col=2)
f1.update_yaxes(title_text="trait", row=1, col=1)
f1.update_yaxes(title_text="share of cases", tickformat=".0%", rangemode="tozero", row=1, col=2)
save_figure(f1, f"{OUT}/fig1-one-variant.html")
