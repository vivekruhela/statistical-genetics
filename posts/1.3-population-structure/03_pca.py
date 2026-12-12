#!/usr/bin/env python
"""Post 1.3, step 3: ancestry. How far apart are the populations, and where does each person sit?

  Fst [Hudson 1992, as in Bhatia 2013]: for each pair of populations, how much of the allele
    frequency variation lies between them rather than within them (ratio of averages over the
    pruned variants, unrelated people only).
  PCA [Patterson 2006; Price 2006]: on genotypes standardised by the unrelated people's allele
    frequencies, from the people x people matrix K = Z'Z / m, built block by block. The dropped
    relatives do not shape the axes; they are projected onto them afterwards, (Z_rel' Z / m) U / lambda.
    The same again with Europeans only, to see the finer structure that the Yoruba-European axis hides.
Scores are the unit eigenvectors U (each PC has length 1 over the unrelated people), with the
sign chosen so that the largest score is positive.
Outputs
  OUT/fst.tsv           Hudson Fst for each pair of populations
  OUT/pcs.tsv           PC1..PC10 for every person (set: unrelated or projected)
  OUT/pca_eigen.tsv     eigenvalue and share of variance for PC1..PC10
  OUT/pcs_eur.tsv, OUT/pca_eur_eigen.tsv   the same with Europeans only (PC1..PC5)
  OUT/fig1-pca.html
Usage: python posts/1.3-population-structure/03_pca.py data results/post-1.3
R twin: 03_pca.R (same tables).
"""
import sys
from itertools import combinations

import numpy as np
import pandas as pd
import plotly.graph_objects as go

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
BLOCK = 20000
K_ALL, K_EUR = 10, 5
POPS = ["CEU", "GBR", "FIN", "TSI", "YRI"]
POP_COLOR = {"CEU": COLORS["blue"], "GBR": COLORS["aqua"], "FIN": COLORS["magenta"],
             "TSI": COLORS["yellow"], "YRI": COLORS["orange"]}
POP_NAME = {"CEU": "Utah, northern/western European ancestry", "GBR": "British", "FIN": "Finnish",
            "TSI": "Tuscan", "YRI": "Yoruba"}

fam = pd.read_csv(f"{OUT}/pruned.fam", sep=r"\s+", header=None, dtype=str)
ids = fam[1].tolist()
n = len(ids)
info = pd.read_csv(f"{D}/cohort/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[ids]
pop = info.population.to_numpy()
keep = set(open(f"{OUT}/keep_unrelated.txt").read().split())
train = np.array([x in keep for x in ids])
with open(f"{OUT}/pruned.bim") as fh:
    m = sum(1 for _ in fh)


def blocks():
    for i in range(0, m, BLOCK):
        yield sg.read_bed(f"{OUT}/pruned", start=i, stop=min(m, i + BLOCK), n=n)


# ---- Fst between populations (unrelated people) ---------------------------------------------
num = {pq: 0.0 for pq in combinations(POPS, 2)}
den = dict(num)
for g in blocks():
    g = g[:, train]
    tp = pop[train]
    p, c = {}, {}
    for q in POPS:
        gq = g[:, tp == q]
        c[q] = 2 * (~np.isnan(gq)).sum(1)                   # allele count observed
        p[q] = np.nansum(gq, 1) / c[q]
    for a, b in num:
        ok = (c[a] > 1) & (c[b] > 1)
        pa, pb = p[a][ok], p[b][ok]
        num[(a, b)] += np.sum((pa - pb) ** 2 - pa * (1 - pa) / (c[a][ok] - 1) - pb * (1 - pb) / (c[b][ok] - 1))
        den[(a, b)] += np.sum(pa * (1 - pb) + pb * (1 - pa))
fst = pd.DataFrame([{"pop1": a, "pop2": b, "fst": num[(a, b)] / den[(a, b)]} for a, b in num])
sg.write_tsv(fst, f"{OUT}/fst.tsv")
print(fst.to_string(index=False))


# ---- PCA ------------------------------------------------------------------------------------
def pca(fit, project, k):
    """PCA fitted on people `fit` (boolean mask); people `project` are projected onto it."""
    nf, npj = int(fit.sum()), int(project.sum())
    K = np.zeros((nf, nf))
    P = np.zeros((npj, nf))
    mm = 0
    for g in blocks():
        gf = g[:, fit]
        p = np.nanmean(gf, 1) / 2
        ok = (p > 0) & (p < 1)
        mu, sd = 2 * p[ok, None], np.sqrt(2 * p[ok, None] * (1 - p[ok, None]))
        zf = (gf[ok] - mu) / sd
        zf[np.isnan(zf)] = 0
        K += zf.T @ zf
        if npj:
            zp = (g[ok][:, project] - mu) / sd
            zp[np.isnan(zp)] = 0
            P += zp.T @ zf
        mm += int(ok.sum())
    K /= mm
    P /= mm
    lam, U = np.linalg.eigh(K)
    lam, U = lam[::-1][:k], U[:, ::-1][:, :k]
    for j in range(k):
        if U[np.argmax(np.abs(U[:, j])), j] < 0:
            U[:, j] = -U[:, j]
    eig = pd.DataFrame({"pc": [f"PC{j + 1}" for j in range(k)], "eigenvalue": lam,
                        "variance_share": lam / np.trace(K)})
    return U, P @ U / lam, eig, mm


def score_table(U, proj, fit, project, k):
    cols = [f"PC{j + 1}" for j in range(k)]
    out = pd.concat([pd.DataFrame(U, columns=cols).assign(sample=np.array(ids)[fit], set="unrelated"),
                     pd.DataFrame(proj, columns=cols).assign(sample=np.array(ids)[project], set="projected")])
    out = out.assign(population=out["sample"].map(info.population), superpopulation=out["sample"].map(info.superpopulation))
    order = {x: i for i, x in enumerate(ids)}
    out = out.sort_values("sample", key=lambda s: s.map(order), kind="stable")
    return out[["sample", "population", "superpopulation", "set"] + cols]


U, proj, eig, mm = pca(train, ~train, K_ALL)
pcs = score_table(U, proj, train, ~train, K_ALL)
sg.write_tsv(pcs, f"{OUT}/pcs.tsv")
sg.write_tsv(eig, f"{OUT}/pca_eigen.tsv")
print(f"PCA on {train.sum()} unrelated people and {mm} variants; {(~train).sum()} projected")
print(eig.to_string(index=False))

eur = pop != "YRI"
Ue, proje, eige, mme = pca(train & eur, ~train & eur, K_EUR)
pcs_eur = score_table(Ue, proje, train & eur, ~train & eur, K_EUR)
sg.write_tsv(pcs_eur, f"{OUT}/pcs_eur.tsv")
sg.write_tsv(eige, f"{OUT}/pca_eur_eigen.tsv")
print(eige.to_string(index=False))

# ---- figure 1: everyone, and Europeans only --------------------------------------------------
f1 = go.Figure()
for panel, tab, ev, xa, ya in [(0, pcs, eig, "x", "y"), (1, pcs_eur, eige, "x2", "y2")]:
    for q in POPS:
        for st, sym in [("unrelated", "circle"), ("projected", "diamond-open")]:
            t = tab[(tab.population == q) & (tab.set == st)]
            if not len(t):
                continue
            f1.add_trace(go.Scatter(
                x=t.PC1, y=t.PC2, mode="markers", xaxis=xa, yaxis=ya, legendgroup=q,
                name=POP_NAME[q] + (" (relative, projected)" if st == "projected" else ""),
                showlegend=panel == 0 and (st == "unrelated" or not len(tab[(tab.population == q) & (tab.set == "unrelated")])),
                marker=dict(color=POP_COLOR[q], size=7 if st == "unrelated" else 10, symbol=sym,
                            line=dict(width=1.5 if st == "projected" else 0, color=POP_COLOR[q]), opacity=0.8),
                text=t["sample"] + " (" + q + (", projected" if st == "projected" else "") + ")",
                hovertemplate="%{text}<br>PC1 %{x:.3f}, PC2 %{y:.3f}<extra></extra>"))
share = lambda e, j: f"PC{j} ({100 * e.variance_share.iloc[j - 1]:.1f}% of variance)"  # noqa: E731
f1.update_layout(**base_layout(
    legend=dict(orientation="h", y=-0.2),
    xaxis=dict(domain=[0, 0.46], title=share(eig, 1), gridcolor=LINE, zeroline=False),
    yaxis=dict(title=share(eig, 2), gridcolor=LINE, zeroline=False),
    xaxis2=dict(domain=[0.56, 1], title=share(eige, 1), gridcolor=LINE, zeroline=False, anchor="y2"),
    yaxis2=dict(title=share(eige, 2), gridcolor=LINE, zeroline=False, anchor="x2"),
    annotations=[dict(text="Everyone", x=0, y=1.08, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14)),
                 dict(text="Europeans only", x=0.56, y=1.08, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14, color=INK2))]))
save_figure(f1, f"{OUT}/fig1-pca.html")
