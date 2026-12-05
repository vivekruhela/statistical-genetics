#!/usr/bin/env python
"""Post 1.2, step 5: why it matters. The same case-control association scan (disease against every
autosomal chip variant, logistic regression with sex and ancestry as covariates, by plink2), on
the messy chip as it came from the lab and again after the QC of step 4.
  OUT/gwas_summary.tsv   per scan: people, variants, genomic inflation, hits and planted hits
  OUT/gwas_hits.tsv      every variant with p < 1e-5 in either scan
  OUT/fig5-gwas.html     the two Manhattan plots
Needs plink2 on the PATH.
Usage: python posts/1.2-genotype-qc/05_payoff.py data results/post-1.2
R twin: 05_payoff.R (same tables).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.stats import chi2

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
CH, Q = f"{OUT}/chip", f"{OUT}/qc"
GWS, SUGGESTIVE = 5e-8, 1e-5

clin = pd.read_csv(f"{D}/cohort/clinical/clinical.tsv", sep="\t")
ph = pd.DataFrame({"#FID": 0, "IID": clin["sample"], "disease": clin.disease + 1,
                   "afr": (clin.superpopulation == "AFR").astype(int)})
ph.to_csv(f"{Q}/pheno.txt", sep="\t", index=False)
qcv = pd.read_csv(f"{OUT}/qc_variants.tsv.gz", sep="\t").set_index("id")


def scan(tag, extra):
    subprocess.run(["plink2", "--silent", "--bfile", f"{CH}/raw", "--autosome", *extra,
                    "--pheno", f"{Q}/pheno.txt", "--pheno-name", "disease", "--covar", f"{Q}/pheno.txt",
                    "--covar-name", "afr", "--glm", "hide-covar", "firth-fallback", "sex", "--out", f"{Q}/{tag}"], check=True)
    f = f"{Q}/{tag}.disease.glm.logistic.hybrid"
    r = pd.read_csv(f, sep="\t")
    r = r[r.P.notna()].rename(columns={"ID": "id", "#CHROM": "chr", "POS": "pos", "OBS_CT": "n", "P": "p"})[["id", "chr", "pos", "n", "p"]]
    for x in [f, f"{Q}/{tag}.log"]:
        os.remove(x)
    r["planted"] = r.id.map(qcv.planted).to_numpy()
    return r.reset_index(drop=True)


before = scan("gwas_before", [])
after = scan("gwas_after", ["--keep", f"{Q}/keep_people.txt", "--extract", f"{Q}/keep_variants.txt"])


def summ(r, label, people):
    return {"scan": label, "people": people, "variants": len(r),
            "lambda": round(float(np.median(chi2.isf(r.p, 1)) / chi2.ppf(0.5, 1)), 4),
            "hits_gws": int((r.p < GWS).sum()), "hits_suggestive": int((r.p < SUGGESTIVE).sum()),
            "planted_suggestive": int(((r.p < SUGGESTIVE) & (r.planted != "none")).sum())}


n_before = sum(1 for _ in open(f"{CH}/raw.fam"))
n_after = sum(1 for _ in open(f"{Q}/keep_people.txt"))
summary = pd.DataFrame([summ(before, "before QC", n_before), summ(after, "after QC", n_after)])
sg.write_tsv(summary, f"{OUT}/gwas_summary.tsv")
hits = before[["id", "chr", "pos", "p", "planted"]].rename(columns={"p": "p_before"}).merge(
    after[["id", "p"]].rename(columns={"p": "p_after"}), on="id", how="left")
hits = hits[(hits.p_before < SUGGESTIVE) | (hits.p_after < SUGGESTIVE)].copy()
hits["p_before"] = [float(f"{v:.6g}") for v in hits.p_before]
hits["p_after"] = [float(f"{v:.6g}") if not np.isnan(v) else np.nan for v in hits.p_after]
hits = hits[["id", "chr", "pos", "p_before", "planted", "p_after"]]
hits["removed_at"] = pd.array(hits.id.map(qcv.removed_at), dtype="Int64")
hits = hits.sort_values("p_before", kind="stable")
sg.write_tsv(hits, f"{OUT}/gwas_hits.tsv")
print(summary.to_string(index=False))
print(hits.to_string(index=False))

# ---- figure 5: Manhattan plots (every point with p < 0.01, every 50th of the rest) --------------
chr_n = lambda x: x.astype(str).str.replace("chr", "").astype(int)                    # noqa: E731
before["c"] = chr_n(before.chr)
lens = before.groupby("c").pos.max().sort_index()
offset = pd.Series(np.concatenate([[0], np.cumsum(lens.to_numpy(float))[:-1]]), index=lens.index)


def place(r):
    r = r.copy()
    r["c"] = chr_n(r.chr)
    r = r.sort_values(["c", "pos"], kind="stable").reset_index(drop=True)
    r["x"] = r.pos + r.c.map(offset)
    return r[(r.p < 0.01) | ((np.arange(len(r)) + 1) % 50 == 0)]


f5 = go.Figure()
for i, r in enumerate([place(before), place(after)], start=1):
    ya = "y" if i == 1 else "y2"
    for planted in [False, True]:
        k = r[(r.planted != "none") == planted]
        col = COLORS["orange"] if planted else np.where(k.c % 2 == 1, "rgba(42,120,214,0.6)", "rgba(16,66,129,0.6)")
        f5.add_trace(go.Scatter(x=k.x, y=-np.log10(k.p), mode="markers", xaxis="x", yaxis=ya, showlegend=i == 1,
                                name="planted bad probe" if planted else "variant", legendgroup="p" if planted else "v",
                                marker=dict(color=col, size=7 if planted else 4), text=k.id + "<br>" + k.planted,
                                hovertemplate="%{text}<br>-log10 p %{y:.1f}<extra></extra>"))
mid = (offset + lens / 2).to_numpy()
hl = lambda ya, y, dash: dict(type="line", xref="paper", yref=ya, x0=0, x1=1, y0=y, y1=y, line=dict(color=INK2, dash=dash))  # noqa: E731
top = float(-np.log10(np.concatenate([before.p, after.p]).min()) * 1.08)
f5.update_layout(**base_layout(legend=dict(orientation="h", y=-0.12),
    xaxis=dict(anchor="y2", tickvals=mid, ticktext=[str(c) for c in lens.index], title="chromosome", showgrid=False, zeroline=False),
    yaxis=dict(domain=[0.55, 1], title="-log10 p", range=[0, top], gridcolor=LINE),
    yaxis2=dict(domain=[0, 0.45], title="-log10 p", range=[0, top], gridcolor=LINE),
    shapes=[hl("y", -np.log10(GWS), "dash"), hl("y", -np.log10(SUGGESTIVE), "dot"),
            hl("y2", -np.log10(GWS), "dash"), hl("y2", -np.log10(SUGGESTIVE), "dot")],
    annotations=[dict(text="As it came from the lab", x=0, y=1.04, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14)),
                 dict(text="After QC", x=0, y=0.49, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14))]))
save_figure(f5, f"{OUT}/fig5-gwas.html")
