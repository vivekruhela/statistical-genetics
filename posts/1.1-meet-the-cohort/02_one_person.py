#!/usr/bin/env python
"""Post 1.1, step 2 (figure 2): one person, read from every file at once.

Joins the genotype, expression, methylation and clinical files by sample ID and draws one person
against everyone else: their genotype at the lead eQTL variant of the locus's anchor gene and
that gene's expression, their place on the genotype PC map, their clinical measurements, and
their methylation at the promoter CpGs of the locus's teaching gene. A menu picks the person.
  OUT/one_person.tsv, OUT/fig2-one-person.html
Usage: python posts/1.1-meet-the-cohort/02_one_person.py data results/post-1.1 [L01]
R twin: 02_one_person.R (same table, same figure).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, SURFACE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
LOCUS = sys.argv[3] if len(sys.argv) > 3 else "L01"
C = f"{D}/cohort"
POP = {"GBR": "British", "FIN": "Finnish", "TSI": "Tuscan", "CEU": "Utah (CEPH)", "YRI": "Yoruba"}
HERE = os.path.dirname(os.path.abspath(__file__))

# ---- read each file and line them all up on the same people, in the same order --------------
cl = pd.read_csv(f"{C}/clinical/clinical.tsv", sep="\t").sort_values("sample").reset_index(drop=True)
ids = cl["sample"].tolist()
locus = pd.read_csv(f"{C}/loci.tsv", sep="\t").set_index("locus").loc[LOCUS]

info, g, gp = sg.read_traw(f"{C}/genotypes/loci/{LOCUS}.traw")    # ALT allele counts
row = int(np.flatnonzero(info["id"].to_numpy() == locus.anchor_lead_id)[0])
dosage = pd.Series(g[row], index=gp)[ids].to_numpy()
ref, alt = info.loc[row, "ref"], info.loc[row, "alt"]

ex = pd.read_csv(f"{C}/expression/expression_int.tsv.gz", sep="\t", index_col="gene_id")
expr = ex.loc[locus.anchor_gene_id, ids].to_numpy(float)

pcs = pd.read_csv(f"{C}/genotypes/genome/cohort_pca.eigenvec", sep="\t").set_index("#IID").loc[ids]

teach = "SIMG" + LOCUS[1:]
cpg = pd.read_csv(f"{C}/methylation/cpgs.tsv", sep="\t")
cpg = cpg[cpg.promoter_of == teach].sort_values("pos")
me = pd.read_csv(f"{C}/methylation/methylation_m.tsv.gz", sep="\t", index_col="cpg_id")
meth = me.loc[cpg.cpg_id, ids].to_numpy(float)                      # CpGs x people


def pct(x):
    """Percentile of each person, 0 to 100 (ties share the average rank)."""
    return 100 * (pd.Series(x).rank(method="average").to_numpy() - 0.5) / len(x)


tab = cl.copy()
tab["pc1"], tab["pc2"] = pcs["PC1"].to_numpy(), pcs["PC2"].to_numpy()
tab["lead_variant"], tab["lead_dosage"] = locus.anchor_lead_id, dosage
tab["anchor_gene"], tab["expression"] = locus.anchor_gene, expr
for k, c in enumerate(cpg.cpg_id):
    tab[f"cpg{k + 1}_m"] = meth[k]
for v in ["age", "bmi", "trait_q"]:
    tab[f"{v}_percentile"] = pct(tab[v])
os.makedirs(OUT, exist_ok=True)
sg.write_tsv(tab, f"{OUT}/one_person.tsv")
print(f"{LOCUS}: {locus.anchor_gene}, lead variant {locus.anchor_lead_id}; {len(cpg)} CpGs at {teach}; {len(ids)} people")

# ---- figure ---------------------------------------------------------------------------------
n = len(ids)
jit = ((np.arange(1, n + 1) * 0.6180339887) % 1 - 0.5) * 0.5        # fixed jitter, same in R
geno_lab = [f"{ref}{ref}", f"{ref}{alt}", f"{alt}{alt}"]
gname = locus.anchor_gene
fig = make_subplots(rows=2, cols=2, horizontal_spacing=0.12, vertical_spacing=0.2,
                    subplot_titles=[f"Genotype file + expression file: {gname}",
                                    "Genotype file: ancestry map (PCs)",
                                    "Clinical file: where they sit among everyone",
                                    f"Methylation file: CpGs at {teach}"])
grey = dict(color="rgba(120,120,120,0.35)", size=5)
hi = dict(color=COLORS["orange"], size=14, line=dict(color=SURFACE, width=2))

# A: expression by genotype at the lead variant
hov = [f"{s}<br>{geno_lab[int(d)]}, expression {e:.2f}" for s, d, e in zip(ids, dosage, expr)]
fig.add_trace(go.Scatter(x=dosage + jit, y=expr, mode="markers", marker=grey, text=hov,
                         hoverinfo="text", showlegend=False), 1, 1)
means = [expr[dosage == k].mean() if (dosage == k).any() else np.nan for k in range(3)]
fig.add_trace(go.Scatter(x=[x for k in range(3) for x in (k - 0.32, k + 0.32, None)],
                         y=[m for m in means for m in (m, m, None)], mode="lines",
                         line=dict(color=INK2, width=2), hoverinfo="skip", showlegend=False), 1, 1)
# B: genotype PCs
for sp, col, name in [("EUR", COLORS["blue"], "European"), ("AFR", COLORS["aqua"], "Yoruba")]:
    k = (tab.superpopulation == sp).to_numpy()
    fig.add_trace(go.Scatter(x=tab.pc1[k], y=tab.pc2[k], mode="markers", name=name,
                             marker=dict(color=col, size=5, opacity=0.5),
                             text=[f"{s} ({p})" for s, p in zip(tab["sample"][k], tab.population[k])],
                             hoverinfo="text"), 1, 2)
# C: clinical percentiles
clin = [("age", "Age", "years"), ("bmi", "BMI", "kg/m&sup2;"), ("trait_q", "trait_q", "")]
for j, (v, lab, unit) in enumerate(clin):
    fig.add_trace(go.Scatter(x=tab[f"{v}_percentile"], y=j + jit * 0.8, mode="markers", marker=grey,
                             text=[f"{s}: {lab} {x:g} {unit}" for s, x in zip(ids, tab[v])],
                             hoverinfo="text", showlegend=False), 2, 1)
# D: methylation, everyone as boxes, the person as a line
for k in range(len(cpg)):
    fig.add_trace(go.Box(y=meth[k], x=[k + 1] * n, marker=dict(color="rgba(120,120,120,0.5)", size=3),
                         line=dict(color="rgba(120,120,120,0.7)", width=1), fillcolor="rgba(0,0,0,0)",
                         boxpoints=False, hoverinfo="skip", showlegend=False, width=0.5), 2, 2)

# highlight traces (meta "person"), moved by the menu
mark = dict(mode="markers", marker=hi, hoverinfo="skip", showlegend=False, meta="person")
fig.add_trace(go.Scatter(x=[0], y=[0], **mark), 1, 1)
fig.add_trace(go.Scatter(x=[0], y=[0], **mark), 1, 2)
fig.add_trace(go.Scatter(x=[0, 0, 0], y=[0, 1, 2], **mark), 2, 1)
fig.add_trace(go.Scatter(x=list(range(1, len(cpg) + 1)), y=[0] * len(cpg), mode="lines+markers",
                         line=dict(color=COLORS["orange"], width=3), marker=dict(color=COLORS["orange"], size=9),
                         hoverinfo="skip", showlegend=False, meta="person"), 2, 2)

fig.update_xaxes(tickvals=[0, 1, 2], ticktext=geno_lab, title_text=f"genotype at {locus.anchor_lead_id}",
                 range=[-0.6, 2.6], row=1, col=1)
fig.update_yaxes(title_text="expression (normal scores)", row=1, col=1)
fig.update_xaxes(title_text="PC1", row=1, col=2)
fig.update_yaxes(title_text="PC2", row=1, col=2)
fig.update_xaxes(title_text="percentile among the cohort", range=[0, 100], row=2, col=1)
fig.update_yaxes(tickvals=[0, 1, 2], ticktext=[c[1] for c in clin], range=[-0.6, 2.6], row=2, col=1)
fig.update_xaxes(tickvals=list(range(1, len(cpg) + 1)), title_text="CpG, in order along the promoter",
                 row=2, col=2)
fig.update_yaxes(title_text="methylation (M-value)", row=2, col=2)
for sp, name in [("EUR", "European"), ("AFR", "Yoruba")]:
    k = (tab.superpopulation == sp).to_numpy()
    fig.add_annotation(text=name, x=float(tab.pc1[k].mean()), y=float(tab.pc2[k].max()), yshift=14,
                       showarrow=False, row=1, col=2)
fig.update_xaxes(zeroline=False)
fig.update_yaxes(zeroline=False)
fig.update_layout(**base_layout(height=700, margin=dict(l=70, r=20, t=40, b=60), showlegend=False))

people = []
for i, s in enumerate(ids):
    r = tab.iloc[i]
    status = "case" if r.disease == 1 else "control"
    card = (f"<b>{s}</b> &middot; {POP.get(r.population, r.population)} &middot; {r.sex} &middot; "
            f"{r.age:g} years &middot; BMI {r.bmi:g} &middot; trait_q {r.trait_q:g} &middot; {status}")
    people.append(dict(
        group=POP.get(r.population, r.population), label=f"{s} ({r.sex}, {r.age:g})", card=card,
        x=[[float(dosage[i] + jit[i])], [float(r.pc1)], [float(r[f"{v}_percentile"]) for v, _, _ in clin],
           list(range(1, len(cpg) + 1))],
        y=[[float(expr[i])], [float(r.pc2)], [float(j + jit[i] * 0.8) for j in range(3)],
           [float(x) for x in meth[:, i]]]))
order = sorted(range(n), key=lambda i: (people[i]["group"], ids[i]))
with open(f"{HERE}/person_picker.js") as fh:
    js = fh.read()
js += "\npersonPicker(gd, %s, 0);\n" % json.dumps([people[i] for i in order])
save_figure(fig, f"{OUT}/fig2-one-person.html", extra_js=js)
