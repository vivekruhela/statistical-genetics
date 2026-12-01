#!/usr/bin/env python
"""Post 1.2, step 2 (figure 1): how a genotyping chip turns light into a genotype, and how it fails.
An illustration, not data: each dot is one person at one probe, placed by the brightness of the
two dyes (one per allele). Three clouds make three genotypes. A good probe, a poor probe whose
clouds smear into each other (the dots in between get no call), and a probe that drifts in one
genotyping batch only, so that its heterozygotes are miscalled there.
  OUT/fig1-clusters.html
Usage: python posts/1.2-genotype-qc/02_clusters.py results/post-1.2
R twin: 02_clusters.R (the same figure).
"""
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, LINE, base_layout, save_figure  # noqa: E402

OUT = sys.argv[1]
N = 300
k = np.arange(1, N + 1)
gt = (sg.det_unif(21, k) < 0.4).astype(int) + (sg.det_unif(22, k) < 0.4)       # B alleles, frequency 0.4
batch_b = sg.det_unif(23, k) < 0.4
z = lambda s: np.sqrt(-2 * np.log(sg.det_unif(s, k))) * np.cos(2 * np.pi * sg.det_unif(s + 1, k))   # noqa: E731


def call_of(th):
    return np.where(th < 0.25, "AA", np.where((th > 0.35) & (th < 0.65), "AB", np.where(th > 0.75, "BB", "no call")))


def probe(sd_th, sd_r, shift_b=0.0, s=30):
    th = np.array([0.08, 0.5, 0.92])[gt] + sd_th * z(s) + np.where(batch_b & (gt == 1), shift_b, 0)
    th = np.clip(th, 0, 1)
    r = 1 + sd_r * z(s + 2)
    return pd.DataFrame({"a": r * np.cos(th * np.pi / 2), "b": r * np.sin(th * np.pi / 2), "call": call_of(th),
                         "truth": np.array(["AA", "AB", "BB"])[gt], "batch": np.where(batch_b, "B", "A")})


panels = [(probe(0.03, 0.08), "A good probe"), (probe(0.11, 0.18, s=40), "A poor probe"),
          (probe(0.03, 0.08, shift_b=0.3, s=50), "Fails in batch B only")]
col = {"AA": COLORS["blue"], "AB": COLORS["aqua"], "BB": COLORS["magenta"], "no call": "rgba(120,120,120,0.8)"}
fig = go.Figure()
ann = []
for i, (d, title) in enumerate(panels, start=1):
    xa, ya = ("x", "y") if i == 1 else (f"x{i}", f"y{i}")
    for cl, c in col.items():
        s = d[d.call == cl]
        fig.add_trace(go.Scatter(x=s.a, y=s.b, mode="markers", xaxis=xa, yaxis=ya, name=f"called {cl}", legendgroup=cl,
                                 showlegend=i == 1, marker=dict(color=c, size=6, opacity=0.75,
                                                                symbol="x" if cl == "no call" else "circle"),
                                 text="true genotype " + s.truth + ", batch " + s.batch,
                                 hovertemplate=f"%{{text}}<br>called {cl}<extra></extra>"))
    if i == 3:
        s = d[(d.batch == "B") & (d.truth == "AB")]
        fig.add_trace(go.Scatter(x=s.a, y=s.b, mode="markers", xaxis=xa, yaxis=ya, name="batch B heterozygote",
                                 marker=dict(color="rgba(0,0,0,0)", size=11, line=dict(color=COLORS["orange"], width=1.5)),
                                 hoverinfo="skip"))
    ann.append(dict(text=title, x=(i - 0.5) / 3, y=1.1, xref="paper", yref="paper", showarrow=False, font=dict(size=14)))
ax = lambda dom, a, t: dict(domain=dom, anchor=a, title=t, range=[-0.05, 1.45], gridcolor=LINE, zeroline=False)  # noqa: E731
fig.update_layout(**base_layout(annotations=ann, legend=dict(orientation="h", y=-0.25),
    xaxis=ax([0, 0.28], "y", "dye for allele A"), yaxis=ax([0, 1], "x", "dye for allele B"),
    xaxis2=ax([0.36, 0.64], "y2", "dye for allele A"), yaxis2=ax([0, 1], "x2", ""),
    xaxis3=ax([0.72, 1], "y3", "dye for allele A"), yaxis3=ax([0, 1], "x3", "")))
save_figure(fig, f"{OUT}/fig1-clusters.html")
