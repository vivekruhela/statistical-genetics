#!/usr/bin/env python
"""Post 1.1, step 3 (figure 3): do the files really belong to the same people?

Two checks that use the data themselves rather than the labels.
 - Sex check: XIST (expressed from the inactive X) against five Y-chromosome genes, from the
   expression file, compared with the sex recorded in samples.tsv.
 - Identity check: each RNA sample's expression at strong eQTL genes is compared with the
   genotypes of every person. Its own genome should fit far better than anyone else's. To show
   what a mix-up looks like, a copy of the expression file has three pairs of labels swapped.
  OUT/sex_check.tsv, OUT/identity_check.tsv, OUT/identity_one.tsv, OUT/fig3-id-checks.html
The eQTL genes come from the build's genome-wide scan (work/loci/cis_scan_lead.tsv, step 5).
Needs plink2 on the PATH.
Usage: python posts/1.1-meet-the-cohort/03_id_checks.py data results/post-1.1
R twin: 03_id_checks.R (same tables).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, SURFACE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
C = f"{D}/cohort"
N_GENES = 300            # at most this many of the strongest eQTL genes (p < 1e-10) for the identity check
XIST = "ENSG00000229807"
YGENES = {"ENSG00000129824": "RPS4Y1", "ENSG00000067048": "DDX3Y", "ENSG00000012817": "KDM5D",
          "ENSG00000198692": "EIF1AY", "ENSG00000183878": "UTY"}
os.makedirs(OUT, exist_ok=True)
samples = pd.read_csv(f"{C}/samples.tsv", sep="\t").sort_values("sample").reset_index(drop=True)
ids = samples["sample"].tolist()
n = len(ids)

# ---- sex check --------------------------------------------------------------------------------
want = {XIST, *YGENES}
parts = []
for chunk in pd.read_csv(f"{C}/expression/counts.tsv.gz", sep="\t", index_col="gene_id", chunksize=5000):
    parts.append(chunk[chunk.index.isin(want)])
cnt = pd.concat(parts)
missing = want - set(cnt.index)
if missing:
    sys.exit(f"sex-check genes missing from counts.tsv.gz: {sorted(missing)}")
sf = pd.read_csv(f"{C}/expression/size_factors.tsv", sep="\t").set_index("sample")["size_factor"]
lg = np.log2(cnt[ids] / sf[ids].to_numpy() + 1)                    # log2 normalised counts
sex = pd.DataFrame({"sample": ids, "recorded_sex": samples["sex"],
                    "xist": lg.loc[XIST].to_numpy(),
                    "y_genes": lg.loc[list(YGENES)].mean(axis=0).to_numpy()})
sex["expression_sex"] = np.where(sex.y_genes > sex.xist, "male", "female")
sex["agree"] = sex.expression_sex == sex.recorded_sex
sg.write_tsv(sex, f"{OUT}/sex_check.tsv")
print(f"sex check: {(~sex.agree).sum()} of {n} people disagree with the recorded sex")

# ---- identity check ---------------------------------------------------------------------------
ex = pd.read_csv(f"{C}/expression/expression_int.tsv.gz", sep="\t", index_col="gene_id")[ids]
scan = pd.read_csv(f"{D}/work/loci/cis_scan_lead.tsv", sep="\t")
scan = scan[scan.gene_id.isin(ex.index) & (scan.lead_mlog10p >= 10)].sort_values(["lead_mlog10p", "gene_id"], ascending=[False, True])
scan = scan.drop_duplicates("lead_id").head(N_GENES).reset_index(drop=True)
tmp = f"{OUT}/id_check_tmp"
pd.Series(scan.lead_id).to_csv(tmp + ".ids", index=False, header=False)
subprocess.run(["plink2", "--silent", "--pfile", f"{C}/genotypes/genome/cohort", "--extract", tmp + ".ids",
                "--export", "A-transpose", "--out", tmp], check=True)
info, g, gp = sg.read_traw(tmp + ".traw")                           # ALT allele counts
for f in [".ids", ".traw", ".log"]:
    os.remove(tmp + f)
g = pd.DataFrame(g, index=info["id"], columns=gp).loc[scan.lead_id, ids].to_numpy()


def z(m):
    """Standardise each row (gene or variant) across people."""
    m = m - m.mean(1, keepdims=True)
    return m / np.sqrt((m ** 2).mean(1, keepdims=True))


# what each genome predicts for each gene: its lead variant's dosage, standardised and multiplied
# by the eQTL's correlation (so strong eQTLs count most). score[j, i] = how well RNA sample j fits genome i: the average, over
# genes, of (expression of j) x (prediction from i). Around 0 for a stranger, clearly above for a match.
G = z(g) * scan.lead_r.to_numpy()[:, None]                         # genes x genomes


def scores(E):
    return z(E).T @ G / G.shape[0]                                  # RNA samples x genomes


def summarise(S, labels, swapped):
    own = np.diag(S).copy()
    other = S.copy()
    np.fill_diagonal(other, -np.inf)
    best = other.argmax(1)
    return pd.DataFrame({"sample": labels, "swapped": swapped, "own_score": own,
                         "best_other_score": other.max(1), "best_other_genome": [ids[i] for i in best],
                         "flagged": other.max(1) > own})


E = ex.loc[scan.gene_id].to_numpy()
real = summarise(scores(E), ids, False)
# three planted mix-ups: RNA samples k and m trade labels
pairs = [(round(n * f), round(n * h)) for f, h in [(0.05, 0.55), (0.25, 0.75), (0.45, 0.95)]]
perm = np.arange(n)
for k, m in pairs:
    perm[k], perm[m] = m, k
Es = E[:, perm]                     # column j now holds the RNA of person perm[j], labelled ids[j]
swap = summarise(scores(Es), ids, perm != np.arange(n))
tab = pd.concat([real.assign(data="as built"), swap.assign(data="three pairs swapped")])
sg.write_tsv(tab, f"{OUT}/identity_check.tsv")
one = ids.index(ids[pairs[0][0]])
S = scores(E)
sg.write_tsv(pd.DataFrame({"rna_sample": ids[one], "genome": ids, "score": S[one]}), f"{OUT}/identity_one.tsv")
print(f"identity check on {G.shape[0]} eQTL genes: as built, {real.flagged.sum()} of {n} RNA samples fit "
      f"another genome better; with 3 swapped pairs, {swap.flagged.sum()} flagged "
      f"({swap.flagged[swap.swapped].sum()} of {swap.swapped.sum()} swapped)")
print(f"own-genome score: median {real.own_score.median():.3f}, lowest {real.own_score.min():.3f}; "
      f"best other: median {real.best_other_score.median():.3f}, highest {real.best_other_score.max():.3f}")

# ---- figure -----------------------------------------------------------------------------------
fig = make_subplots(rows=1, cols=3, horizontal_spacing=0.09,
                    subplot_titles=["Sex check", f"Whose genome is RNA {ids[one]}?",
                                    "Every RNA sample"])
for s, col in [("female", COLORS["magenta"]), ("male", COLORS["blue"])]:
    k = (sex.recorded_sex == s).to_numpy()
    fig.add_trace(go.Scatter(x=sex.xist[k], y=sex.y_genes[k], mode="markers", name=f"recorded {s}",
                             marker=dict(color=col, size=6, opacity=0.6), text=sex["sample"][k],
                             hovertemplate="%{text}<br>XIST %{x:.1f}, Y genes %{y:.1f}<extra></extra>"), 1, 1)
bad = sex[~sex.agree]
fig.add_trace(go.Scatter(x=bad.xist, y=bad.y_genes, mode="markers", name="disagrees",
                         marker=dict(color="rgba(0,0,0,0)", size=14, line=dict(color=COLORS["orange"], width=2)),
                         text=bad["sample"], hoverinfo="text"), 1, 1)
sc = S[one]
oth = np.arange(n) != one
fig.add_trace(go.Histogram(x=sc[oth], nbinsx=40, marker=dict(color="rgba(120,120,120,0.55)"),
                           name="other people's genomes", hovertemplate="score %{x}<br>%{y} genomes<extra></extra>"), 1, 2)
fig.add_trace(go.Scatter(x=[sc[one]], y=[1], mode="markers+text", text=["its own genome"],
                         textposition="top center", marker=dict(color=COLORS["orange"], size=13, symbol="triangle-down"),
                         showlegend=False, hoverinfo="skip", textfont=dict(color=COLORS["orange"])), 1, 2)
for flag, col, name in [(False, "rgba(120,120,120,0.5)", "label correct"), (True, COLORS["orange"], "label swapped")]:
    k = (swap.swapped == flag).to_numpy()
    fig.add_trace(go.Scatter(x=swap.own_score[k], y=swap.best_other_score[k], mode="markers", name=name,
                             marker=dict(color=col, size=8 if flag else 5), text=swap["sample"][k],
                             customdata=swap.best_other_genome[k],
                             hovertemplate="RNA labelled %{text}<br>fits own label %{x:.2f}<br>"
                                           "best other: %{customdata} (%{y:.2f})<extra></extra>"), 1, 3)
lo = float(min(swap.own_score.min(), swap.best_other_score.min())) - 0.03
hi = float(max(swap.own_score.max(), swap.best_other_score.max())) + 0.03
fig.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(color=LINE, dash="dot"),
                         hoverinfo="skip", showlegend=False), 1, 3)
fig.update_xaxes(title_text="XIST, log2 normalised count", row=1, col=1)
fig.update_yaxes(title_text="Y-chromosome genes, log2", row=1, col=1)
fig.update_xaxes(title_text="how well the RNA fits each genome", row=1, col=2,
                 range=[float(min(sc.min(), 0)) - 0.02, float(sc.max()) + 0.05])
fig.update_yaxes(title_text="genomes", row=1, col=2)
fig.update_xaxes(title_text="fit to the genome it is labelled with", range=[lo, hi], row=1, col=3)
fig.update_yaxes(title_text="best fit to anyone else", range=[lo, hi], row=1, col=3)
fig.update_xaxes(zeroline=False)
fig.update_yaxes(zeroline=False)
fig.update_layout(**base_layout(height=460, barmode="overlay", margin=dict(l=60, r=20, t=40, b=110),
                                legend=dict(orientation="h", x=0.5, xanchor="center", y=-0.25)))
save_figure(fig, f"{OUT}/fig3-id-checks.html", min_width=900)
