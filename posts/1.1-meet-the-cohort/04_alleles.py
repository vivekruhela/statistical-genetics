#!/usr/bin/env python
"""Post 1.1, step 4 (figure 4): lining up alleles between two files.

Takes the European GWAS summary statistics at one locus and writes them the way another group
might have: for every 3rd variant the effect is reported for the other allele, and every 4th
variant is written on the opposite DNA strand (both can happen to the same variant). Then it
harmonises that file against the cohort's own alleles, the way you would with a file you
downloaded, and checks the result against the untouched statistics.
  OUT/alleles.tsv          one row per variant: what the file says, what we decided, and why
  OUT/alleles_summary.tsv  counts per decision, and how many decisions were wrong
  OUT/fig4-alleles.html
Usage: python posts/1.1-meet-the-cohort/04_alleles.py data results/post-1.1 [L01]
R twin: 04_alleles.R (same tables).
"""
import os
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
LOCUS = sys.argv[3] if len(sys.argv) > 3 else "L01"
C = f"{D}/cohort"
AMBIGUOUS = 0.10        # A/T and C/G variants with allele frequency within this of 50% are dropped
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
os.makedirs(OUT, exist_ok=True)

# the cohort's own alleles and the European allele frequency of the ALT allele
samples = pd.read_csv(f"{C}/samples.tsv", sep="\t")
eur = samples.loc[samples.superpopulation == "EUR", "sample"].tolist()
yri = samples.loc[samples.superpopulation == "AFR", "sample"].tolist()
info, g, gp = sg.read_traw(f"{C}/genotypes/loci/{LOCUS}.traw")
ours = info.assign(af_cohort=g[:, pd.Index(gp).get_indexer(eur)].mean(1) / 2,
                   af_yoruba=g[:, pd.Index(gp).get_indexer(yri)].mean(1) / 2)
ours = ours[["chr", "pos", "ref", "alt", "af_cohort", "af_yoruba"]]

# the GWAS as built, and the same GWAS as "someone else" wrote it
ss = pd.read_csv(f"{D}/gwas/EUR/trait_q.sumstats.tsv.gz", sep="\t")
ss = ss[ss.locus == LOCUS].sort_values("pos").reset_index(drop=True)
i = np.arange(1, len(ss) + 1)
swap, strand = i % 3 == 0, i % 4 == 0
theirs = pd.DataFrame({
    "row": i, "pos": ss.pos,
    "effect_allele": np.where(swap, ss.ref, ss.effect_allele),
    "other_allele": np.where(swap, ss.effect_allele, ss.ref),
    "eaf": np.where(swap, 1 - ss.af, ss.af),
    "z": np.where(swap, -ss.z, ss.z)})
for c in ["effect_allele", "other_allele"]:
    theirs[c] = np.where(strand, theirs[c].map(COMP), theirs[c])

# ---- harmonise: match on position, then decide allele by allele ----------------------------
# (a position can hold more than one variant, so a row of theirs can meet several of ours)
m = theirs.merge(ours, on="pos", how="inner").sort_values(["row", "alt"]).reset_index(drop=True)
ea, oa = m.effect_allele, m.other_allele
cea, coa = ea.map(COMP), oa.map(COMP)
# A/T or C/G: the other strand looks exactly like a swap
palin = (ea == coa) & (((ea == m.ref) & (oa == m.alt)) | ((ea == m.alt) & (oa == m.ref)))
same = (ea == m.alt) & (oa == m.ref)
swapped = (ea == m.ref) & (oa == m.alt)
flip_strand = (cea == m.alt) & (coa == m.ref)
flip_both = (cea == m.ref) & (coa == m.alt)
# for A/T and C/G, only the allele frequency can tell: keep the reading that agrees with ours
near_half = (m.eaf - 0.5).abs() < AMBIGUOUS
freq_says_same = (m.eaf - m.af_cohort).abs() <= ((1 - m.eaf) - m.af_cohort).abs()
decision = np.select(
    [palin & near_half, palin & freq_says_same, palin, same, swapped, flip_strand, flip_both],
    ["A/T or C/G near 50%: dropped", "A/T or C/G: kept, frequency agrees", "A/T or C/G: flipped, frequency disagrees",
     "same alleles", "alleles swapped: flipped", "other strand", "other strand and swapped: flipped"],
    default="alleles do not match: dropped")
# a row of theirs that fits one of our variants at that position drops its other pairings
ok = decision != "alleles do not match: dropped"
spare = ~ok & m.row.isin(m.row[ok]).to_numpy()
m, decision, palin = m[~spare].reset_index(drop=True), decision[~spare], palin[~spare].to_numpy()
flip = np.isin(decision, ["A/T or C/G: flipped, frequency disagrees", "alleles swapped: flipped",
                          "other strand and swapped: flipped"])
keep = ~np.char.endswith(decision.astype(str), "dropped")
m["decision"] = decision
m["eaf_harmonised"] = np.where(keep, np.where(flip, 1 - m.eaf, m.eaf), np.nan)
m["z_harmonised"] = np.where(keep, np.where(flip, -m.z, m.z), np.nan)
truth = ss.iloc[m.row - 1]
m["z_true"] = truth.z.to_numpy()
m["af_gwas"] = truth.af.to_numpy()
m["was_swapped"], m["was_other_strand"] = swap[m.row - 1], strand[m.row - 1]
# wrong: kept, but the harmonised effect is not the one the GWAS really measured
m["wrong"] = keep & ((m.z_harmonised - m.z_true).abs() > 1e-9)
cols = ["chr", "pos", "ref", "alt", "effect_allele", "other_allele", "eaf", "af_cohort", "af_yoruba", "z", "was_swapped",
        "was_other_strand", "decision", "eaf_harmonised", "z_harmonised", "z_true", "af_gwas", "wrong"]
m = m[cols]
sg.write_tsv(m, f"{OUT}/alleles.tsv")
summ = (m.groupby("decision", sort=True).agg(variants=("pos", "size"), wrong=("wrong", "sum"))
        .reset_index())
# the same A/T and C/G calls, made with the wrong ancestry's frequencies (our Yoruba people)
pk = palin & ~near_half[~spare].to_numpy()
yri_same = ((m.eaf - m.af_yoruba).abs() <= ((1 - m.eaf) - m.af_yoruba).abs())[pk]
yri_z = np.where(yri_same, m.z[pk], -m.z[pk])
summ = pd.concat([summ, pd.DataFrame([
    {"decision": "total", "variants": len(m), "wrong": int(m.wrong.sum())},
    {"decision": "A/T or C/G settled with Yoruba frequencies instead", "variants": int(pk.sum()),
     "wrong": int((np.abs(yri_z - m.z_true[pk]) > 1e-9).sum())}])])
sg.write_tsv(summ, f"{OUT}/alleles_summary.tsv")
print(summ.to_string(index=False))
print(f"A/T or C/G variants: {np.mean(palin):.1%} of {len(m)}")

# ---- figure -------------------------------------------------------------------------------
fig = make_subplots(rows=1, cols=2, horizontal_spacing=0.1,
                    subplot_titles=["Their file, as it arrived", "After lining up the alleles"])
groups = [("same allele (either strand)", ["same alleles", "other strand"], COLORS["blue"]),
          ("other allele: flipped", ["alleles swapped: flipped", "other strand and swapped: flipped"],
           COLORS["orange"]),
          ("A/T or C/G: settled by frequency",
           ["A/T or C/G: kept, frequency agrees", "A/T or C/G: flipped, frequency disagrees"], COLORS["aqua"]),
          ("A/T or C/G near 50%, dropped", ["A/T or C/G near 50%: dropped"], "rgba(120,120,120,0.6)")]
for name, decs, colr in groups:
    k = m.decision.isin(decs).to_numpy()
    hov = [f"{p}: {e}/{o} in their file, {r}/{a} in ours<br>{d}" for p, e, o, r, a, d in
           zip(m.pos[k], m.effect_allele[k], m.other_allele[k], m.ref[k], m.alt[k], m.decision[k])]
    fig.add_trace(go.Scattergl(x=m.af_cohort[k], y=m.eaf[k], mode="markers", name=name, legendgroup=name,
                               marker=dict(color=colr, size=4, opacity=0.6), text=hov, hoverinfo="text"), 1, 1)
    if name != "A/T or C/G near 50%, dropped":
        fig.add_trace(go.Scattergl(x=m.af_cohort[k], y=m.eaf_harmonised[k], mode="markers", name=name,
                                   legendgroup=name, showlegend=False,
                                   marker=dict(color=colr, size=4, opacity=0.6), text=hov, hoverinfo="text"), 1, 2)
bad = m[m.wrong]
if len(bad):
    fig.add_trace(go.Scattergl(x=bad.af_cohort, y=bad.eaf_harmonised, mode="markers", name="wrong call",
                               marker=dict(color="rgba(0,0,0,0)", size=11, line=dict(color=COLORS["magenta"], width=2)),
                               hoverinfo="skip"), 1, 2)
for c in (1, 2):
    fig.add_trace(go.Scatter(x=[0, 1], y=[0, 1], mode="lines", line=dict(color=LINE, dash="dot"),
                             hoverinfo="skip", showlegend=False), 1, c)
    fig.update_xaxes(title_text="ALT allele frequency in our Europeans", range=[0, 1], row=1, col=c)
fig.update_yaxes(title_text="effect allele frequency in their file", range=[0, 1], row=1, col=1)
fig.update_yaxes(title_text="after harmonising", range=[0, 1], row=1, col=2)
fig.update_xaxes(zeroline=False)
fig.update_yaxes(zeroline=False)
fig.update_layout(**base_layout(height=470, margin=dict(l=60, r=20, t=40, b=110),
                                legend=dict(orientation="h", x=0.5, xanchor="center", y=-0.22)))
save_figure(fig, f"{OUT}/fig4-alleles.html", min_width=700)
