#!/usr/bin/env python
"""Post 2.1, step 3: check the scans against the answer key.

For each teaching locus L01-L09 (L10 stays hidden for the capstone) and each trait, what the
simulation planted (data/truth/truth.tsv) against what a scan found:
  - in our 443 people (the genome-wide scans of step 2, with PCs), and
  - in the 10,000-person European GWAS cohort (data/gwas/EUR, summary statistics at the loci only,
    adjusted for age and sex).
"Found" means some variant in the locus reached p < 5e-8. The main causal variant is the planted
variant that explains the most variance (|effect| x sqrt(2 af (1 - af)), European frequency).
Outputs
  OUT/answer_key.tsv
  OUT/fig4-loci.html   -log10 p across the nine loci: our 443 people against 10,000, causal variants marked
Usage: python posts/2.1-first-gwas/03_answer_key.py data results/post-2.1
R twin: 03_answer_key.R (same table).
"""
import json
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
GWS = 5e-8
TRAITS = [("trait_q", "trait_q", "trait_pcs"), ("disease", "disease_liability", "disease_pcs")]

loci = pd.read_csv(f"{D}/cohort/loci.tsv", sep="\t")
loci = loci[loci.locus != "L10"].reset_index(drop=True)
truth = pd.read_csv(f"{D}/truth/truth.tsv", sep="\t", dtype={"variant_id": str})
truth = truth[truth.locus != "L10"]
with open(f"{D}/truth/model.json") as fh:
    scale = float(json.load(fh)["trait_q"]["scale"])
small = pd.read_csv(f"{OUT}/locus_scan.tsv.gz", sep="\t", dtype={"id": str, "chr": str})
big = {tr: pd.read_csv(f"{D}/gwas/EUR/{tr}.sumstats.tsv.gz", sep="\t", dtype={"variant_id": str})
       for tr, _, _ in TRAITS}
THR = -np.log10(GWS)


def ranks_desc(x):
    """Rank from the top, ties sharing the best rank (R's rank(-x, ties.method = "min"))."""
    x = np.asarray(x, float)
    return np.array([int(np.sum(x > v)) + 1 for v in x])


rows = []
for L in loci.locus:
    for tr, ep, tag in TRAITS:
        t = truth[(truth.locus == L) & (truth.endpoint == ep)]
        t = t.groupby("variant_id", sort=False, as_index=False).agg(effect=("endpoint_effect", "sum"),
                                                                    af_eur=("af_eur", "first"))
        t = t[t.effect != 0].reset_index(drop=True)
        if tr == "trait_q":
            t["effect"] = t.effect * scale            # per ALT allele, in trait units
        s = small[(small.scan == tag) & (small.locus == L)]
        b = big[tr][big[tr].locus == L].reset_index(drop=True)
        r = {"locus": L, "scenario": "", "trait": tr, "n_causal": len(t), "causal_id": "", "causal_af_eur": np.nan,
             "true_effect": np.nan, "small_variants": len(s),
             "small_best_mlog10p": s.mlog10p.max() if len(s) else np.nan, "small_found": 0,
             "small_causal_mlog10p": np.nan, "small_causal_beta": np.nan, "big_n": int(b.n.max()) if len(b) else 0,
             "big_variants": len(b), "big_best_mlog10p": b.mlog10p.max() if len(b) else np.nan, "big_found": 0,
             "big_lead_is_causal": 0, "big_causal_rank": np.nan, "big_causal_mlog10p": np.nan,
             "big_causal_beta": np.nan}
        r["scenario"] = loci.loc[loci.locus == L, "scenario"].iloc[0]
        r["small_found"] = int(len(s) > 0 and r["small_best_mlog10p"] >= THR)
        r["big_found"] = int(len(b) > 0 and r["big_best_mlog10p"] >= THR)
        if len(t):
            v = np.abs(t.effect) * np.sqrt(2 * t.af_eur * (1 - t.af_eur))
            m = t.iloc[int(np.argmax(v.to_numpy()))]
            r.update(causal_id=m.variant_id, causal_af_eur=m.af_eur, true_effect=m.effect)
            k = s[s.id == m.variant_id]
            if len(k):
                r.update(small_causal_mlog10p=k.mlog10p.iloc[0], small_causal_beta=k.beta.iloc[0])
            if len(b):
                rk = ranks_desc(b.mlog10p)
                j = np.where(b.variant_id.to_numpy() == m.variant_id)[0]
                if len(j):
                    r.update(big_causal_rank=int(rk[j[0]]), big_causal_mlog10p=b.mlog10p.iloc[j[0]],
                             big_causal_beta=b.beta.iloc[j[0]])
                lead = b.variant_id.iloc[int(np.argmax(b.mlog10p.to_numpy()))]
                r["big_lead_is_causal"] = int(lead in set(t.variant_id))
        rows.append(r)
key = pd.DataFrame(rows)
key["big_causal_rank"] = key.big_causal_rank.astype("Int64")
sg.write_tsv(key, f"{OUT}/answer_key.tsv")
print(key.to_string(index=False))

# ---- figure 4: the nine loci side by side, 443 people against 10,000 --------------------------------------------
# the loci laid end to end, each window from its start, with a 0.3 Mb gap between them
width = (loci.end - loci.start).to_numpy(float)
off = np.concatenate([[0], np.cumsum(width + 3e5)[:-1]])
mid = off + width / 2
panels = [("trait_q", "small", "The trait, our 443 people"), ("trait_q", "big", "The trait, 10,000 people"),
          ("disease", "big", "The disease, 10,000 people")]
f4 = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.07, subplot_titles=[p[2] for p in panels])
for row, (tr, which, _) in enumerate(panels, start=1):
    ep = dict((a, b) for a, b, _ in TRAITS)[tr]
    causal = set(truth.loc[truth.endpoint == ep, "variant_id"])
    for i, L in enumerate(loci.itertuples()):
        if which == "small":
            x = small[(small.scan == "trait_pcs") & (small.locus == L.locus)]
            ids, pos, y = x.id.to_numpy(), x.pos.to_numpy(float), x.mlog10p.to_numpy()
        else:
            x = big[tr][big[tr].locus == L.locus]
            ids, pos, y = x.variant_id.to_numpy(), x.pos.to_numpy(float), x.mlog10p.to_numpy()
        gx = pos - L.start + off[i]
        c = np.array([v in causal for v in ids], dtype=bool)
        for k, col, name, sz in [(~c, COLORS["blue"], "variant", 4), (c, COLORS["orange"], "planted causal variant", 8)]:
            f4.add_trace(go.Scattergl(x=gx[k], y=y[k], mode="markers", name=name, legendgroup=name,
                                      showlegend=row == 1 and i == 0, marker=dict(color=col, size=sz),
                                      text=[f"{L.locus} {v}" for v in ids[k]],
                                      hovertemplate="%{text}<br>-log10 p %{y:.1f}<extra></extra>"), row, 1)
    f4.add_hline(y=THR, line=dict(color=INK2, dash="dot", width=1), row=row, col=1)
f4.update_layout(**base_layout(legend=dict(orientation="h", y=-0.08), height=780))
f4.update_xaxes(tickvals=mid, ticktext=list(loci.locus), gridcolor=LINE, zeroline=False)
f4.update_yaxes(title_text="-log10 p", gridcolor=LINE, zeroline=False, rangemode="tozero")
save_figure(f4, f"{OUT}/fig4-loci.html")
