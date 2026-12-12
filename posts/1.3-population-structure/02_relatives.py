#!/usr/bin/env python
"""Post 1.3, step 2: relatives. Who in the cohort shares more DNA than strangers do?

We plant a small family of our own, so the check has an answer key, then compare every pair of
people two ways:
  KING-robust kinship [Manichaikul 2010], from counts of shared heterozygotes and of opposite
    homozygotes. It needs no allele frequencies, so it is not fooled by ancestry.
  the usual genetic relationship (GRM) kinship, from genotypes standardised by the allele
    frequencies of everyone pooled. Between people of the same ancestry it runs high.
The planted family (made from the pruned genotypes; each parent passes on one allele per variant):
  P13_DUP   the same YRI person again, with 0.1% of genotypes miscalled   (a duplicate)
  P13_C1    child of two GBR people A and B
  P13_C2    another child of A and B                                     (C1's full sibling)
  P13_G     child of C1 and a TSI person                                  (A's and B's grandchild)
Outputs
  OUT/planted_family.tsv         who the planted people are, and their relation to each other
  OUT/kinship_pairs.tsv.gz       every pair: KING kinship, share of opposite homozygotes, GRM kinship
  OUT/relatives_summary.tsv      pairs each method calls related (3rd degree or closer)
  OUT/relatives_real.tsv         related pairs among the real people (not planted)
  OUT/keep_unrelated.txt         real people left after dropping one of each 2nd-degree-or-closer pair
  OUT/fig2-relatives.html
Usage: python posts/1.3-population-structure/02_relatives.py data results/post-1.3
R twin: 02_relatives.R (same tables).
"""
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
DUP_ERROR = 0.001                          # share of a duplicate's genotypes that are miscalled
CUTS = [0.0442, 0.0884, 0.177, 0.354]      # KING kinship: 3rd degree, 2nd, 1st, duplicate
DEGREES = ["unrelated", "3rd degree", "2nd degree", "1st degree", "duplicate"]
DROP_AT = 0.0884                           # drop one of each pair this close or closer
PO_IBS0 = 0.005                            # 1st degree with fewer opposite homozygotes: parent-offspring
BLOCK = 20000

fam = pd.read_csv(f"{OUT}/pruned.fam", sep=r"\s+", header=None, dtype=str)
ids = fam[1].tolist()
info = pd.read_csv(f"{D}/cohort/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[ids]
pop = info.population.to_numpy()
n = len(ids)
with open(f"{OUT}/pruned.bim") as fh:
    m = sum(1 for _ in fh)


def pick(population, stream, k):
    """k people of a population, in an order fixed by det_unif (same people in R)."""
    idx = np.where(pop == population)[0]
    return idx[np.argsort(sg.det_unif(stream, idx + 1), kind="stable")][:k]


a, b = pick("GBR", 311, 2)
(d,) = pick("TSI", 312, 1)
(s,) = pick("YRI", 313, 1)
parents = np.array([a, b, d, s])
gp = np.vstack([sg.read_bed(f"{OUT}/pruned", start=i, stop=min(m, i + BLOCK), n=n)[:, parents]
                for i in range(0, m, BLOCK)])
pos = np.arange(1, m + 1)


def gamete(g, stream):
    """The allele count one parent passes on at each variant: a heterozygote passes either allele."""
    return np.where(g == 1, (sg.det_unif(stream, pos) < 0.5).astype(float), g / 2)


g_a, g_b, g_d, g_s = gp.T
dup = np.where(sg.det_unif(321, pos) < DUP_ERROR, (g_s + 1) % 3, g_s)
c1 = gamete(g_a, 331) + gamete(g_b, 332)
c2 = gamete(g_a, 333) + gamete(g_b, 334)
gc = gamete(c1, 335) + gamete(g_d, 336)
planted = np.column_stack([dup, c1, c2, gc])
new_ids = ["P13_DUP", "P13_C1", "P13_C2", "P13_G"]
all_ids = ids + new_ids
all_pop = np.concatenate([pop, ["YRI", "GBR", "GBR", "GBR/TSI"]])
N = len(all_ids)
A, B, Dd, S = (ids[i] for i in parents)
family = pd.DataFrame([
    (S, "P13_DUP", "duplicate", 0.5), (A, "P13_C1", "parent-offspring", 0.25),
    (B, "P13_C1", "parent-offspring", 0.25), (A, "P13_C2", "parent-offspring", 0.25),
    (B, "P13_C2", "parent-offspring", 0.25), ("P13_C1", "P13_C2", "full siblings", 0.25),
    ("P13_C1", "P13_G", "parent-offspring", 0.25), (Dd, "P13_G", "parent-offspring", 0.25),
    (A, "P13_G", "grandparent", 0.125), (B, "P13_G", "grandparent", 0.125),
    ("P13_C2", "P13_G", "aunt or uncle", 0.125)], columns=["id1", "id2", "relation", "expected_kinship"])
sg.write_tsv(family, f"{OUT}/planted_family.tsv")

# ---- pair counts, block by block --------------------------------------------------------------
hethet = np.zeros((N, N)); ibs0 = np.zeros((N, N)); grm = np.zeros((N, N))
nhet = np.zeros(N); m_grm = 0
for i in range(0, m, BLOCK):
    g = np.hstack([sg.read_bed(f"{OUT}/pruned", start=i, stop=min(m, i + BLOCK), n=n), planted[i:i + BLOCK]])
    het, hom2, hom0 = (g == 1).astype(float), (g == 2).astype(float), (g == 0).astype(float)
    hethet += het.T @ het
    ibs0 += hom2.T @ hom0 + hom0.T @ hom2
    nhet += het.sum(0)
    p = np.nanmean(g, 1) / 2                             # pooled allele frequency
    ok = (p > 0) & (p < 1)
    z = (g[ok] - 2 * p[ok, None]) / np.sqrt(2 * p[ok, None] * (1 - p[ok, None]))
    z[np.isnan(z)] = 0                                   # a missing genotype counts as average
    grm += z.T @ z
    m_grm += int(ok.sum())
king = (hethet - 2 * ibs0) / (nhet[:, None] + nhet[None, :])
grm_kin = grm / m_grm / 2                                # GRM entries estimate twice the kinship

i1, i2 = np.triu_indices(N, k=1)
key = lambda x, y: x + "|" + y                           # noqa: E731
rel = {key(r.id1, r.id2): r.relation for r in family.itertuples()}
rel.update({key(r.id2, r.id1): r.relation for r in family.itertuples()})
pairs = pd.DataFrame({"id1": np.array(all_ids)[i1], "id2": np.array(all_ids)[i2],
                      "pop1": all_pop[i1], "pop2": all_pop[i2],
                      "king": king[i1, i2], "ibs0": ibs0[i1, i2] / m, "grm": grm_kin[i1, i2]})
pairs["degree"] = np.array(DEGREES)[np.searchsorted(CUTS, pairs.king.to_numpy(), side="right")]
first = pairs.degree == "1st degree"
pairs.loc[first, "degree"] = np.where(pairs.ibs0[first] < PO_IBS0, "1st degree, parent-offspring", "1st degree, siblings")
pairs["planted"] = [rel.get(key(x, y), "") for x, y in zip(pairs.id1, pairs.id2)]
pairs["degree_grm"] = np.array(DEGREES)[np.searchsorted(CUTS, pairs.grm.to_numpy(), side="right")]
sg.write_tsv(pairs, f"{OUT}/kinship_pairs.tsv.gz")

# ---- what each method calls related -----------------------------------------------------------
is_planted = pairs.planted != ""
both_real = ~pairs.id1.str.startswith("P13_") & ~pairs.id2.str.startswith("P13_")
same = pairs.pop1 == pairs.pop2
rows = []
for method, deg in [("KING-robust", pairs.degree), ("GRM, pooled allele frequencies", pairs.degree_grm)]:
    flagged = deg != "unrelated"
    rows.append({"method": method, "pairs_flagged": int(flagged.sum()),
                 "planted_found": int((flagged & is_planted).sum()), "planted_pairs": int(is_planted.sum()),
                 "real_pairs_flagged": int((flagged & both_real).sum()),
                 "real_flagged_both_yri": int((flagged & both_real & (pairs.pop1 == "YRI") & same).sum()),
                 "real_flagged_both_eur": int((flagged & both_real & same & (pairs.pop1 != "YRI")).sum()),
                 "real_flagged_mixed": int((flagged & both_real & ~same).sum())})
summary = pd.DataFrame(rows)
sg.write_tsv(summary, f"{OUT}/relatives_summary.tsv")

real = pairs[both_real & (pairs.degree != "unrelated")].sort_values("king", ascending=False, kind="stable")
sg.write_tsv(real[["id1", "id2", "pop1", "pop2", "king", "ibs0", "degree"]], f"{OUT}/relatives_real.tsv")

# one of each close pair goes: whoever has the most close relatives first, then the later in samples.tsv
close = real[real.king >= DROP_AT]
order = {x: i for i, x in enumerate(ids)}
links = list(zip(close.id1, close.id2))
dropped = []
while links:
    cnt = pd.Series([x for pr in links for x in pr]).value_counts()
    top = cnt[cnt == cnt.max()].index
    out = max(top, key=lambda x: order[x])
    dropped.append(out)
    links = [pr for pr in links if out not in pr]
keep = [x for x in ids if x not in dropped]
with open(f"{OUT}/keep_unrelated.txt", "w") as fh:
    fh.write("\n".join(keep) + "\n")
print(summary.to_string(index=False))
print(f"real related pairs (3rd degree or closer): {len(real)}; dropped {len(dropped)}: {', '.join(dropped) or 'none'}")
print(family.merge(pairs[["id1", "id2", "king", "ibs0", "degree"]], on=["id1", "id2"]).to_string(index=False))

# ---- figure 2: KING kinship against opposite homozygotes, and GRM against KING ----------------
show = (pairs.king > 0.02) | is_planted | (np.arange(len(pairs)) % 20 == 0)
k = pairs[show]
GROUPS = [("unrelated pair", lambda x: x.planted == "", "rgba(82,81,78,0.35)", 4),
          ("planted: duplicate", lambda x: x.planted == "duplicate", COLORS["magenta"], 10),
          ("planted: parent-offspring", lambda x: x.planted == "parent-offspring", COLORS["orange"], 10),
          ("planted: full siblings", lambda x: x.planted == "full siblings", COLORS["green"], 10),
          ("planted: 2nd degree", lambda x: x.planted.isin(["grandparent", "aunt or uncle"]), COLORS["yellow"], 10)]
f2 = go.Figure()
for name, sel, col, size in GROUPS:
    kk = k[sel(k)]
    if name == "unrelated pair":
        kk = kk.assign(**{"_c": np.where(kk.pop1 != kk.pop2, "rgba(82,81,78,0.35)",
                                         np.where(kk.pop1 == "YRI", "rgba(27,175,122,0.55)", "rgba(42,120,214,0.45)"))})
        col = kk._c
    text = kk.id1 + " and " + kk.id2 + " (" + kk.pop1 + ", " + kk.pop2 + ")<br>" + np.where(kk.planted == "", kk.degree, kk.planted)
    f2.add_trace(go.Scatter(x=kk.ibs0, y=kk.king, mode="markers", name=name, legendgroup=name, xaxis="x", yaxis="y",
                            marker=dict(color=col, size=size), text=text,
                            hovertemplate="%{text}<br>KING %{y:.3f}, opposite homozygotes %{x:.3f}<extra></extra>"))
    f2.add_trace(go.Scatter(x=kk.king, y=kk.grm, mode="markers", name=name, legendgroup=name, showlegend=False,
                            xaxis="x2", yaxis="y2", marker=dict(color=col, size=size), text=text,
                            hovertemplate="%{text}<br>KING %{x:.3f}, GRM %{y:.3f}<extra></extra>"))
for nm, col in [("both European", "rgba(42,120,214,0.6)"), ("both Yoruba", "rgba(27,175,122,0.7)")]:
    f2.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=nm, marker=dict(color=col, size=7)))
cut_lines = [dict(type="line", xref="x domain", yref="y", x0=0, x1=1, y0=c, y1=c, line=dict(color=INK2, dash="dot", width=1)) for c in CUTS]
cut_lines += [dict(type="line", xref="x2", yref="y2", x0=-0.1, x1=0.55, y0=-0.1, y1=0.55, line=dict(color=INK2, dash="dash", width=1))]
labels = [dict(text=lab, x=1, y=c, xref="x domain", yref="y", xanchor="right", yanchor="bottom", showarrow=False,
               font=dict(size=10, color=INK2)) for lab, c in zip(["3rd", "2nd", "1st", "duplicate"], CUTS)]
f2.update_layout(**base_layout(legend=dict(orientation="h", y=-0.18),
    xaxis=dict(domain=[0, 0.46], title="share of variants with opposite homozygotes", gridcolor=LINE, zeroline=False),
    yaxis=dict(title="KING-robust kinship", gridcolor=LINE, zeroline=False),
    xaxis2=dict(domain=[0.56, 1], title="KING-robust kinship", gridcolor=LINE, zeroline=False, anchor="y2"),
    yaxis2=dict(title="GRM kinship, pooled frequencies", gridcolor=LINE, zeroline=False, anchor="x2"),
    shapes=cut_lines,
    annotations=labels + [
        dict(text="Who is related?", x=0, y=1.08, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14)),
        dict(text="Two ways to measure it", x=0.56, y=1.08, xref="paper", yref="paper", xanchor="left", showarrow=False, font=dict(size=14))]))
save_figure(f2, f"{OUT}/fig2-relatives.html")
