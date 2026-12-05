#!/usr/bin/env python
"""Post 1.2, step 4: genotype QC of the messy chip from step 3, one check at a time, in the usual
order, and a scorecard against what was planted.
  1  variants with call rate < 95% (a loose first pass, so bad variants don't sink good people)
  2  people with call rate < 98%
  3  variants with call rate < 98%
  4  sex check: chromosome X heterozygosity (F) against the recorded sex
  5  heterozygosity outliers (mean +- 3 SD), within each ancestry
  6  Hardy-Weinberg in controls, within each ancestry, p < 1e-6
  7  Hardy-Weinberg in cases, within each ancestry, p < 1e-10
  8  call rate that differs between cases and controls, p < 1e-5
  9  minor allele frequency < 1%
Also how two tempting shortcuts would do: one heterozygosity rule for everyone, and
Hardy-Weinberg on everyone at once.
  OUT/qc_steps.tsv, qc_shortcuts.tsv, qc_people.tsv, qc_variants.tsv.gz, qc_planted.tsv
  OUT/qc/keep_people.txt, OUT/qc/keep_variants.txt   (for plink2 --keep / --extract)
  OUT/fig2-missingness.html, fig3-people.html, fig4-hwe.html
Needs plink2 on the PATH (for the Hardy-Weinberg tests).
Usage: python posts/1.2-genotype-qc/04_qc.py data results/post-1.2
R twin: 04_qc.R (same tables).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.stats import hypergeom

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
CH, Q = f"{OUT}/chip", f"{OUT}/qc"
os.makedirs(Q, exist_ok=True)
VAR_CALL_LOOSE, PERSON_CALL, VAR_CALL = 0.95, 0.98, 0.98
FEMALE_MAX_F, MALE_MIN_F = 0.2, 0.8
HET_SD = 3
HWE_CONTROLS, HWE_CASES = 1e-6, 1e-10
DIFF_MISS = 1e-5
MAF_MIN = 0.01

fam = pd.read_csv(f"{CH}/raw.fam", sep=r"\s+", header=None)
bim = pd.read_csv(f"{CH}/raw.bim", sep="\t", header=None, dtype={0: str})
ids = fam[1].tolist()
n, m = len(ids), len(bim)
truth_s = pd.read_csv(f"{OUT}/planted_samples.tsv", sep="\t").set_index("sample").loc[ids].reset_index()
truth_v = pd.read_csv(f"{OUT}/planted_variants.tsv", sep="\t")
vplant = bim[1].map(truth_v.set_index("id").problem).fillna("none").to_numpy()
anc = pd.read_csv(f"{D}/cohort/samples.tsv", sep="\t").set_index("sample").loc[ids, "superpopulation"].to_numpy()
case = pd.read_csv(f"{D}/cohort/clinical/clinical.tsv", sep="\t").set_index("sample").loc[ids, "disease"].to_numpy() == 1
recorded = np.where(fam[4] == 1, "male", "female")
isx = bim[0].isin(["X", "23"]).to_numpy()

g = sg.read_bed(f"{CH}/raw", n=n)              # variants x people, A1 counts, NaN = failed call
called = ~np.isnan(g)
removed_p = np.zeros(n, dtype=int)             # step at which each was removed (0 = kept)
removed_v = np.zeros(m, dtype=int)
keep_p = lambda: removed_p == 0               # noqa: E731
keep_v = lambda: removed_v == 0               # noqa: E731

# 1-3: call rates
cr_v_all = called.mean(1)
removed_v[cr_v_all < VAR_CALL_LOOSE] = 1
cr_p = called[keep_v()].mean(0)
removed_p[cr_p < PERSON_CALL] = 2
cr_v = called[:, keep_p()].mean(1)
removed_v[keep_v() & (cr_v < VAR_CALL)] = 3

# heterozygosity (share of a person's calls that are heterozygous) and chromosome X F, with
# allele frequencies from the person's own ancestry
ga = g[keep_v() & ~isx]
het_rate = (ga == 1).sum(0) / (~np.isnan(ga)).sum(0)
x_f = np.full(n, np.nan)
for a in sorted(set(anc)):
    s = (anc == a) & keep_p()
    gx = g[keep_v() & isx][:, s]
    p = np.nanmean(gx, 1) / 2
    e = (2 * p * (1 - p))[:, None] * ~np.isnan(gx)
    x_f[s] = 1 - (gx == 1).sum(0) / e.sum(0)
# 4: sex check
x_sex = np.where(x_f < FEMALE_MAX_F, "female", np.where(x_f > MALE_MIN_F, "male", "unclear"))
sex_flag = keep_p() & (((recorded == "female") & (x_f > MALE_MIN_F)) | ((recorded == "male") & (x_f < FEMALE_MAX_F)))
removed_p[sex_flag] = 4


# 5: heterozygosity outliers within ancestry (and, for comparison, with one rule for everyone)
def band(s):
    mu, sdv = het_rate[s].mean(), het_rate[s].std(ddof=1)
    return mu - HET_SD * sdv, mu + HET_SD * sdv


het_lo, het_hi = np.full(n, np.nan), np.full(n, np.nan)
for a in sorted(set(anc)):
    lo, hi = band((anc == a) & keep_p())
    het_lo[anc == a], het_hi[anc == a] = lo, hi
het_flag = keep_p() & ((het_rate < het_lo) | (het_rate > het_hi))
pooled = band(keep_p())
het_flag_pooled = keep_p() & ((het_rate < pooled[0]) | (het_rate > pooled[1]))
removed_p[het_flag] = 5


# 6-7: Hardy-Weinberg exact tests by plink2, in each ancestry x status group, on the people kept
def hardy(people, tag):
    pf, vf = f"{Q}/{tag}.keep", f"{Q}/hwe.extract"
    pd.DataFrame({0: 0, 1: np.array(ids)[people]}).to_csv(pf, sep="\t", header=False, index=False)
    bim.loc[keep_v() & ~isx, 1].to_csv(vf, header=False, index=False)
    subprocess.run(["plink2", "--silent", "--bfile", f"{CH}/raw", "--keep", pf, "--extract", vf,
                    "--hardy", "--out", f"{Q}/{tag}"], check=True)
    h = pd.read_csv(f"{Q}/{tag}.hardy", sep="\t")
    for f in [pf, f"{Q}/{tag}.hardy", f"{Q}/{tag}.log"]:
        os.remove(f)
    return bim[1].map(h.set_index("ID").P).to_numpy(float)


hwe = {}
for a in sorted(set(anc)):
    for st in ["controls", "cases"]:
        hwe[f"{a} {st}"] = hardy(keep_p() & (anc == a) & (case == (st == "cases")), f"hwe_{a}_{st}")
hwe_everyone = hardy(keep_p(), "hwe_everyone")


def min_p(suffix):
    with np.errstate(all="ignore"):
        x = np.vstack([v for k, v in hwe.items() if k.endswith(suffix)])
        out = np.nanmin(np.where(np.isnan(x), np.inf, x), axis=0)
    return np.where(np.isinf(out), np.nan, out)


hwe_controls, hwe_cases = min_p("controls"), min_p("cases")
removed_v[keep_v() & ~isx & (hwe_controls < HWE_CONTROLS)] = 6
removed_v[keep_v() & ~isx & (hwe_cases < HWE_CASES)] = 7


# 8: does the call rate differ between cases and controls? Fisher's exact test (two-sided)
def fisher_p(x, t, n1, N):
    """x failed calls among n1 cases, t failed calls among all N people."""
    key = pd.Series(list(zip(x, t)))
    uniq = key.drop_duplicates()
    pu = {}
    for xi, ti in uniq:
        lo, hi = max(0, ti - (N - n1)), min(ti, n1)
        d = hypergeom.pmf(np.arange(lo, hi + 1), N, ti, n1)
        pu[(xi, ti)] = min(1.0, d[d <= hypergeom.pmf(xi, N, ti, n1) * (1 + 1e-7)].sum())
    return key.map(pu).to_numpy(float)


kp = keep_p()
miss_cases = (~called[:, kp & case]).sum(1)
miss_all = (~called[:, kp]).sum(1)
diff_miss = fisher_p(miss_cases, miss_all, int((kp & case).sum()), int(kp.sum()))
removed_v[keep_v() & (diff_miss < DIFF_MISS)] = 8
# 9: minor allele frequency
af = np.nansum(g[:, kp], 1) / (2 * called[:, kp].sum(1))
maf = np.minimum(af, 1 - af)
removed_v[keep_v() & (maf < MAF_MIN)] = 9

# ---- tables -----------------------------------------------------------------------------------
steps = pd.DataFrame({"step": range(1, 10),
    "check": ["variant call rate below 95%", "person call rate below 98%", "variant call rate below 98%",
              "sex check (chromosome X)", "heterozygosity outlier, within ancestry",
              "Hardy-Weinberg in controls, p < 1e-6", "Hardy-Weinberg in cases, p < 1e-10",
              "call rate differs in cases and controls, p < 1e-5", "minor allele frequency below 1%"],
    "unit": ["variants", "people", "variants", "people", "people", "variants", "variants", "variants", "variants"]})
tp, tv = truth_s.problem.to_numpy() != "none", vplant != "none"
rem = lambda s, u: (removed_p == s) if u == "people" else (removed_v == s)            # noqa: E731
steps["removed"] = [int(rem(s, u).sum()) for s, u in zip(steps.step, steps.unit)]
steps["planted"] = [int((rem(s, u) & (tp if u == "people" else tv)).sum()) for s, u in zip(steps.step, steps.unit)]
steps["innocent"] = steps.removed - steps.planted
steps["left"] = [int(((removed_p == 0) | (removed_p > s)).sum()) if u == "people" else
                 int(((removed_v == 0) | (removed_v > s)).sum()) for s, u in zip(steps.step, steps.unit)]
sg.write_tsv(steps, f"{OUT}/qc_steps.tsv")

reach6 = (removed_v == 0) | (removed_v >= 6)                  # variants that reached step 6
contam = truth_s.problem.to_numpy() == "contaminated"
f_all = reach6 & ~isx & (hwe_everyone < HWE_CONTROLS)
f_ctl = reach6 & ~isx & (hwe_controls < HWE_CONTROLS)
shortcuts = pd.DataFrame({
    "shortcut": ["one heterozygosity rule for everyone (mean +- 3 SD)", "the within-ancestry rule (step 5)",
                 "Hardy-Weinberg on everyone at once, p < 1e-6", "Hardy-Weinberg in controls within ancestry (step 6)"],
    "unit": ["people", "people", "variants", "variants"],
    "flagged": [int(het_flag_pooled.sum()), int(het_flag.sum()), int(f_all.sum()), int(f_ctl.sum())],
    "planted": [int((het_flag_pooled & contam).sum()), int((het_flag & contam).sum()),
                int((f_all & tv).sum()), int((f_ctl & tv).sum())]})
shortcuts["innocent"] = shortcuts.flagged - shortcuts.planted
sg.write_tsv(shortcuts, f"{OUT}/qc_shortcuts.tsv")

na_int = lambda x: pd.array(np.where(x == 0, None, x), dtype="Int64")                 # noqa: E731
people = pd.DataFrame({"sample": ids, "superpopulation": anc, "disease": case.astype(int), "recorded_sex": recorded,
                       "call_rate": cr_p.round(6), "het_rate": het_rate.round(6), "het_low": het_lo.round(6),
                       "het_high": het_hi.round(6), "x_f": np.round(x_f, 6), "x_sex": np.where(np.isnan(x_f), None, x_sex.astype(object)),
                       "removed_at": na_int(removed_p), "planted": truth_s.problem})
sg.write_tsv(people, f"{OUT}/qc_people.tsv")


def r6(x):
    """Six significant digits, as signif(x, 6) in R."""
    x = np.asarray(x, float)
    return np.array([float(f"{v:.6g}") if not np.isnan(v) else np.nan for v in x])


variants = pd.DataFrame({"id": bim[1], "chr": bim[0], "pos": bim[3], "call_rate": cr_v_all.round(6),
                         "hwe_everyone": r6(hwe_everyone), "hwe_controls": r6(hwe_controls), "hwe_cases": r6(hwe_cases),
                         "hwe_eur_controls": r6(hwe["EUR controls"]), "hwe_eur_cases": r6(hwe["EUR cases"]),
                         "diff_miss": r6(diff_miss), "maf": maf.round(6), "removed_at": na_int(removed_v), "planted": vplant})
sg.write_tsv(variants, f"{OUT}/qc_variants.tsv.gz")
pl = pd.concat([pd.DataFrame({"unit": "people", "problem": truth_s.problem, "step": removed_p}),
                pd.DataFrame({"unit": "variants", "problem": vplant, "step": removed_v})])
pl = pl[pl.problem != "none"]
planted = (pl.groupby(["unit", "problem"], sort=True)
             .apply(lambda d: pd.Series({"planted": len(d), "caught": int((d.step > 0).sum()),
                                         "caught_at": ",".join(str(s) for s in sorted(set(d.step[d.step > 0])))}),
                    include_groups=False).reset_index())
sg.write_tsv(planted, f"{OUT}/qc_planted.tsv")
pd.DataFrame({0: 0, 1: np.array(ids)[keep_p()]}).to_csv(f"{Q}/keep_people.txt", sep="\t", header=False, index=False)
bim.loc[keep_v(), 1].to_csv(f"{Q}/keep_variants.txt", header=False, index=False)
print(steps.to_string(index=False))
print(shortcuts.to_string(index=False))
print(planted.to_string(index=False))
print(f"after QC: {keep_p().sum()} of {n} people, {keep_v().sum()} of {m} variants")

# ---- figures ----------------------------------------------------------------------------------
GREY = "rgba(120,120,120,0.55)"
pp = people.sort_values("call_rate", kind="stable").reset_index(drop=True)
pp["rank"] = np.arange(1, n + 1)
low = (pp.planted == "low_dna").to_numpy()
f2 = go.Figure()
for k, name, col, size in [(~low, "person", GREY, 5), (low, "planted: poor DNA", COLORS["orange"], 9)]:
    f2.add_trace(go.Scatter(x=pp["rank"][k], y=100 * pp.call_rate[k], mode="markers", name=name, xaxis="x", yaxis="y",
                            marker=dict(color=col, size=size), text=pp["sample"][k],
                            hovertemplate="%{text}<br>call rate %{y:.2f}%<extra></extra>"))
brk = np.round(np.arange(0.70, 1.0001, 0.005), 3)
cnt = lambda x: np.histogram(np.maximum(x, 0.70), bins=brk)[0]                       # noqa: E731
mid = 100 * (brk[1:] + brk[:-1]) / 2
f2.add_trace(go.Bar(x=mid, y=cnt(cr_v_all[~tv]), name="variant", xaxis="x2", yaxis="y2", marker=dict(color=GREY),
                    hovertemplate="call rate %{x:.2f}%<br>%{y} variants<extra></extra>"))
f2.add_trace(go.Bar(x=mid, y=cnt(cr_v_all[tv]), name="planted: bad probe", xaxis="x2", yaxis="y2",
                    marker=dict(color=COLORS["orange"]), hovertemplate="call rate %{x:.2f}%<br>%{y} planted variants<extra></extra>"))
dot = dict(dash="dot", color=INK2)
f2.update_layout(**base_layout(barmode="stack", bargap=0.05,
    xaxis=dict(domain=[0, 0.42], title="people, from worst to best", zeroline=False, showgrid=False),
    yaxis=dict(title="call rate (%)", gridcolor=LINE),
    xaxis2=dict(domain=[0.55, 1], anchor="y2", title="variant call rate (%)", range=[70, 100.3]),
    yaxis2=dict(anchor="x2", type="log", dtick=1, title="variants", gridcolor=LINE),
    shapes=[dict(type="line", xref="x domain", yref="y", x0=0, x1=1, y0=98, y1=98, line=dot),
            dict(type="line", xref="x2", yref="y2 domain", x0=95, x1=95, y0=0, y1=1, line=dot),
            dict(type="line", xref="x2", yref="y2 domain", x0=98, x1=98, y0=0, y1=1, line=dot)],
    annotations=[dict(text="People", x=0.21, y=1.08, xref="paper", yref="paper", showarrow=False, font=dict(size=14)),
                 dict(text="Variants", x=0.775, y=1.08, xref="paper", yref="paper", showarrow=False, font=dict(size=14))],
    legend=dict(orientation="h", y=-0.2)))
save_figure(f2, f"{OUT}/fig2-missingness.html")

# figure 3: heterozygosity, and the sex check
f3 = go.Figure()
ac = {"EUR": COLORS["blue"], "AFR": COLORS["aqua"]}
an = {"EUR": "European", "AFR": "Yoruba"}
st = people[people.het_rate.notna()]
for a in ac:
    s = st[st.superpopulation == a]
    f3.add_trace(go.Scatter(x=100 * s.call_rate, y=100 * s.het_rate, mode="markers", name=an[a], xaxis="x", yaxis="y",
                            marker=dict(color=ac[a], size=6, opacity=0.7), text=s["sample"] + " (" + s.planted + ")",
                            hovertemplate="%{text}<br>call rate %{x:.2f}%<br>heterozygous %{y:.2f}%<extra></extra>"))
s = st[st.planted == "contaminated"]
ring = lambda: dict(color="rgba(0,0,0,0)", size=15, line=dict(color=COLORS["orange"], width=2))   # noqa: E731
f3.add_trace(go.Scatter(x=100 * s.call_rate, y=100 * s.het_rate, mode="markers", name="planted: contaminated",
                        xaxis="x", yaxis="y", marker=ring(), hoverinfo="skip"))
bands = people[["superpopulation", "het_low", "het_high"]].drop_duplicates()
shp = []
for a in ac:
    b = bands[bands.superpopulation == a].iloc[0]
    shp.append(dict(type="rect", xref="x domain", yref="y", x0=0, x1=1, y0=100 * b.het_low, y1=100 * b.het_high,
                    fillcolor=ac[a], opacity=0.10, line=dict(width=0), layer="below"))
for y in pooled:
    shp.append(dict(type="line", xref="x domain", yref="y", x0=0, x1=1, y0=100 * y, y1=100 * y, line=dict(dash="dash", color=INK2)))
sx = people[people.x_f.notna()].reset_index(drop=True)
sx["xpos"] = np.where(sx.recorded_sex == "female", 0, 1) + (sg.det_unif(11, np.arange(1, len(sx) + 1)) - 0.5) * 0.5
for sxn, col in [("female", COLORS["magenta"]), ("male", COLORS["blue"])]:
    k = sx[sx.recorded_sex == sxn]
    f3.add_trace(go.Scatter(x=k.xpos, y=k.x_f, mode="markers", name=f"recorded {sxn}", xaxis="x2", yaxis="y2",
                            marker=dict(color=col, size=6, opacity=0.6), text=k["sample"] + " (" + k.planted + ")",
                            hovertemplate="%{text}<br>X F = %{y:.2f}<extra></extra>"))
bad = sx[sx.removed_at == 4]
f3.add_trace(go.Scatter(x=bad.xpos, y=bad.x_f, mode="markers", name="sex check fails", xaxis="x2", yaxis="y2",
                        marker=ring(), hoverinfo="skip"))
for y in [FEMALE_MAX_F, MALE_MIN_F]:
    shp.append(dict(type="line", xref="x2 domain", yref="y2", x0=0, x1=1, y0=y, y1=y, line=dot))
f3.update_layout(**base_layout(shapes=shp,
    xaxis=dict(domain=[0, 0.55], title="call rate (%)", gridcolor=LINE),
    yaxis=dict(title="heterozygous calls (%)", gridcolor=LINE),
    xaxis2=dict(domain=[0.68, 1], anchor="y2", tickvals=[0, 1], ticktext=["recorded female", "recorded male"], range=[-0.6, 1.6]),
    yaxis2=dict(anchor="x2", title="chromosome X inbreeding F", gridcolor=LINE),
    annotations=[dict(text="Heterozygosity", x=0.275, y=1.08, xref="paper", yref="paper", showarrow=False, font=dict(size=14)),
                 dict(text="Sex check", x=0.84, y=1.08, xref="paper", yref="paper", showarrow=False, font=dict(size=14))],
    legend=dict(orientation="h", y=-0.2)))
save_figure(f3, f"{OUT}/fig3-people.html")


# figure 4: Hardy-Weinberg QQ plots (all points with p < 0.01, every 100th of the rest)
def qq(p, plant):
    ok = ~np.isnan(p)
    p, plant = p[ok], plant[ok]
    o = np.argsort(p, kind="stable")
    p, plant = p[o], plant[o]
    i = np.arange(1, len(p) + 1)
    d = pd.DataFrame({"e": np.round(-np.log10(i / (len(p) + 1)), 3), "y": np.round(-np.log10(np.maximum(p, 1e-300)), 3), "plant": plant})
    return d[(p < 0.01) | (i % 100 == 0)]


panels = [(hwe_everyone, "Everyone together"), (hwe["EUR controls"], "European controls"), (hwe["EUR cases"], "European cases")]
f4 = go.Figure()
ann = []
for i, (p, title) in enumerate(panels, start=1):
    d = qq(np.where(reach6 & ~isx, p, np.nan), vplant)
    xa, ya = ("x", "y") if i == 1 else (f"x{i}", f"y{i}")
    for planted_ in [True, False]:            # planted first, so the ordinary variants sit on top
        k = d[(d.plant != "none") == planted_]
        f4.add_trace(go.Scatter(x=k.e, y=k.y, mode="markers", xaxis=xa, yaxis=ya, showlegend=i == 1,
                                name="planted bad probe" if planted_ else "variant", legendgroup="p" if planted_ else "v",
                                marker=dict(color=COLORS["orange"] if planted_ else GREY, size=6 if planted_ else 4),
                                text=k.plant, hovertemplate="expected %{x:.1f}<br>observed %{y:.1f}<br>%{text}<extra></extra>"))
    mx = d.e.max()
    f4.add_trace(go.Scatter(x=[0, mx], y=[0, mx], mode="lines", xaxis=xa, yaxis=ya, showlegend=False,
                            line=dict(color=LINE, dash="dot"), hoverinfo="skip"))
    ann.append(dict(text=title, x=(i - 0.5) / 3, y=1.08, xref="paper", yref="paper", showarrow=False, font=dict(size=14)))
f4.update_layout(**base_layout(annotations=ann, legend=dict(orientation="h", y=-0.22),
    xaxis=dict(domain=[0, 0.28], title="expected -log10 p", gridcolor=LINE),
    yaxis=dict(title="observed -log10 p", gridcolor=LINE),
    xaxis2=dict(domain=[0.36, 0.64], anchor="y2", title="expected -log10 p", gridcolor=LINE),
    yaxis2=dict(anchor="x2", gridcolor=LINE),
    xaxis3=dict(domain=[0.72, 1], anchor="y3", title="expected -log10 p", gridcolor=LINE),
    yaxis3=dict(anchor="x3", gridcolor=LINE)))
save_figure(f4, f"{OUT}/fig4-hwe.html")
