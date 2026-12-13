#!/usr/bin/env python
"""Post 1.3, step 4: the payoff. A trait whose average differs between populations, one real
causal variant, and a genome-wide scan with and without corrections for ancestry.

The trait, for the unrelated people only:
  y = population shift + b * x + e
  population shift: Yoruba +1.0, Finnish +0.5, Tuscan -0.5, others 0 (diet, climate, measurement:
    anything that differs between populations and is not genetic)
  x: one causal variant, standardised; picked (det_unif stream 401) among pruned variants that
    are common in both Europeans and Yoruba with nearly the same frequency (MAF >= 0.25, frequency
    difference < 0.02), so that it is not itself confounded; b makes it explain 10% of the variance
  e: normal noise, variance 1 (Box-Muller from det_unif streams 402 and 403)
The scans (plink2 --glm, linear, every genome-wide variant with MAF >= 5% among the unrelated):
  no correction; PC1, PC1-2, PC1-3, PC1-5, PC1-10; the population labels; and genomic control
  (no correction, every test statistic divided by lambda).
Outputs
  OUT/causal.tsv               the causal variant
  OUT/trait.tsv                the trait, and its parts, for each unrelated person
  OUT/confounding_models.tsv   for each scan: lambda, genome-wide hits, false hits (more than 1 Mb
                               from the causal variant), false loci, and the causal variant's -log10 p
  OUT/fig3-lambda.html, OUT/fig4-manhattan.html
Needs plink2 on the PATH. Usage: python posts/1.3-population-structure/04_confounding.py data results/post-1.3
R twin: 04_confounding.R (same tables).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.stats import chi2

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
C = f"{D}/cohort/genotypes/genome/cohort"
G = f"{OUT}/gwas"
os.makedirs(G, exist_ok=True)
SHIFT = {"YRI": 1.0, "FIN": 0.5, "TSI": -0.5}
H2_CAUSAL = 0.10
GWS = 5e-8
WINDOW = 1_000_000
BLOCK = 20000
MODELS = [("none", "no correction", []), ("pc1", "PC1", ["PC1"]), ("pc2", "PC1-2", ["PC1", "PC2"]),
          ("pc3", "PC1-3", [f"PC{j}" for j in range(1, 4)]), ("pc5", "PC1-5", [f"PC{j}" for j in range(1, 6)]),
          ("pc10", "PC1-10", [f"PC{j}" for j in range(1, 11)]),
          ("pop", "population labels", ["pop_FIN", "pop_GBR", "pop_TSI", "pop_YRI"])]

fam = pd.read_csv(f"{OUT}/pruned.fam", sep=r"\s+", header=None, dtype=str)
ids = fam[1].tolist()
n = len(ids)
info = pd.read_csv(f"{D}/cohort/samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[ids]
pop = info.population.to_numpy()
keep = set(open(f"{OUT}/keep_unrelated.txt").read().split())
train = np.array([x in keep for x in ids])
bim = pd.read_csv(f"{OUT}/pruned.bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"])
m = len(bim)

# ---- the causal variant -----------------------------------------------------------------------
eur, yri = train & (pop != "YRI"), train & (pop == "YRI")
f_eur, f_yri = np.empty(m), np.empty(m)
for i in range(0, m, BLOCK):
    g = sg.read_bed(f"{OUT}/pruned", start=i, stop=min(m, i + BLOCK), n=n)
    f_eur[i:i + BLOCK] = np.nanmean(g[:, eur], 1) / 2
    f_yri[i:i + BLOCK] = np.nanmean(g[:, yri], 1) / 2
common = lambda f: (f >= 0.25) & (f <= 0.75)            # noqa: E731
cand = np.where(common(f_eur) & common(f_yri) & (np.abs(f_eur - f_yri) < 0.02))[0]
k = cand[np.argmin(sg.det_unif(401, cand + 1))]
x = sg.read_bed(f"{OUT}/pruned", start=k, stop=k + 1, n=n)[0][train]
x = np.where(np.isnan(x), np.nanmean(x), x)
x = (x - x.mean()) / x.std()

# ---- the trait ----------------------------------------------------------------------------------
idx = np.where(train)[0] + 1
shift = np.array([SHIFT.get(q, 0.0) for q in pop[train]])
e = np.sqrt(-2 * np.log(sg.det_unif(402, idx))) * np.cos(2 * np.pi * sg.det_unif(403, idx))
b = np.sqrt(H2_CAUSAL * (shift.var() + 1) / (1 - H2_CAUSAL))
y = shift + b * x + e
causal = bim.iloc[[k]][["id", "chr", "pos", "a1"]].assign(
    freq_eur=f_eur[k], freq_yri=f_yri[k], candidates=len(cand), beta_per_sd=b,
    variance_share=(b * x).var() / y.var())
sg.write_tsv(causal, f"{OUT}/causal.tsv")
trait = pd.DataFrame({"sample": np.array(ids)[train], "population": pop[train], "shift": shift,
                      "causal_part": b * x, "noise": e, "trait": y})
sg.write_tsv(trait, f"{OUT}/trait.tsv")
print(causal.to_string(index=False))
print(trait.groupby("population", sort=False).trait.mean().round(3).to_string())

# ---- the scans ----------------------------------------------------------------------------------
pcs = pd.read_csv(f"{OUT}/pcs.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[trait["sample"]]
cov = pd.DataFrame({"#IID": trait["sample"].to_numpy(), "trait": y})
for j in range(1, 11):
    cov[f"PC{j}"] = pcs[f"PC{j}"].to_numpy()
for q in ["FIN", "GBR", "TSI", "YRI"]:
    cov[f"pop_{q}"] = (trait.population == q).astype(int).to_numpy()
cov.to_csv(f"{G}/pheno_covar.tsv", sep="\t", index=False)
with open(f"{G}/keep.txt", "w") as fh:
    fh.write("\n".join(trait["sample"]) + "\n")


def scan(tag, covars):
    extra = ["--covar", f"{G}/pheno_covar.tsv", "--covar-name", *covars, "--covar-variance-standardize",
             "--glm", "hide-covar", "cols=chrom,pos,p"] if covars else ["--glm", "allow-no-covars", "cols=chrom,pos,p"]
    subprocess.run(["plink2", "--silent", "--threads", os.environ.get("THREADS", "2"), "--pfile", C,
                    "--keep", f"{G}/keep.txt", "--maf", "0.05", "--pheno", f"{G}/pheno_covar.tsv",
                    "--pheno-name", "trait", *extra, "--out", f"{G}/{tag}"], check=True)
    f = f"{G}/{tag}.trait.glm.linear"
    r = pd.read_csv(f, sep="\t", usecols=["#CHROM", "POS", "ID", "P"])
    os.remove(f)
    r = r[r.P.notna()].rename(columns={"#CHROM": "chr", "POS": "pos", "ID": "id", "P": "p"})
    r["chr"] = r.chr.astype(str).str.removeprefix("chr")     # plink2 may write 1 or chr1
    return r.reset_index(drop=True)


def loci(chrom, pos):
    """Count of groups of hits, a new group wherever the gap to the previous hit exceeds 1 Mb."""
    if not len(pos):
        return 0
    o = np.lexsort((pos, chrom))
    c, p = np.asarray(chrom)[o], np.asarray(pos)[o]
    return int(1 + np.sum((c[1:] != c[:-1]) | (p[1:] - p[:-1] > WINDOW)))


cid, cpos = causal.id.iloc[0], int(causal.pos.iloc[0])
cchr = str(causal.chr.iloc[0]).removeprefix("chr")
rows, keepers = [], {}
for tag, label, covars in MODELS + [("gc", "genomic control", None)]:
    if tag == "gc":
        r = keepers["none"].copy()
        stat = chi2.isf(r.p, 1) / lam_none
        r["p"] = chi2.sf(stat, 1)
    else:
        r = scan(tag, covars)
    stat = chi2.isf(r.p, 1)
    lam = float(np.median(stat) / chi2.ppf(0.5, 1))
    if tag == "none":
        lam_none = lam
    near = (r.chr == cchr) & ((r.pos - cpos).abs() <= WINDOW)
    hit = r.p < GWS
    pc = r.p[r.id == cid]
    rows.append({"model": tag, "correction": label, "variants": len(r), "lambda": lam,
                 "hits": int(hit.sum()), "false_hits": int((hit & ~near).sum()),
                 "false_loci": loci(r.chr[hit & ~near].to_numpy(), r.pos[hit & ~near].to_numpy()),
                 "causal_mlog10p": float(-np.log10(pc.iloc[0])) if len(pc) else np.nan,
                 "causal_found": int((hit & near).any())})
    if tag in ("none", "pc10", "pop", "gc"):
        keepers[tag] = r
    print(rows[-1])
models = pd.DataFrame(rows)
sg.write_tsv(models, f"{OUT}/confounding_models.tsv")

# ---- figure 3: inflation and false hits as PCs are added; QQ plots -------------------------------
pcm = models[models.model.str.startswith("pc") | (models.model == "none")]
npc = [0, 1, 2, 3, 5, 10]
f3 = make_subplots(rows=1, cols=2, horizontal_spacing=0.12,
                   subplot_titles=("Adding principal components", "Observed against expected p"))
f3.add_trace(go.Scatter(x=npc, y=pcm["lambda"], mode="lines+markers", name="lambda (inflation)",
                        marker=dict(color=COLORS["blue"], size=8), line=dict(color=COLORS["blue"]),
                        hovertemplate="%{x} PCs: lambda %{y:.2f}<extra></extra>"), 1, 1)
f3.add_trace(go.Bar(x=npc, y=pcm.false_loci, name="false loci", yaxis="y3", marker=dict(color=COLORS["orange"], opacity=0.45),
                    hovertemplate="%{x} PCs: %{y} false loci<extra></extra>"), 1, 1)
for tag, name, col in [("none", "no correction", COLORS["orange"]), ("gc", "genomic control", COLORS["yellow"]),
                       ("pc10", "10 PCs", COLORS["blue"]), ("pop", "population labels", COLORS["aqua"])]:
    r = keepers[tag]
    obs = np.sort(-np.log10(r.p.to_numpy()))[::-1]
    exp_ = -np.log10((np.arange(1, len(obs) + 1) - 0.5) / len(obs))
    sel = (np.arange(len(obs)) < 2000) | (np.arange(len(obs)) % 500 == 0)
    f3.add_trace(go.Scattergl(x=exp_[sel], y=obs[sel], mode="markers", name=name, marker=dict(color=col, size=4),
                              hovertemplate=name + ": expected %{x:.2f}, observed %{y:.2f}<extra></extra>"), 1, 2)
top = float(-np.log10(keepers["none"].p.min()))
f3.add_trace(go.Scatter(x=[0, exp_[0]], y=[0, exp_[0]], mode="lines", showlegend=False, hoverinfo="skip",
                        line=dict(color=INK2, dash="dash", width=1)), 1, 2)
f3.update_layout(**base_layout(legend=dict(orientation="h", y=-0.2),
                               yaxis3=dict(overlaying="y", side="right", showgrid=False, title="false loci")))
f3.update_xaxes(gridcolor=LINE, zeroline=False)
f3.update_yaxes(gridcolor=LINE, zeroline=False)
f3.update_xaxes(title_text="principal components in the model", tickvals=npc, row=1, col=1)
f3.update_yaxes(title_text="lambda", row=1, col=1)
f3.update_xaxes(title_text="expected -log10 p", row=1, col=2)
f3.update_yaxes(title_text="observed -log10 p", range=[0, top * 1.05], row=1, col=2)
save_figure(f3, f"{OUT}/fig3-lambda.html")

# ---- figure 4: Manhattan plots, no correction against 10 PCs ------------------------------------
r0 = keepers["none"]
chroms = sorted(r0.chr.unique(), key=lambda c: int(c) if c.isdigit() else 99)
size = r0.groupby("chr").pos.max()
offset = pd.Series(np.concatenate([[0], np.cumsum(size.loc[chroms].to_numpy())[:-1]]), index=chroms)
mid = offset + size.loc[chroms] / 2
f4 = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.08,
                   subplot_titles=("No correction", "Ten principal components"))
for row, tag in [(1, "none"), (2, "pc10")]:
    r = keepers[tag]
    mlp = -np.log10(r.p.to_numpy())
    # millions of points will not fit in a web page: keep one variant per 2 Mb x 0.2 (-log10 p) cell,
    # which draws the same picture, and every variant near the causal one
    near = (r.chr == cchr).to_numpy() & (np.abs(r.pos.to_numpy() - cpos) <= WINDOW)
    cell = pd.DataFrame({"c": r.chr.to_numpy(), "x": r.pos.to_numpy() // 2_000_000, "y": np.round(mlp / 0.2)})
    sel = near | ~cell.duplicated().to_numpy()
    r, mlp, near = r[sel], mlp[sel], near[sel]
    gx = r.pos.to_numpy() + offset.loc[r.chr].to_numpy()
    odd = np.array([chroms.index(c) % 2 for c in r.chr])
    for sel2, col, name in [((odd == 0) & ~near, COLORS["blue"], "variant"), ((odd == 1) & ~near, "#6da7ec", "variant"),
                            (near, COLORS["orange"], "within 1 Mb of the causal variant")]:
        f4.add_trace(go.Scattergl(x=gx[sel2], y=mlp[sel2], mode="markers", name=name,
                                  showlegend=row == 1 and name != "variant" or (row == 1 and col == COLORS["blue"]),
                                  marker=dict(color=col, size=3 if name == "variant" else 6),
                                  text=r.id.to_numpy()[sel2], hovertemplate="%{text}<br>-log10 p %{y:.1f}<extra></extra>"), row, 1)
    f4.add_hline(y=-np.log10(GWS), line=dict(color=INK2, dash="dot", width=1), row=row, col=1)
f4.update_layout(**base_layout(legend=dict(orientation="h", y=-0.12), height=620))
f4.update_xaxes(tickvals=mid.to_numpy(), ticktext=chroms, gridcolor=LINE, zeroline=False)
f4.update_yaxes(title_text="-log10 p", gridcolor=LINE, zeroline=False)
save_figure(f4, f"{OUT}/fig4-manhattan.html")
print(models.to_string(index=False))
