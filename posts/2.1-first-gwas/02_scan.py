#!/usr/bin/env python
"""Post 2.1, step 2: now every variant.

Three genome-wide scans with plink2 --glm over every variant with MAF >= 5% among the people of
step 1:
  trait_pcs     trait_q, linear, adjusted for sex, age and PC1-10
  trait_nopcs   trait_q, linear, adjusted for sex and age only
  disease_pcs   disease, logistic (Firth regression where the logistic fit fails), sex, age, PC1-10
and, to show that plink2 does nothing magic, the same linear test written out by hand for every
variant on the chromosome of the L05 variant: first one least-squares fit per variant for the 200
variants nearest to it, then the whole chromosome at once with the same formula in matrix form
(assoc_stats() in lib/statgen.py). Both should agree with plink2 to the digits it prints.
Outputs
  OUT/scan_summary.tsv   for each scan: variants, lambda (genomic inflation), genome-wide hits
                         (p < 5e-8) and suggestive hits (p < 1e-5) and the loci they fall in, top variant
  OUT/hits.tsv           every variant with p < 1e-5 in each scan, and the teaching locus it sits in, if any
  OUT/locus_scan.tsv.gz  every tested variant in the teaching loci L01-L09 (scans with PCs), for step 3
  OUT/loop_vs_plink.tsv  the hand-written tests against plink2
  OUT/fig2-manhattan.html, OUT/fig3-qq.html
Needs plink2 on the PATH. Usage: python posts/2.1-first-gwas/02_scan.py data results/post-2.1
R twin: 02_scan.R (same tables).
"""
import math
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy import stats
from scipy.stats import chi2

sys.path.insert(0, "lib")
import statgen as sg  # noqa: E402
from figures import COLORS, INK2, LINE, base_layout, save_figure  # noqa: E402

D, OUT = sys.argv[1:3]
C = f"{D}/cohort/genotypes/genome/cohort"
G = f"{OUT}/gwas"
os.makedirs(G, exist_ok=True)
GWS, SUGG, MAF, WINDOW, BLOCK, N_LOOP = 5e-8, 1e-5, 0.05, 1_000_000, 20000, 200
THREADS = os.environ.get("THREADS", "2")

people = pd.read_csv(f"{OUT}/people.tsv", sep="\t", dtype={"sample": str})
pc_cols = [c for c in people.columns if c.startswith("PC") and c[2:].isdigit()]
loci = pd.read_csv(f"{D}/cohort/loci.tsv", sep="\t")
loci = loci[loci.locus != "L10"].reset_index(drop=True)          # L10 stays hidden for the capstone
loci["chr"] = loci.chr.astype(str).str.removeprefix("chr")
truth = pd.read_csv(f"{D}/truth/truth.tsv", sep="\t")
t = truth[(truth.scenario == "gwas_only") & (truth.endpoint == "trait_q")]
anchor = t.iloc[int(np.argmax(np.abs(t.endpoint_effect.to_numpy())))]
achr = str(anchor.chr).removeprefix("chr")

SCANS = {"trait_pcs": ("trait_q", ["male", "age"] + pc_cols, "trait: sex, age, 10 PCs"),
         "trait_nopcs": ("trait_q", ["male", "age"], "trait: sex and age only"),
         "disease_pcs": ("disease", ["male", "age"] + pc_cols, "disease: sex, age, 10 PCs")}

# plink2 reads case/control as 1 = control, 2 = case
pc = pd.DataFrame({"#IID": people["sample"], "trait_q": people.trait_q, "disease": people.disease + 1,
                   "male": people.male, "age": people.age})
for j in pc_cols:
    pc[j] = people[j]
pc.to_csv(f"{G}/pheno_covar.tsv", sep="\t", index=False)
with open(f"{G}/keep.txt", "w") as fh:
    fh.write("\n".join(people["sample"]) + "\n")


# ---- the scans -------------------------------------------------------------------------------------
# omit-ref: test the ALT allele (plink2's default A1 is the minor allele, which flips between variants)
def run_scan(tag):
    pheno, covars, _ = SCANS[tag]
    binary = pheno == "disease"
    glm = (["--glm", "firth-fallback", "hide-covar", "omit-ref", "cols=chrom,pos,ref,alt,a1freq,firth,nobs,beta,se,tz,p"]
           if binary else ["--glm", "hide-covar", "omit-ref", "cols=chrom,pos,ref,alt,a1freq,nobs,orbeta,se,tz,p"])
    subprocess.run(["plink2", "--silent", "--threads", THREADS, "--pfile", C, "--keep", f"{G}/keep.txt",
                    "--maf", str(MAF), "--pheno", f"{G}/pheno_covar.tsv", "--pheno-name", pheno,
                    "--covar", f"{G}/pheno_covar.tsv", "--covar-name", *covars, "--covar-variance-standardize",
                    *glm, "--out", f"{G}/{tag}"], check=True)
    f = f"{G}/{tag}.{pheno}." + ("glm.logistic.hybrid" if binary else "glm.linear")
    r = pd.read_csv(f, sep="\t", dtype={"#CHROM": str, "ID": str, "REF": str, "ALT": str, "A1": str})
    r = r.rename(columns={"#CHROM": "chr", "POS": "pos", "ID": "id", "REF": "ref", "ALT": "alt", "A1": "a1",
                          "A1_FREQ": "alt_freq", "OBS_CT": "n", "BETA": "beta", "SE": "se", "LOG(OR)_SE": "se",
                          "T_STAT": "stat", "Z_STAT": "stat", "P": "p"})
    if (r.a1 != r.alt).any():
        raise SystemExit(f"{tag}: plink2 tested a non-ALT allele")
    r = r[r.p.notna()][["chr", "pos", "id", "ref", "alt", "alt_freq", "n", "beta", "se", "stat", "p"]].copy()
    r["chr"] = r.chr.str.removeprefix("chr")
    r["mlog10p"] = -np.log10(r.p)
    os.remove(f)
    return r.reset_index(drop=True)


def in_locus(chrom, pos):
    """The teaching locus (L01-L09) each variant sits in, or ''."""
    chrom, pos = np.asarray(chrom), np.asarray(pos)
    out = np.full(len(pos), "", dtype=object)
    for L in loci.itertuples():
        out[(chrom == L.chr) & (pos >= L.start) & (pos <= L.end)] = L.locus
    return out


def count_loci(chrom, pos):
    """Groups of hits, a new group wherever the gap to the previous hit exceeds 1 Mb."""
    if not len(pos):
        return 0
    o = np.lexsort((np.asarray(pos), np.asarray(chrom)))
    c, p = np.asarray(chrom)[o], np.asarray(pos)[o]
    return int(1 + np.sum((c[1:] != c[:-1]) | (p[1:] - p[:-1] > WINDOW)))


def chr_num(x):
    return np.array([int(c) if str(c).isdigit() else 99 for c in x])


res, summ, hits, lscan = {}, [], [], []
for tag in SCANS:
    print("== scan", tag, flush=True)
    r = run_scan(tag)
    lam = float(np.median(chi2.isf(r.p, 1)) / chi2.ppf(0.5, 1))
    g, s = (r.p < GWS).to_numpy(), (r.p < SUGG).to_numpy()
    top = r.loc[r.mlog10p.idxmax()]
    summ.append({"scan": tag, "model": SCANS[tag][2], "people": int(r.n.max()), "variants": len(r), "lambda": lam,
                 "hits": int(g.sum()), "hit_loci": count_loci(r.chr[g], r.pos[g]),
                 "suggestive": int(s.sum()), "suggestive_loci": count_loci(r.chr[s], r.pos[s]),
                 "top_id": top.id, "top_mlog10p": top.mlog10p, "top_locus": in_locus([top.chr], [top.pos])[0]})
    h = r[s][["chr", "pos", "id", "ref", "alt", "alt_freq", "beta", "se", "mlog10p"]].copy()
    h.insert(0, "scan", tag)
    h["locus"] = in_locus(h.chr, h.pos)
    hits.append(h)
    if tag != "trait_nopcs":
        w = in_locus(r.chr, r.pos)
        x = r[w != ""][["chr", "pos", "id", "alt_freq", "beta", "se", "mlog10p"]].copy()
        x.insert(0, "locus", w[w != ""])
        x.insert(0, "scan", tag)
        lscan.append(x)
    res[tag] = r[["chr", "pos", "id", "alt", "beta", "se", "p", "mlog10p"]]
    print(summ[-1], flush=True)
summ = pd.DataFrame(summ)
sg.write_tsv(summ, f"{OUT}/scan_summary.tsv")
order = {k: i for i, k in enumerate(SCANS)}
hits = pd.concat(hits, ignore_index=True)
hits = hits.assign(_s=hits.scan.map(order), _c=chr_num(hits.chr)).sort_values(["_s", "_c", "pos", "id"]).drop(columns=["_s", "_c"])
sg.write_tsv(hits, f"{OUT}/hits.tsv")
lscan = pd.concat(lscan, ignore_index=True)
lscan = lscan.assign(_s=lscan.scan.map(order)).sort_values(["_s", "locus", "pos", "id"]).drop(columns="_s")
sg.write_tsv(lscan, f"{OUT}/locus_scan.tsv.gz")

# ---- the same test by hand, on the chromosome of the L05 variant -------------------------------------------
print("== by hand, chromosome", achr, flush=True)
sub = f"{G}/chr{achr}"
subprocess.run(["plink2", "--silent", "--threads", THREADS, "--pfile", C, "--keep", f"{G}/keep.txt",
                "--indiv-sort", "f", f"{G}/keep.txt", "--chr", achr, "--maf", str(MAF), "--make-bed", "--out", sub],
               check=True)
bim = pd.read_csv(f"{sub}.bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"],
                  dtype={0: str, 1: str, 4: str, 5: str})
pl = res["trait_pcs"].set_index("id").reindex(bim.id)
alt = pl.alt.to_numpy()
y = people.trait_q.to_numpy(float)
Xc = people[["male", "age"] + pc_cols].to_numpy(float)
X = np.column_stack([np.ones(len(y)), Xc])
df = len(y) - X.shape[1] - 1
n_ppl = len(y)


def t_mlog10p(t):
    return -(stats.t.logsf(np.abs(t), df) + math.log(2)) / math.log(10)


def oriented(start, stop):
    """Genotypes as ALT allele counts (rows start..stop-1); missing calls get the variant mean."""
    g = sg.read_bed(sub, start=start, stop=stop, n=n_ppl)
    flip = bim.a1.to_numpy()[start:stop] != alt[start:stop]
    g[flip] = 2 - g[flip]
    if np.isnan(g).any():
        g = np.where(np.isnan(g), np.nanmean(g, 1, keepdims=True), g)
    return g


# (a) one least-squares fit per variant, for the variants nearest the L05 variant
near = np.sort(np.argsort(np.abs(bim.pos.to_numpy() - anchor.pos), kind="stable")[:min(N_LOOP, len(bim))])
lo, hi = int(near.min()), int(near.max()) + 1
gl = oriented(lo, hi)
t0 = time.time()
loop = []
for i in range(gl.shape[0]):
    Xi = np.column_stack([np.ones(len(y)), gl[i], Xc])
    xtx_inv = np.linalg.inv(Xi.T @ Xi)
    b = xtx_inv @ Xi.T @ y
    s2 = np.sum((y - Xi @ b) ** 2) / (len(y) - Xi.shape[1])
    se = math.sqrt(s2 * xtx_inv[1, 1])
    loop.append({"id": bim.id.iloc[lo + i], "beta": b[1], "se": se, "stat": b[1] / se})
loop = pd.DataFrame(loop)
t_loop = time.time() - t0
# (b) the whole chromosome at once, in matrix form
t0 = time.time()
mat = []
for st in range(0, len(bim), BLOCK):
    en = min(len(bim), st + BLOCK)
    a = sg.assoc_stats(oriented(st, en), y, X)
    mat.append(pd.DataFrame({"id": bim.id.to_numpy()[st:en], "beta": a.beta.to_numpy(), "se": a.se.to_numpy(),
                             "stat": a.z.to_numpy()}))
mat = pd.concat(mat, ignore_index=True)
t_mat = time.time() - t0
print(f"  {len(loop)} least-squares fits: {t_loop:.1f} s; {len(mat)} variants in matrix form: {t_mat:.1f} s")


def compare(method, h):
    p = pl.reindex(h.id)
    ok = (h.se.notna().to_numpy() & p.se.notna().to_numpy())
    hb, hs, ht = h.beta.to_numpy()[ok], h.se.to_numpy()[ok], h.stat.to_numpy()[ok]
    pb, ps, pm = p.beta.to_numpy()[ok], p.se.to_numpy()[ok], p.mlog10p.to_numpy()[ok]
    a = h[h.id == anchor.variant_id]
    return {"method": method, "chr": achr, "variants": int(ok.sum()),
            "max_abs_beta_diff": float(np.max(np.abs(hb - pb))), "max_rel_se_diff": float(np.max(np.abs(hs - ps) / ps)),
            "max_abs_mlog10p_diff": float(np.max(np.abs(t_mlog10p(ht) - pm))),
            "anchor_beta": float(a.beta.iloc[0]) if len(a) else np.nan,
            "anchor_mlog10p": float(t_mlog10p(a.stat.to_numpy())[0]) if len(a) else np.nan}


pa = pl[pl.index == anchor.variant_id]
lvp = pd.DataFrame([{"method": "plink2", "chr": achr, "variants": int(pl.se.notna().sum()), "max_abs_beta_diff": 0.0,
                     "max_rel_se_diff": 0.0, "max_abs_mlog10p_diff": 0.0,
                     "anchor_beta": float(pa.beta.iloc[0]) if len(pa) else np.nan,
                     "anchor_mlog10p": float(pa.mlog10p.iloc[0]) if len(pa) else np.nan},
                    compare("one lm() per variant", loop), compare("matrix form", mat)])
sg.write_tsv(lvp, f"{OUT}/loop_vs_plink.tsv")
print(lvp.to_string(index=False))
for ext in (".bed", ".bim", ".fam"):
    os.remove(sub + ext)

# ---- figure 2: Manhattan plots, trait and disease -------------------------------------------------------------
r0 = res["trait_pcs"]
chroms = sorted(r0.chr.unique(), key=lambda c: int(c) if c.isdigit() else 99)
size = r0.groupby("chr").pos.max()
offset = pd.Series(np.concatenate([[0], np.cumsum(size.loc[chroms].to_numpy())[:-1]]), index=chroms)
mid = offset + size.loc[chroms] / 2
f2 = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.08,
                   subplot_titles=("The trait (linear regression)", "The disease (logistic regression)"))
for row, tag in [(1, "trait_pcs"), (2, "disease_pcs")]:
    r = res[tag]
    w = in_locus(r.chr, r.pos) != ""
    # millions of points will not fit in a web page: keep one variant per 2 Mb x 0.2 (-log10 p) cell,
    # which draws the same picture, and every variant in a teaching locus
    cell = pd.DataFrame({"c": r.chr.to_numpy(), "x": r.pos.to_numpy() // 2_000_000, "y": np.round(r.mlog10p.to_numpy() / 0.2)})
    sel = w | ~cell.duplicated().to_numpy()
    r, w = r[sel], w[sel]
    gx = r.pos.to_numpy() + offset.loc[r.chr].to_numpy()
    odd = np.array([chroms.index(c) % 2 for c in r.chr])
    for k, col, name, size_ in [((odd == 0) & ~w, COLORS["blue"], "variant", 3), ((odd == 1) & ~w, "#6da7ec", "variant", 3),
                                (w, COLORS["orange"], "in a teaching locus (L01 to L09)", 5)]:
        f2.add_trace(go.Scattergl(x=gx[k], y=r.mlog10p.to_numpy()[k], mode="markers", name=name,
                                  showlegend=row == 1 and col != "#6da7ec", marker=dict(color=col, size=size_),
                                  text=r.id.to_numpy()[k], hovertemplate="%{text}<br>-log10 p %{y:.1f}<extra></extra>"), row, 1)
    f2.add_hline(y=-np.log10(GWS), line=dict(color=INK2, dash="dot", width=1), row=row, col=1)
    f2.add_hline(y=-np.log10(SUGG), line=dict(color=INK2, dash="dash", width=1), row=row, col=1)
f2.update_layout(**base_layout(legend=dict(orientation="h", y=-0.12), height=620))
f2.update_xaxes(tickvals=mid.to_numpy(), ticktext=chroms, gridcolor=LINE, zeroline=False)
f2.update_yaxes(title_text="-log10 p", gridcolor=LINE, zeroline=False, rangemode="tozero")
save_figure(f2, f"{OUT}/fig2-manhattan.html")

# ---- figure 3: QQ plots and lambda ----------------------------------------------------------------------------
f3 = go.Figure()
top = 0.0
for tag, name, col in [("trait_nopcs", "trait, no PCs", COLORS["orange"]), ("trait_pcs", "trait, 10 PCs", COLORS["blue"]),
                       ("disease_pcs", "disease, 10 PCs", COLORS["aqua"])]:
    obs = np.sort(res[tag].mlog10p.to_numpy())[::-1]
    ex = -np.log10((np.arange(1, len(obs) + 1) - 0.5) / len(obs))
    sel = (np.arange(len(obs)) < 2000) | (np.arange(len(obs)) % 500 == 0)
    lam = float(summ.loc[summ.scan == tag, "lambda"].iloc[0])
    f3.add_trace(go.Scattergl(x=ex[sel], y=obs[sel], mode="markers", name=f"{name} (lambda {lam:.2f})",
                              marker=dict(color=col, size=4),
                              hovertemplate=name + ": expected %{x:.2f}, observed %{y:.2f}<extra></extra>"))
    top = max(top, obs[0], ex[0])
f3.add_trace(go.Scatter(x=[0, top], y=[0, top], mode="lines", showlegend=False, hoverinfo="skip",
                        line=dict(color=INK2, dash="dash", width=1)))
f3.update_layout(**base_layout(legend=dict(orientation="h", y=-0.2)))
f3.update_xaxes(title_text="expected -log10 p", gridcolor=LINE, zeroline=False)
f3.update_yaxes(title_text="observed -log10 p", gridcolor=LINE, zeroline=False)
save_figure(f3, f"{OUT}/fig3-qq.html")
print(summ.to_string(index=False))
