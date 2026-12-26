import csv, math, os, statistics as st, sys
sys.path.insert(0, r"D:\2026_calcurve_paper")
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
M = r"D:\2026_calcurve_paper\data\figuresofmerit\main"
P = {"cur Ultra": M+r"\bruker_ultra.csv", "cur Ultra II": M+r"\bruker_ultraII.csv",
     "new Ultra": "run_ultra/figuresofmerit.csv", "new Ultra II": M+r"\bruker_60spd.csv"}
F = ["LOD", "LOQ", "ULOQ"]; D = {}
for k, p in P.items():
    d = D[k] = pd.read_csv(p); d["peptide"] = d.peptide.str.replace(r"\.0$", "", regex=True).str.replace("[_:]", "", regex=True); print(k, "n_curvepoints", d.n_curvepoints.value_counts().sort_index().to_dict()); print(k, "rows", len(d), "dup", d.peptide.duplicated().sum(), d.notes.value_counts(dropna=False).to_dict())
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    for f in F:
        v = d[f][np.isfinite(d[f])]
        w = [float(r[f]) for r in rows if r[f] and math.isfinite(float(r[f]))]
        assert len(v) == len(w) and abs(v.median()-st.median(w)) < 1e-9
        print(f"   {f} n={len(v)} ({100*len(v)/len(d):.1f}% of rows) median={v.median():.4f} IQR={v.quantile(.25):.4f}-{v.quantile(.75):.4f}")
def paired(a, b):
    m = D[a].merge(D[b], on="peptide", suffixes=("_a", "_b")); print(f"shared {a} vs {b}: {len(m)}")
    for f in F:
        q = m[np.isfinite(m[f+"_a"]) & np.isfinite(m[f+"_b"])]
        print(f"   {f} both finite {len(q)} median {q[f+'_a'].median():.4f} vs {q[f+'_b'].median():.4f}; b lower in {100*(q[f+'_b']<q[f+'_a']).mean():.1f}%")
for k in D: print(k, D[k].peptide[D[k].peptide.str.contains("Uni")].head(2).tolist())
paired("cur Ultra", "cur Ultra II"); paired("new Ultra", "new Ultra II")
paired("cur Ultra", "new Ultra"); paired("cur Ultra II", "new Ultra II")
from src.style import set_style, kde_pair, LIGHT, DARK
set_style()
fig, ax = plt.subplots(2, 3, figsize=(7.5, 4.8), sharex=True, sharey="row")
for r, (t, lab) in enumerate((("cur", "current: human-only"), ("new", "new: human + yeast"))):
    for c, f in enumerate(F):
        a, b = [D[f"{t} {s}"][f] for s in ("Ultra", "Ultra II")]
        a, b = a[np.isfinite(a)].to_numpy(), b[np.isfinite(b)].to_numpy()
        kde_pair(ax[r, c], a, b, "Ultra", "Ultra II")
        ax[r, c].set_xlim(-.1, 1.1); ax[r, c].set_xlabel(f"{f} (fraction human)" if r else "", fontsize=9)
        ax[r, c].set_title(f"{lab}\nn = {len(a):,} / {len(b):,}", fontsize=8); ax[r, c].tick_params(labelsize=8)
        ax[r, c].yaxis.label.set_size(9)
        if c == 1: ax[r, c].legend(fontsize=8, frameon=False, loc="upper right")
fig.tight_layout(); fig.savefig("fig2b_current_vs_human_yeast.png", dpi=300)
