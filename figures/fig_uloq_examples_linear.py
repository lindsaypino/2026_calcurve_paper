"""Two example ULOQ calibration curves from the Bruker Ultra II DIA dataset on LINEAR axes,
with the measured points, the trilinear auto fit and the LOD/ULOQ markers. NEEDS RAW DATA
(config.yaml -> raw:) and the Ultra II FOM (data/figuresofmerit/fig2/bruker_ultraII_hy.csv)
for peptide selection. The points come from the human + yeast DIA-NN search with all 14
levels (Fig 2B).
"""
import os
import re
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, PAL
from src.fom_io import load_config, load_tool, load_fom, raw, repo_path

PRIMARY, ACCENT = set_style()
cl = load_tool()
cfg = load_config()


def fit_pep(sub, mnp):
    sub = sub.sort_values("curvepoint")
    x = sub.curvepoint.to_numpy(float); y = sub.area.to_numpy(float)
    res, _ = cl.fit_by_lmfit_yang(x, y, "auto")
    a = res.params["a"].value; b = res.params["b"].value
    c = res.params["c"].value; c_high = res.params["c_high"].value
    LOD, sd = cl.calculate_lod(np.array([0.0, c, a, b]), sub, 2, mnp, 1, x, "auto")
    ULOQ = cl.calculate_uloq(a, b, c_high, sub, 2, 2)
    return x, y, a, b, c, c_high, LOD, ULOQ


def read_ultraII(peptides):
    """Points of the chosen precursors from the DIA-NN report; a run without a value is 0,
    as in the tool."""
    conc = pd.read_csv(repo_path("data/maps/bruker_60spd_map.csv")).set_index("filename")["concentration"]
    cols = ["File.Name", "Precursor.Id", "Precursor.Quantity"]
    parts = []
    for c in pd.read_csv(raw("ultraII_diann_report", cfg), sep="\t", usecols=cols, chunksize=500_000):
        c["Precursor.Id"] = c["Precursor.Id"].str.replace(":", "", regex=False)
        parts.append(c[c["Precursor.Id"].isin(peptides)])
    d = pd.concat(parts).pivot(index="File.Name", columns="Precursor.Id", values="Precursor.Quantity")
    assert d.index.isin(conc.index).all(), "run missing from the map"
    d = d.reindex(conc.index).fillna(0)
    d.index = pd.Index(conc.to_numpy(), name="curvepoint")
    return d.reset_index().melt(id_vars="curvepoint", var_name="peptide", value_name="area")


def panel(ax, x, y, a, b, c, c_high, LOD, ULOQ, title):
    xs = np.linspace(0, x.max(), 400)
    ax.axvspan(LOD, ULOQ, color=ACCENT, alpha=0.12, lw=0)
    ax.plot(xs, np.minimum(np.maximum(a * xs + b, c), c_high), "-", color=PAL[0], lw=1.5, zorder=3)
    ax.axhline(c_high, color="0.6", ls=":", lw=1)
    ax.scatter(x, y, s=20, color=PRIMARY, zorder=5, edgecolor="white", linewidth=0.5)
    ax.axvline(LOD, color=PAL[1], lw=1.3)
    ax.axvline(ULOQ, color=PAL[3], lw=1.3)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("fraction human", fontsize=9)
    ax.set_ylabel("peak area", fontsize=9)
    ax.tick_params(labelsize=8)
    ax.grid(True, lw=0.5)
    ax.ticklabel_format(style="sci", axis="y", scilimits=(0, 0))
    ax.yaxis.get_offset_text().set_fontsize(8)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(0, y.max() * 1.08)
    ax.text(0.97, 0.05, "LOD %.2g\nULOQ %.2g" % (LOD, ULOQ), transform=ax.transAxes,
            ha="right", va="bottom", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.85))


# the two most intense precursors with a finite LOD, LOQ and ULOQ
fom = load_fom("fig2", "bruker_ultraII_hy", cfg).set_index("peptide")
ok = fom[np.isfinite(fom[["LOD", "LOQ", "ULOQ"]]).all(axis=1) & (fom.ULOQ > fom.LOQ)]
df = read_ultraII(set(ok.index))
peps = list(df.groupby("peptide")["area"].max().sort_values(ascending=False).index[:2])

fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.1))
for ax, letter, pep in zip(axes, "AB", peps):
    x, y, a, b, c, c_high, LOD, ULOQ = fit_pep(df[df.peptide == pep], 2)
    row = fom.loc[pep]                  # the fit must give the limits in the table
    assert np.allclose([LOD, ULOQ], [row.LOD, row.ULOQ], rtol=1e-3), (pep, LOD, ULOQ, row)
    print(f"{pep}: LOD {LOD:.4g}, LOQ {row.LOQ:.4g}, ULOQ {ULOQ:.4g}, {len(x)} points")
    panel(ax, x, y, a, b, c, c_high, LOD, ULOQ, re.sub(r"(\d+)$", r" +\1", pep))
    ax.text(-0.16, 1.08, letter, transform=ax.transAxes, fontsize=12, weight="bold")

plt.tight_layout()
out = repo_path(cfg["output"], "ULOQ_examples_linear_raw.png")
plt.savefig(out, dpi=300)
print("wrote", out)
