"""Supplement - SIS Ultra (heavy-only) LOD/LOQ/ULOQ across all 26 peptides.

Shows that the tool returns figures of merit on a SIS peptide-response dataset, and
what it returns when the data cannot support one.

A: per figure of merit, how many of the 26 peptides get a finite value.
B: where each finite LOD/LOQ falls on that peptide's own 5-point, 3-fold curve. Spike
   levels differ between peptides (10x/100x/1000x multipliers), so the raw values are
   not comparable; they are shown as fold over the peptide's lowest spike level
   (curve points at 1, 3, 9, 27, 81x).

No SIS peptide reaches a saturation plateau, so ULOQ is inf for all 26 (see
docs/diagnostics.md). Most finite LODs sit on the lowest curve point: the peptide is
detected at every spiked level, so its LOD is floored by the dilution design.

Runs from committed artifacts only (output/sis_run/fom_mnp0_msp2.csv + sis_melted.csv).
No raw MS data and no refitting.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, FOM_COLORS
from src.fom_io import load_config, repo_path

PRIMARY, ACCENT = set_style()
cfg = load_config()
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})

SIS_DIR = repo_path("output", "sis_run")
fom = pd.read_csv(os.path.join(SIS_DIR, "fom_mnp0_msp2.csv"), encoding="utf-8")
melted = pd.read_csv(os.path.join(SIS_DIR, "sis_melted.csv"), encoding="utf-8")

for c in ["LOD", "LOQ", "ULOQ"]:
    fom[c] = pd.to_numeric(fom[c], errors="coerce")
lowest = melted.groupby("peptide")["curvepoint"].min().rename("lowest")
fom = fom.merge(lowest, left_on="peptide", right_index=True, how="left",
                validate="one_to_one")
assert fom["lowest"].notna().all(), "a FOM peptide is missing from sis_melted.csv"
n = len(fom)

FOMS = ["LOD", "LOQ", "ULOQ"]
LEVELS = [1, 3, 9, 27, 81]          # 5-point, 3-fold design, relative to the lowest

fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.5, 3.0),
                               gridspec_kw={"width_ratios": [1, 2.2]})
fig.subplots_adjust(left=0.08, right=0.98, bottom=0.17, top=0.80, wspace=0.35)

# A: finite counts (hatched = no finite value)
for i, c in enumerate(FOMS):
    k = int(np.isfinite(fom[c]).sum())
    axA.bar(i, k, color=FOM_COLORS[c], width=0.65)
    axA.bar(i, n - k, bottom=k, color="none", edgecolor="#999999", hatch="///",
            width=0.65, lw=0.6)
    axA.text(i, n + 0.5, f"{k}/{n}", ha="center", va="bottom", fontsize=8)
    print(f"{c}: finite {k} of {n}")
axA.set_xticks(range(len(FOMS)))
axA.set_xticklabels(FOMS)
axA.set_ylim(0, n + 4)
axA.set_ylabel(f"peptides (n = {n})")
axA.set_title("A  finite figure of merit", loc="left")
axA.grid(axis="x", visible=False)

# B: position on each peptide's own curve
rng = np.random.default_rng(0)
for j, c in enumerate(["LOD", "LOQ"]):
    v = (fom[c] / fom["lowest"])[np.isfinite(fom[c])]
    y = j + rng.uniform(-0.15, 0.15, len(v))
    axB.scatter(v, y, s=22, color=FOM_COLORS[c], edgecolor=PRIMARY, lw=0.4, zorder=3)
    axB.text(LEVELS[-1] * 1.6, j, f"median {np.median(v):.2g}x", va="center",
             fontsize=8)
    print(f"{c}: at the lowest point {int((v <= 1.0001).sum())} of {len(v)}; "
          f"fold over lowest min {v.min():.3g} median {np.median(v):.3g} max {v.max():.3g}")
for L in LEVELS:
    axB.axvline(L, color="#bbbbbb", lw=0.8, ls=":", zorder=1)
axB.set_xscale("log")
axB.set_xlim(0.5, LEVELS[-1] * 12)
axB.set_xticks(LEVELS)
axB.set_xticklabels([f"{L}x" for L in LEVELS])
axB.minorticks_off()
axB.set_yticks([0, 1])
axB.set_yticklabels(["LOD", "LOQ"])
axB.set_ylim(-0.6, 1.6)
axB.set_xlabel("fold over the peptide's lowest spike level (dotted = curve points)")
axB.set_title("B  where the finite limits fall on each curve", loc="left")
axB.grid(axis="y", visible=False)

fig.suptitle(f"SIS Ultra (heavy-only), {n} peptides, mnp=0: "
             "LOD/LOQ found, no ULOQ (no plateau)", fontsize=10, x=0.08, ha="left")

out = repo_path(cfg["output"], "SUPP_sis_fom_distribution.png")
fig.savefig(out, dpi=300)
print("wrote", out)
