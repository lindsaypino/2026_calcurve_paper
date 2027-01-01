"""Supp S7 - HeLa load series on the timsTOF Ultra II with ion charge control (ICC) on and off.

(A) MS1 total ion current relative to the 100 ng injection at the same ICC setting.
(B) Median MS1 accumulation time.

TICs are the sum of SummedIntensities over the whole run in the Frames table of
analysis.tdf (MsMsType 0 for MS1, 9 for MS2), uncorrected. One injection per load
and ICC setting, run from low to high load. With ICC on, the reported intensities
appear to be scaled up for the shorter accumulation time; that is inferred from the
data, not stated in the files.
"""
import os
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, ACCENT, PRIMARY

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIR = os.path.join(HERE, "output", "hela_load_series")

set_style("paper")
df = pd.read_csv(os.path.join(DIR, "hela_load_ultraII.csv")).sort_values("load_ng")

fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 2.7), layout="constrained")
a.plot([100, 1000], [1, 10], ":", color="0.4", lw=1)
a.text(690, 7.4, "proportional", ha="right", fontsize=8, color="0.4")
for icc, color in (("on", ACCENT), ("off", PRIMARY)):
    d = df[df.icc == icc]
    rel = d.ms1_tic / d.ms1_tic.iloc[0]
    print(f"ICC {icc}: MS1 fold change 100 to 1000 ng = {rel.iloc[-1]:.2f}")
    for ax, y in ((a, rel), (b, d.ms1_median_accumulation_ms)):
        ax.plot(d.load_ng, y, "-o", color=color, ms=4, lw=1.5)
        ax.annotate(f"ICC {icc}", (1000, y.iloc[-1]),
                    xytext=(0, -20 if ax is a and icc == "on" else 7),
                    textcoords="offset points", ha="right",
                    fontsize=8, color=PRIMARY if icc == "off" else "#2b8c97")
a.set(ylabel="MS1 TIC (100 ng = 1)", ylim=(0, 10.5))
b.set(ylabel="Median MS1 accumulation (ms)", ylim=(0, 88))
for ax, letter in ((a, "A"), (b, "B")):
    ax.set(xlabel="HeLa load (ng)", xlim=(0, 1080), xticks=[100, 500, 1000])
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(letter, loc="left", fontweight="bold")
out = os.path.join(DIR, "supp_hela_load.png")
fig.savefig(out, dpi=300)
print(out)
