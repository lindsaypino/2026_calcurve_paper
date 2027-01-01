"""Not in the manuscript (old S1) - default min_noise_points=2 vs min_noise_points=0 LOD/LOQ for the DIA-NN
datasets, both from the current tool and for the same precursors. Without peptides shared
with yeast and contaminants (fig2/ and supp_mnp0_human/)."""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, LIGHT, DARK
from src.fom_io import load_config, load_fom, finite, repo_path

set_style()
cfg = load_config()
# mnp=0 set, its mnp=2 set, panel title
DS = [("bruker_ultra", "bruker_ultra_50ms_hy", "Ultra"),
      ("bruker_60spd", "bruker_60spd", "60 SPD"),
      ("bruker_100spd", "bruker_100spd", "100 SPD")]


def flog(v):
    v = v[(v > 0) & (v <= 1.0)]
    return np.log10(v)


fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
for j, (name0, name2, nice) in enumerate(DS):
    mnp2 = load_fom("fig2", name2, cfg)
    mnp0 = load_fom("mnp0_human", name0, cfg)
    assert set(mnp2.peptide) == set(mnp0.peptide)
    for i, fom in enumerate(["LOD", "LOQ"]):
        ax = axes[i, j]
        for d, c, lab in [(mnp2, LIGHT, "mnp=2"), (mnp0, DARK, "mnp=0")]:
            lg = flog(finite(d[fom]))
            n = len(finite(d[fom]))
            print(f"{nice} {fom} {lab}: {n:,}")
            if lg.size > 2:
                sns.kdeplot(lg, ax=ax, color=c, fill=True, alpha=0.3, linewidth=2, label=f"{lab}: {n:,}")
        ax.set_xlabel(f"{fom} (log)"); ax.set_xlim(-3, 0)
        ax.set_xticks(range(-3, 1)); ax.set_xticklabels([f"$10^{{{t}}}$" for t in range(-3, 1)])
        ax.xaxis.label.set_visible(True); ax.tick_params(labelbottom=True)  # sharex hides them on the top row
        ax.grid(True, alpha=0.3); ax.set_title(nice)
        if i == 0 and j == 2:
            ax.set_ylim(0, ax.get_ylim()[1] * 1.75)  # headroom so the key clears the curves
            ax.legend(loc="upper right")
plt.tight_layout()
out = repo_path(cfg["output"], "SUPP_rerun_before_after.png")
plt.savefig(out, dpi=300, bbox_inches="tight")
print("wrote", out)
