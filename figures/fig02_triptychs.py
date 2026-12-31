"""Fig 2 - LOD / LOQ / ULOQ for the three MMCC comparisons. Runs entirely
from figures-of-merit CSVs (no raw data needed).

  2A gradient : timsTOF SCP, 11 min vs 22 min
  2B hardware : timsTOF Ultra vs Ultra II, 60 SPD
  2C software : diann_report vs pr_matrix, the 60 SPD Ultra II runs of 2B

All six inputs hold human precursors only, without peptides that also occur in a yeast
protein. Make them first with `python -m src.drop_shared_sequences`.

Single-column width, panels stacked. Each panel has the three FOM densities side by side and,
under each density on the same x axis, one horizontal box plot per condition. Whiskers are the
usual 1.5 x IQR; fliers are hidden because n is in the thousands and would swamp the boxes.
The median of each condition is printed at the right edge, level with its box, and the number of
precursors with a finite value, in legend order, above each density.
"""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, kde_pair, LIGHT, DARK, PRIMARY
from src.fom_io import load_config, load_fom, finite, repo_path

FOMS = ["LOD", "LOQ", "ULOQ"]
ROWS = [
    ("A", ("SCP 11 min", "bruker_scp_11min_hy"), ("SCP 22 min", "bruker_scp_22min_hy")),
    ("B", ("Ultra", "bruker_ultra_hy"), ("Ultra II", "bruker_ultraII_hy")),
    ("C", ("report", "bruker_60spd"), ("pr_matrix", "bruker_60spd_pr")),
]

# layout, in inches
FIG_W = 3.25
LEFT, RIGHT, COL_GAP = 0.33, 0.04, 0.07
HEAD_H = 0.14                         # LOD / LOQ / ULOQ headings, above A only
BOTTOM = 0.32
LEGEND_H, COUNT_H, DENS_H, STRIP_H = 0.17, 0.12, 0.45, 0.36
ROW_H, ROW_GAP = LEGEND_H + COUNT_H + DENS_H + STRIP_H, 0.10
AX_W = (FIG_W - LEFT - RIGHT - 2 * COL_GAP) / 3
TICK_PT, LABEL_PT, HEAD_PT = 6, 7, 8
LINE_W, SPINE_W = 0.9, 0.6
X_LIM, MEDIAN_X = (-0.08, 1.32), 1.295   # room past 1 for the medians, right-aligned here


def add_axes(fig, col, top, height, **kw):
    """Axes in column col, with the top edge `top` inches below the top of the figure."""
    x, fig_h = LEFT + col * (AX_W + COL_GAP), fig.get_figheight()
    return fig.add_axes([x / FIG_W, 1 - (top + height) / fig_h, AX_W / FIG_W, height / fig_h], **kw)


def draw_boxes(ax, va, vb):
    """First condition on top, second below, in the density colors."""
    for y, v, c in ((2, va, LIGHT), (1, vb, DARK)):
        if v.size == 0:
            continue
        bp = ax.boxplot(v, positions=[y], widths=0.56, orientation="horizontal",
                        patch_artist=True, showfliers=False, whis=1.5)
        bp["boxes"][0].set(facecolor=c, alpha=0.3, edgecolor=c, linewidth=LINE_W)
        for art in bp["whiskers"] + bp["caps"]:
            art.set(color=c, linewidth=LINE_W)
        bp["medians"][0].set(color=PRIMARY, linewidth=1.1)
        ax.text(MEDIAN_X, y + 0.08, f"{np.median(v):.3f}", fontsize=TICK_PT, color=PRIMARY,
                ha="right", va="center_baseline")
    ax.set_ylim(0.45, 2.55)
    ax.set_yticks([])


def draw(rows, out):
    """One row per (letter, (label, table), (label, table)); each table has the FOMS columns."""
    set_style()
    fig_h = HEAD_H + BOTTOM + len(rows) * ROW_H + (len(rows) - 1) * ROW_GAP
    fig = plt.figure(figsize=(FIG_W, fig_h))
    for r, (letter, (la, da), (lb, db)) in enumerate(rows):
        last = r == len(rows) - 1
        row_top = r * (ROW_H + ROW_GAP) + (HEAD_H if r else 0)
        dens_top = row_top + LEGEND_H + COUNT_H + (0 if r else HEAD_H)
        first = None
        for i, fom in enumerate(FOMS):
            va, vb = finite(da[fom]), finite(db[fom])
            print(f"{letter} {fom:4} {la} n={len(va)} median={np.median(va):.4f} | "
                  f"{lb} n={len(vb)} median={np.median(vb):.4f}")
            ax = add_axes(fig, i, dens_top, DENS_H, sharey=first)
            first = first or ax
            kde_pair(ax, va, vb, la, lb)
            for curve in [*ax.lines, *ax.collections]:
                curve.set_linewidth(LINE_W)
            ax.set_ylabel("" if i else "Density", fontsize=LABEL_PT)
            ax.yaxis.set_label_coords(-0.21 / AX_W, 0.5)      # same place in every row
            ax.set_xlabel("")
            if r == 0:
                ax.set_title(fom, fontsize=HEAD_PT, pad=2.5 + 72 * COUNT_H)
            ax.annotate(f"n = {len(va):,} / {len(vb):,}", (0.5, 1), xycoords="axes fraction",
                        xytext=(0, 0.6), textcoords="offset points", fontsize=TICK_PT,
                        color=PRIMARY, ha="center", va="bottom")

            strip = add_axes(fig, i, dens_top + DENS_H, STRIP_H, sharex=ax)
            draw_boxes(strip, va, vb)
            strip.set_xlabel("fraction human" if last else "", fontsize=LABEL_PT, labelpad=1.5)
            ax.set_xlim(*X_LIM)
            strip.set_xticks([0, 0.5, 1])
            strip.set_xticklabels(["0", "0.5", "1"])
            for a in (ax, strip):
                a.grid(True, axis="x", alpha=0.3, linewidth=0.5)
                a.grid(False, axis="y")
                a.tick_params(labelsize=TICK_PT, length=2, width=SPINE_W, pad=1.5)
                for spine in a.spines.values():
                    spine.set_linewidth(SPINE_W)
            ax.tick_params(axis="x", length=0, labelbottom=False)
            ax.tick_params(axis="y", labelleft=i == 0)
            strip.tick_params(axis="x", labelbottom=last)
        first.yaxis.set_major_locator(MaxNLocator(3, integer=True))
        first.set_ylim(0, None)

        # letter and legend share one line above the row
        y = 1 - (row_top + LEGEND_H / 2) / fig_h
        fig.text(0.03 / FIG_W, y, letter, fontsize=HEAD_PT, fontweight="bold",
                 family=["Arial", "DejaVu Sans"],     # the theme font has no bold
                 color=PRIMARY, va="center", ha="left")
        fig.legend(handles=[Patch(facecolor=c, alpha=0.3, edgecolor=c, label=lab)
                            for c, lab in ((LIGHT, la), (DARK, lb))],
                   loc="center left", bbox_to_anchor=(LEFT / FIG_W, y), ncol=2,
                   fontsize=LABEL_PT, frameon=False, borderaxespad=0, borderpad=0,
                   handlelength=1.2, handletextpad=0.4, columnspacing=1.2)

    fig.savefig(out, dpi=300)            # no tight bbox: it would change the 3.25 in width
    plt.close(fig)
    print(f"wrote {out}, {FIG_W} x {fig_h:.2f} in")


def main():
    cfg = load_config()
    draw([(letter, *[(label, load_fom("fig2", name, cfg)) for label, name in pair])
          for letter, *pair in ROWS], repo_path(cfg["output"], "FIG2_triptychs.png"))


if __name__ == "__main__":
    main()
