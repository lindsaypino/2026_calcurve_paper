"""Supplement - where the dilution points sit determines what LOD/LOQ you can measure.

Simulated (drawn): the same measurement budget (42 injections) is spent on four
different dilution designs (A). Ground truth is known, so each design has its own
achievable LOQ and its own estimation spread (B). Log spacing wins; a linear series
spends most of its runs where nothing is happening.

Real data (printed, not drawn): the tool sample dataset, thinned to a coarser design,
and read on different CV grids. docs/loq_note.md cites these counts.

Runs from the pinned submodule and its committed sample data; no raw MS data
needed. Caches to output/ (gitignored); pass --force to recompute.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.style import set_style, PAL, PRIMARY
from src.fom_io import load_config, repo_path, load_tool

set_style()
cfg = load_config()
calc = load_tool(cfg)

TOOL_DIR = os.path.dirname(os.path.dirname(repo_path(cfg["tool"]["calculate_loq"])))
CURVE = os.path.join(TOOL_DIR, "data", "one_protein.csv")
CMAP = os.path.join(TOOL_DIR, "data", "filename2samplegroup_map.csv")
CACHE = repo_path(cfg["output"], "_cache_curve_spacing.npz")

CV_THRESH, EPS = 0.2, np.finfo(float).eps
A, C0, ADD, PROP = 1.0e6, 3.0e3, 8.0e3, 0.25
BUDGET = 42
M_TRUTH, N_EXP, B = 800, 60, 60
GRID = np.geomspace(0.001, 1.0, 40)

LOG14 = np.array([0, .001, .003, .005, .007, .01, .03, .05, .07, .1, .3, .5, .7, 1.])
DESIGNS = {
    "log, 14 x 3\n(the real design)": (LOG14, 3),
    "linear, 14 x 3": (np.linspace(0, 1, 14), 3),
    "log, 7 x 6\n(fewer levels)": (LOG14[::2], 6),
    "top half only, 7 x 6": (np.array([0, .1, .3, .5, .7, .9, 1.]), 6),
}
DCOLORS = [PAL[0], PAL[1], PAL[2], PAL[3]]


def wts(x):
    return np.minimum(1.0 / (np.sqrt(x) + EPS), 1000)


def fit(x, y, w=None):
    res, _ = calc._fit_one_model(x, y, wts(x) if w is None else w, "bilinear")
    p = res.params
    return p["a"].value, p["b"].value, p["c"].value, p["c_high"].value


def pred(pr, grid):
    a, b, c, ch = pr
    return np.minimum(np.maximum(grid * a + b, c), ch)


def cv_of(ps, grid):
    P = np.vstack([pred(p, grid) for p in ps])
    return P.std(axis=0, ddof=1) / P.mean(axis=0)


def crossing(cv, grid, lo=None):
    """Interpolated last crossing of the CV threshold; explicit outcomes."""
    ok = np.isfinite(cv) & (grid > (lo if lo is not None else -np.inf))
    g, c = grid[ok], cv[ok]
    if len(g) < 2:
        return np.nan, "above_everywhere"
    above = np.where(c >= CV_THRESH)[0]
    if above.size == 0:
        return g[0], "no_crossing"
    i = above[-1]
    if i == len(g) - 1:
        return np.nan, "above_everywhere"
    x1, c1, x2, c2 = g[i], c[i], g[i + 1], c[i + 1]
    return (x2 if c2 == c1 else x1 + (CV_THRESH - c1) * (x2 - x1) / (c2 - c1)), "resolved"


def draw_design(levels, reps, seed):
    """One simulated experiment for a design: returns (x, y)."""
    x = np.repeat(levels, reps)
    mu = np.maximum(C0, A * x)
    sd = np.sqrt(ADD ** 2 + (PROP * mu) ** 2)
    rng = np.random.default_rng(np.random.SeedSequence(seed))
    return x, np.maximum(mu + rng.normal(0, sd), 0.0)


# ------------------------------------------------------------------ simulated half
def simulate_designs():
    out = {}
    for k, (levels, reps) in DESIGNS.items():
        truth = []
        for i in range(M_TRUTH):
            x, y = draw_design(levels, reps, 700_000 + i)
            try:
                truth.append(fit(x, y))
            except Exception:
                pass
        true_loq, _ = crossing(cv_of(truth, GRID), GRID)
        est = []
        for e in range(N_EXP):
            x, y = draw_design(levels, reps, e)
            ps = []
            for i in range(B):
                rng = np.random.default_rng(np.random.SeedSequence([e, i, 7]))
                idx = rng.integers(0, len(x), len(x))
                if len(np.unique(y[idx])) < 2:
                    continue
                try:
                    ps.append(fit(x[idx], y[idx]))
                except Exception:
                    pass
            if len(ps) < 15:
                continue
            q, o = crossing(cv_of(ps, GRID), GRID)
            est.append(q if o == "resolved" else np.nan)
        out[k] = (true_loq, np.array(est, float))
        print(f"  design {k.splitlines()[0]:<24} true LOQ {true_loq:.5g}", flush=True)
    return out


# ------------------------------------------------------------------ real-data half
def real_data():
    df = calc.read_input(CURVE, CMAP)
    levels = np.sort(df["curvepoint"].unique())
    thin = np.array([0, .1, .3, .5, .7, 1.])          # drop the dense low end
    rows, grid_rows = [], []
    for pep in sorted(df["peptide"].dropna().unique()):
        sub_full = df[df["peptide"] == pep].sort_values(["curvepoint", "area"],
                                                        kind="mergesort")
        for label, keep in (("full", levels), ("thinned", thin)):
            s = sub_full[sub_full["curvepoint"].isin(keep)]
            x = np.asarray(s["curvepoint"], float)
            y = np.asarray(s["area"], float)
            if len(np.unique(x)) < 4:
                continue
            try:
                pr = fit(x, y)
            except Exception:
                continue
            mp = np.asarray([0.0, pr[2], pr[0], pr[1]])
            lod, _ = calc.calculate_lod(mp, s, 2.0, 2, 1, x, "auto")
            if not np.isfinite(lod) or lod <= 0:
                rows.append((pep, label, np.nan, np.nan))
                continue
            ps = []
            for i in range(60):
                rng = np.random.default_rng(np.random.SeedSequence([i, 3]))
                idx = rng.integers(0, len(x), len(x))
                if len(np.unique(y[idx])) < 2:
                    continue
                try:
                    ps.append(fit(x[idx], y[idx]))
                except Exception:
                    pass
            if len(ps) < 15:
                rows.append((pep, label, lod, np.nan))
                continue
            g = np.geomspace(lod, x.max(), 60)
            q, o = crossing(cv_of(ps, g), g, lo=lod)
            rows.append((pep, label, lod, q if o == "resolved" else np.nan))
            if label == "full":
                for gname, gg in (("uniform", np.linspace(lod, x.max(), 100)),
                                  ("log", np.geomspace(lod, x.max(), 100)),
                                  ("measured", np.unique(x[x > lod]))):
                    if len(gg) < 2:
                        continue
                    _, oo = crossing(cv_of(ps, gg), gg, lo=lod)
                    grid_rows.append((pep, gname, oo))
        print(f"  {pep}", flush=True)
    return pd.DataFrame(rows, columns=["peptide", "design", "LOD", "LOQ"]), \
        pd.DataFrame(grid_rows, columns=["peptide", "grid", "outcome"])


if os.path.exists(CACHE) and "--force" not in sys.argv:
    print("using cached results:", CACHE)
    z = np.load(CACHE, allow_pickle=True)
    sim = z["sim"].item()
    real = pd.DataFrame(z["real"], columns=["peptide", "design", "LOD", "LOQ"])
    real[["LOD", "LOQ"]] = real[["LOD", "LOQ"]].astype(float)
    grids = pd.DataFrame(z["grids"], columns=["peptide", "grid", "outcome"])
else:
    print("simulating designs...")
    sim = simulate_designs()
    print("re-fitting the sample dataset under thinned designs...")
    real, grids = real_data()
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    np.savez_compressed(CACHE, sim=np.array(sim, dtype=object),
                        real=real.to_numpy(dtype=object),
                        grids=grids.to_numpy(dtype=object))

# ------------------------------------------------------------------ figure
# A: the four designs. B: the LOQ each one reaches. Drawn at print size. The real-data
# half is not drawn; its counts are printed below because docs/loq_note.md cites them.
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "legend.fontsize": 7.5, "axes.linewidth": 0.8, "grid.linewidth": 0.6})
BLANK_X = 4e-4      # the 0-concentration point, drawn at the left edge of a log axis
keys = list(DESIGNS)
NAMES = ["log\n14 levels x 3", "linear\n14 levels x 3", "log\n7 levels x 6",
         "top half only\n7 levels x 6"]


def letter(ax, s):
    ax.text(-0.02, 1.03, s, transform=ax.transAxes, ha="right", va="bottom", fontsize=10, fontweight="bold")


fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.5, 2.7), layout="constrained")
for i, k in enumerate(keys):
    levels = DESIGNS[k][0]
    ax.plot(np.where(levels > 0, levels, BLANK_X), [i] * len(levels), "o", ms=5,
            color=DCOLORS[i], alpha=0.9)
ax.axvline(7e-4, color="0.6", lw=0.8, ls=":")
ax.set_xscale("log")
ax.set_xticks([BLANK_X, 1e-3, 1e-2, 1e-1, 1], ["blank", "0.001", "0.01", "0.1", "1"])
ax.tick_params(axis="x", which="minor", bottom=False)
ax.set_xlim(2.3e-4, 1.6)
ax.set_yticks(range(len(keys)), NAMES)
ax.set_ylim(len(keys) - 0.5, -0.5)
ax.set_xlabel("dilution level (fraction of the top level)")
ax.grid(True, alpha=0.3, axis="x")
letter(ax, "A")

vals = [sim[k][1][np.isfinite(sim[k][1])] for k in keys]
bp = bx.boxplot(vals, patch_artist=True, showfliers=False, widths=0.6,
                medianprops=dict(color="white", lw=1.5))
for patch, c in zip(bp["boxes"], DCOLORS):
    patch.set_facecolor(c)
    patch.set_alpha(0.85)
    patch.set_edgecolor("none")
for i, k in enumerate(keys, start=1):
    t = sim[k][0]
    bx.plot([i - 0.38, i + 0.38], [t, t], color=PRIMARY, lw=1.5, ls="--", zorder=5,
            label="achievable LOQ" if i == 1 else None)
    bx.text(i, 0.00062, f"{t:.3f}", ha="center", va="bottom", color=PRIMARY, fontsize=7.5)
bx.set_yscale("log")
bx.set_ylim(0.0005, 0.6)
bx.set_xticks(range(1, len(keys) + 1), [n.replace(" only", "").replace(" levels", "") for n in NAMES])
assert min(w.get_ydata().min() for w in bp["whiskers"]) > 0.0008  # clear of the labels
bx.set_ylabel("LOQ (fraction of the top level)")
bx.legend(loc="upper left", frameon=False)
bx.grid(False, axis="x")
letter(bx, "B")

piv = real.pivot_table(index="peptide", columns="design", values="LOQ", aggfunc="first")
piv = piv.dropna()
worse = int((piv["thinned"] > piv["full"]).sum())
n_full = int(np.isfinite(real.loc[real["design"] == "full", "LOQ"]).sum())
n_thin = int(np.isfinite(real.loc[real["design"] == "thinned", "LOQ"]).sum())
med = np.median(piv["thinned"] / piv["full"])
order = ["uniform", "log", "measured"]
res = [int(((grids["grid"] == g) & (grids["outcome"] == "resolved")).sum()) for g in order]

out = repo_path(cfg["output"], "SUPP_curve_spacing")
fig.savefig(out + ".png", dpi=300)
fig.savefig(out + ".pdf")
print("wrote", out + ".png / .pdf")
for k in keys:
    v = sim[k][1][np.isfinite(sim[k][1])]
    print(f"  {k.splitlines()[0]:<26} true {sim[k][0]:.5g}  est median "
          f"{np.median(v):.5g}  n={len(v)}")
print(f"  real: finite LOQ {n_full} -> {n_thin} when thinned; of the {len(piv)} "
      f"surviving, {worse} worsen, median {med:.2f}x higher")
print(f"  grid outcomes resolved: {dict(zip(order, res))}")
