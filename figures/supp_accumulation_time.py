"""Not in the manuscript (old S11) - LOD / LOQ / ULOQ on the timsTOF Ultra (100 ng) at 50 vs 75 ms accumulation time.

Each limit is drawn for the human precursors with a finite value at both settings, so both
conditions hold the same precursors. Both curves leave out the pure-yeast level (N): in the 75 ms
series it was acquired with the 50 ms method (see docs/fom_provenance.md). Drawn like Fig 2.
Make the inputs first with `python -m src.drop_shared_sequences`.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figures.fig02_triptychs import FOMS, draw
from src.fom_io import finite_count, load_config, load_fom, repo_path

cfg = load_config()
a, b = [load_fom("fig2", f"bruker_ultra_{ms}ms_noN", cfg).set_index("peptide") for ms in (50, 75)]
for ms, d in ((50, a), (75, b)):
    print(f"{ms} ms: {len(d)} reported, finite " + ", ".join(f"{f} {finite_count(d[f])}" for f in FOMS))
shared = a.index.intersection(b.index)
a, b = a.loc[shared, FOMS], b.loc[shared, FOMS]
both = np.isfinite(a) & np.isfinite(b)
for f in FOMS:
    print(f"{f}: lower at 75 ms for {(b[f] < a[f])[both[f]].mean():.1%} of {both[f].sum()}")
draw([("", ("Ultra 50 ms", a.where(both)), ("Ultra 75 ms", b.where(both)))],
     repo_path(cfg["output"], "supp_accumulation_time.png"))
