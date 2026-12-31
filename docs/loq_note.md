# Note: how the LOQ is read, and how precise it is

Replaces three earlier notes (`loq_stability_note.md`, `loq_grid_and_resampling_note.md`,
`loq_readout_change_impact.md`), which partly corrected each other. This version keeps only the
conclusions that still hold; the full history is in git up to `384f289`.

## Summary

- **Resampling: keep case resampling.** It is the best calibrated of the four schemes tested.
- **Readout: interpolated crossing, with an explicit "no crossing" outcome**, on a grid matched to
  the dilution design. In the tool since `6a017bb`.
- **The switch barely moved our numbers.** LOD and ULOQ are identical; the median LOQ shift is
  -1.7% (Exploris) and -0.8% (Ultra II).
- **The LOQ is still imprecise.** A 14 x 3 design does not pin it, whichever readout is used.

Unless a section says otherwise, numbers come from simulation or from `data/one_protein.csv`, the
tool's 27-peptide sample dataset (yeast, EncyclopeDIA, 14 levels x 3 replicates). They describe
the estimator, not the paper's datasets. Counts carry a few peptides of bootstrap seed noise.

## What the tool does now

The LOQ is where the bootstrap CV first falls below 0.20, found by interpolating between the two
grid points on either side of the crossing. The grid is geometric for a log-spaced series and
uniform for a linear one. If the CV never crosses, no LOQ is reported and `notes` says
`loq_no_crossing`; `loq_at_lod` means the LOQ equals the LOD.

The old rule took the lowest point under the threshold on a uniform 100-point grid. On a
log-spaced curve that grid is too coarse at the low end: for 16 of 26 sample peptides its first
step above the LOD skipped at least one measured level.

## Effect on the paper's figures of merit

Measured 2026-09-22 by running the old (`d80f50e`) and new tools in the same environment on the
same inputs, with 100 bootstraps and the paper's settings:

| dataset | peptides | LOD, ULOQ | finite LOQ, before to after | median LOQ shift | moved >2x |
|---|---|---|---|---|---|
| `il15_prm` (mnp=0) | 539 | identical | 5 to 6 | -5.4% (only 5 LOQs) | 0 |
| `exploris_dia` (mnp=2) | 62,760 | identical | 23,789 to 23,808 | -1.7% | 13 (0.05%) |
| `bruker_ultraII` (mnp=2) | 74,330 | identical | 57,857 to 57,893 | -0.8% | 5 (0.009%) |

`bruker_ultraII` is the earlier Fig 2B input, before the detection gate, so its counts are not the
current ones. The other Bruker sets were not compared.

What changed is mostly the reporting: peptides whose CV never reaches 20% now say so (20,833 in
`exploris_dia`, 478 in `il15_prm`).

## Why case resampling stays

Each scheme's bootstrap CV was compared with the true CV across simulated experiments. A ratio of
1 is ideal:

| scheme | proportional error 0.25 | proportional error 0.15 |
|---|---|---|
| **case (the tool)** | **0.96** | **0.97** |
| stratified | 0.81 | 0.80 |
| wild | 0.86 | 0.90 |
| Bayesian | 0.85 | 0.88 |

The alternatives understate uncertainty by 10 to 20%. Figure:
`figures/supp_bootstrap_calibration.py`.

Case resampling does give LOQs that vary more with the seed. Half of its resamples lose at least
one curve level. The mean spread between seeds was 74%, against 21% for stratified; changing the
readout hardly mattered (47% old, 48% interpolated). One peptide, `GEGFMVVTATGDNTFVGR`, varies by
about 300% or more under case resampling and not at all under stratified. Given the calibration
above, that spread is a limitation to state, not a reason to change the scheme.

## Why the interpolated readout

Tested against a known truth (`figures/supp_loq_readout.py`; one truth pair, bilinear model, 120
experiments per scenario).

**When there is no true LOQ**, the old rule reported one in 100% of experiments. The interpolated
rule did so in 0 to 1%.

**When there is one** (0.0237):

| grid | bias of genuine crossings, old rule |
|---|---|
| uniform, 100 points | +93% |
| log, 100 points | +56% |
| measured levels only | +111% |

Changing the grid from 100 to 400 points moved the LOQ by a median of 15.9% (uniform, old rule),
2.6% (log, old rule) and 0.07% (log, interpolated).

**The cost is silence.** On the log grid the interpolated rule declined to report in 22% of the
experiments that had a true LOQ, and it was still about 50% high when it did report.

**It is not the most accurate choice everywhere.** A second simulation counted declined reports as
misses. It gave the share of experiments within 2x of the true LOQ:

| true LOQ | uniform, old rule | log, old rule | uniform, interpolated | log, interpolated |
|---|---|---|---|---|
| 0.0017 (below the design's reach) | 0% | 3% | 0% | 0% |
| 0.0023 | 0% | 23% | 0% | 0% |
| 0.0049 | 0% | 74% | 0% | 19% |
| 0.0166 | 65% | 32% | 14% | 26% |

By that score a log grid with the old rule does best when the LOQ is low. The interpolated rule
was chosen because it rarely reports an LOQ that isn't there in the test above. In this second simulation it still
reported one in about 40% of experiments with no true crossing, so that protection is not complete.
The script for this simulation is not in the repo; treat the table as a guide, not a result to quote.

## Bootstrap count

More replicates reduce Monte Carlo noise only. The mean spread between seeds fell from 60% at 100
replicates to 35% at 400. They add no information beyond the 42 measurements.

## Curve design matters more

The same 42 injections, spent four ways (`figures/supp_curve_spacing.py`):

| design | achievable LOQ |
|---|---|
| log-spaced, 14 levels x 3 | 0.0100 |
| log-spaced, 7 levels x 6 | 0.0112 |
| linear, 14 levels x 3 | 0.0536 |
| top half only, 7 levels x 6 | 0.0637 |

On the sample dataset, dropping the dense low end cut finite LODs from 26 of 27 to 9, and finite
LOQs from 21 to 7.

## Reproducing

The three `figures/supp_*.py` scripts named above are in the repo and need no raw data. The seed
comparison, the before/after run and the second simulation used one-off scripts that were not
kept. The seed comparison can be rebuilt from the code in the old `loq_stability_note.md`
(`git show 384f289:docs/loq_stability_note.md`).
