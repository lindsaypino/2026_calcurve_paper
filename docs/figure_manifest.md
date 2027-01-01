# Figure manifest

Maps each paper panel to its generator, data source, and processing settings.
All LOD/LOQ/ULOQ come from `calculate-loq.py` (`tools/matrix-matched_calcurves`,
`--model auto`). The FOM CSVs live in `data/figuresofmerit/` (gitignored; see the README).

## Processing settings by dataset

| dataset | instrument / method | search input | min_noise_points | FOM CSV |
|---|---|---|---|---|
| Exploris DIA | Thermo Exploris 480, 15-pt | EncyclopeDIA `.elib.peptides.txt` | 2 (default) | `main/exploris_dia.csv` |
| IL15/IL2 PRM | targeted PRM, 9-pt, single inj. | EncyclopeDIA `.elib.peptides.txt` | **0** (single injection) | `main/il15_prm.csv` |
| SCP 11 min | timsTOF SCP, 11 min, 75 ms | DIA-NN `diann_report`, human + yeast, unfiltered | 2 | `main/bruker_scp_11min_hy.csv` |
| SCP 22 min | timsTOF SCP, 22 min, 75 ms | DIA-NN `diann_report`, human + yeast, unfiltered | 2 | `main/bruker_scp_22min_hy.csv` |
| Bruker 60SPD | Ultra II, 60 SPD | DIA-NN `diann_report` (quantms) | 2 | `main/bruker_60spd.csv` |
| Bruker 100SPD (S1 at mnp=0; LOD recovery count) | Ultra II, 100 SPD | DIA-NN `diann_report` (quantms) | 2 | `main/bruker_100spd.csv` |
| Ultra 50 ms (LOD recovery count) | timsTOF Ultra, 22 min, 100 ng, 50 ms | DIA-NN `diann_report`, human + yeast, unfiltered | 2 | `main/bruker_ultra_50ms_hy.csv` |
| Bruker 60SPD_pr | Ultra II, 60 SPD | DIA-NN `pr_matrix` (normalized) | 2 | `main/bruker_60spd_pr.csv` |
| Bruker Ultra | timsTOF Ultra (Timbaux), 60 SPD | DIA-NN `diann_report`, human + yeast, unfiltered | 2 | `main/bruker_ultra_hy.csv` |
| Bruker Ultra II | timsTOF Ultra II (Desnaux), 60 SPD | DIA-NN `diann_report`, human + yeast, unfiltered | 2 | `main/bruker_ultraII_hy.csv` |
| Bruker Ultra II, old search (S5 only) | same runs | per-level human-only `CURVES_pep`, levels A–K | 2 | `main/bruker_ultraII.csv` |
| Ultra 50 ms, no level N (not in the paper) | timsTOF Ultra, 22 min, 100 ng, 50 ms | DIA-NN `diann_report`, human only, 13 levels | 2 | `main/bruker_ultra_50ms_noN.csv` |
| Ultra 75 ms, no level N (not in the paper) | timsTOF Ultra, 22 min, 100 ng, 75 ms | DIA-NN `diann_report`, human only, 13 levels | 2 | `main/bruker_ultra_75ms_noN.csv` |
| SIS peptide response | timsTOF Ultra, 17 min, 5-pt 3-fold | Skyline `Peptide Total Area Fragment` | **0** (never reaches noise) | `output/sis_run/fom_mnp0_msp2.csv` (heavy-only); no ULOQ — see [`diagnostics.md`](diagnostics.md) + the good/bad/ugly supplement |

`supp_mnp0/` = same DIA-NN datasets re-run at `min_noise_points=0`; `legacy_mnp2/`
= the original pre-fix outputs (default mnp=2); only its Ultra set is plotted (RT / m/z / abundance).

**Fig 2, S1, the `min_noise_points` comparison and the accumulation-time figure plot filtered sets.** `src/drop_shared_sequences.py` removes human precursors
whose sequence also occurs in a yeast protein (I = L), and contaminants: `main/` -> `fig2/` and
`supp_mnp0/` -> `supp_mnp0_human/`. The RT / m/z / abundance figure still includes the shared peptides.

**Fig 2A has new data since 2026-12-29.** It was Ultra II at 60 vs 100 SPD, which also differed in
accumulation time (75 vs 50 ms). It is now the timsTOF SCP at 11 vs 22 min.

**Fig 2B was rerun on 2026-12-29.** The earlier `CURVES_pep` inputs were missing their lowest
dilution levels; see [`lod_missingness_note.md`](lod_missingness_note.md). `CURVES_pep` is now
used only by the linear ULOQ examples (S5).

## Panels

The raw files behind each figure, and their deposit status, are in [`raw_files.md`](raw_files.md).

Supplement numbers follow the manuscript draft of 2026-12-31. It dropped the old S1, S3 and S11, which no
text cites; the old S2 is now S1, and the old S4 to S10 are now S2 to S8. S8 (TIC normalization) has no script here yet.

| panel | script | inputs | needs raw? |
|---|---|---|---|
| Fig 1B examples | `figures/fig01b_examples.py` | Exploris + IL15 `.elib`; refits peptides | yes |
| Fig 1B distributions | `figures/fig01b_distributions.py` | `main/exploris_dia.csv` | no |
| Fig 2A gradient | `figures/fig02_triptychs.py` | `fig2/bruker_scp_{11,22}min_hy.csv` | no |
| Fig 2B hardware | `figures/fig02_triptychs.py` | `fig2/bruker_ultra{,II}_hy.csv` | no |
| Fig 2C software | `figures/fig02_triptychs.py` | `fig2/bruker_60spd{,_pr}.csv` | no |
| Supp S1 two tiers of LOD | `figures/supp_tiers.py` | `supp_mnp0_human/` | no |
| Supp S6 SIS examples (no ULOQ claim; script draws the earlier version) | `figures/supp_sis_examples.py` | `output/sis_run/sis_melted.csv` + `fom_mnp0_msp2.csv`; refits peptides | no |
| Supp S2 bootstrap calibration | `figures/supp_bootstrap_calibration.py` | simulation only (ground truth known) | no |
| Supp S3 curve spacing | `figures/supp_curve_spacing.py` | simulation + submodule `data/one_protein.csv` | no |
| Supp S4 LOQ readout | `figures/supp_loq_readout.py` | simulation only (ground truth known) | no |
| Supp S5 ULOQ examples (linear) | `figures/fig_uloq_examples_linear.py` | Exploris/IL15 `.elib` + Ultra II `CURVES_pep` | yes |
| Supp S7 HeLa load series, ICC on/off | `figures/supp_hela_load.py` | `output/hela_load_series/hela_load_ultraII.csv` (per-run TICs from `analysis.tdf`) | no |
| *not in the manuscript:* `min_noise_points` 2 vs 0 (old S1) | `figures/supp_before_after.py` | `fig2/bruker_{ultra_50ms_hy,60spd,100spd}.csv` + `supp_mnp0_human/` | no |
| *not in the manuscript:* RT / m/z / abundance (old S3) | `figures/supp_rt_mz_abundance.py` | `legacy_mnp2/bruker_ultra.csv` + ultra `diann_report` | yes |
| *not in the manuscript:* accumulation time, 50 vs 75 ms (old S11) | `figures/supp_accumulation_time.py` (drawing code from `fig02_triptychs.py`) | `fig2/bruker_ultra_{50,75}ms_noN.csv` | no |
| *diag:* SIS curves | `figures/diag_sis_curves.py` | SIS Skyline export + `.sky` | yes |

## Provenance notes
- **Ultra vs Ultra II (2B)** are method-matched (60 SPD, 100 ng, 75 ms, 250310),
  distinguished only by instrument nickname: **Timbaux = Ultra**, **Desnaux = Ultra II**.
  Both filenames say "Ultra" (product family).
- **2A compares gradient length.** Both series used the same instrument, method, isolation windows
  and 75 ms accumulation. This was read from one run of each series.
- **Searches.** 2A, 2B and 2C all use human + yeast searches of all 14 levels together.
- **2B Ultra II and the 2C report are the same data**, from the same `diann_report.tsv`. Their
  human LOD, LOQ and ULOQ are identical for all 73,167 plotted precursors. 2C removes yeast
  before the fit and 2B after it.
- **S1, LOD row:** every detection-floored LOD is 0.001, the lowest nonzero level, so that group is a
  full-height bar with its n and share of the finite LODs. The bar height is not a density.
- **The 2C `pr_matrix` side has only 10 finite ULOQs**, so its ULOQ curve and box say little.
- **The accumulation-time figure leaves out the pure-yeast level (N)** in both curves, because the N runs of the 75 ms series
  were acquired with the 50 ms method. It compares the same precursors at both settings. See
  [`fom_provenance.md`](fom_provenance.md).
- ULOQ counts are `min_noise_points`-independent (ULOQ derives from the trilinear
  fit, not the noise-point logic). They are **not** `min_saturation_points`-independent,
  and that sensitivity has not been swept for these datasets — see
  [`diagnostics.md`](diagnostics.md) for the audit tool and the open question.

## Methods supplements (simulation)

Three supplements answer methods questions rather than showing results, and
need no raw MS data. They cache their simulations to `output/` (gitignored);
pass `--force` to recompute.

- **Bootstrap calibration** - simulates experiments from a known truth and asks
  which resampling scheme recovers the real sampling variability. The scheme the
  tool already uses (case) is the best calibrated; stratified, wild and Bayesian
  resampling all understate uncertainty by 15-20%. The LOQ spread across
  replicate experiments is larger than any difference between schemes.
- **Curve spacing** - the same 42 injections spent on four dilution designs, plus
  the sample dataset thinned to a coarser design. Log spacing beats linear by
  ~5x on achievable LOQ; thinning the low end costs most peptides their LOQ.
  Also shows the readout grid effect: reading the CV on a uniform grid, as the
  tool did before the interpolated readout, reports fewer peptides as resolved
  than log or measured-level spacing.

- **LOQ readout** - scores grid spacing and the crossing rule against a known
  truth. A log grid roughly halves the bias of genuine crossings versus the
  uniform grid the tool used before it (+56% vs +93%) and cuts the dependence on the
  arbitrary point count from 15.9% to 2.6%. In a scenario with no true LOQ at
  all, the old grid-snap rule invents one in 100% of experiments while an
  interpolated crossing with an explicit no-crossing outcome essentially never
  does.

See `docs/loq_note.md` for the numbers and caveats.
