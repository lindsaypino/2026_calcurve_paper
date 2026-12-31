# Note: how search-engine missingness sets the LOD

Working note for the methods/limitations discussion. Recorded 2026-09-27. Companion to
[`fit_weighting_note.md`](fit_weighting_note.md) and
[`loq_stability_note.md`](loq_stability_note.md).

## The finding

The LOD depends on how the search engine reports low-concentration runs, not only on the
data. EncyclopeDIA integrates the expected retention-time / *m/z* window at every run, so it
returns a real quantity even where the peptide does not clear a detection score. DIA-NN
writes a row only where the precursor was identified, so a peptide that drops out of the
low-concentration runs has no row there at all.

The tool fills every missing peptide x run cell with zero (`_complete_grid` and
`_normalize_input`, `bin/calculate-loq.py:96-142`; the code carries its own
`# TODO: is this appropriate?` at the fill step). For EncyclopeDIA this changes little,
because the matrix is already dense. For DIA-NN it rebuilds the low end out of fabricated
zeros. That is fine when a peptide truly drops out at the bottom of an otherwise-sampled
curve, but for a peptide seen at only one or two levels it manufactures the whole noise
plateau and hands back a confident LOD.

## Evidence

Share of `area == 0` cells by dilution level, after the same read + densify step:

| level | Exploris (EncyclopeDIA) | Bruker Ultra (DIA-NN) |
|---|---|---|
| bottom (0.007-0.01) | 22-26% | 97-98% |
| 0.03-0.1 | 22-33% | 80-93% |
| 0.3 | 22% | 53% |
| 0.7 | 22% | 22% |
| top (1.0) | 22% | 6% |
| **overall** | **16.5%** | **65.9%** |

EncyclopeDIA keeps a real (nonzero) noise plateau at the low end, so the noise/linear
intersection is continuous. DIA-NN's bottom is almost all fabricated zeros.

**Why the zeros pin the LOD to a dilution level.** The LOD is the concentration where the
linear segment meets the noise level (`bin/calculate-loq.py:523`,
`LOD = (b_noise + k*std_noise - b_linear) / m_linear`). For a sparse peptide the noise
level is zero (all filled zeros) and the "linear" segment is a line anchored on those zeros
up to the one or two detected points. A line drawn through zero-valued points crosses the
(also-zero) noise level at the last all-zero dilution step. So the LOD lands on the grid,
reporting "the highest concentration at which the peptide was still undetected" rather than
a fitted detection limit. Two examples from `main/bruker_ultra` (LOD with vs without the
zero-fill):

| peptide | real detections | LOD with zero-fill | LOD without (real points only) |
|---|---|---|---|
| STAGDTHLGGEDFDNR | 1 / 10 | 0.70 | cannot fit (too few points) |
| SLGVSNFNR | 2 / 10 | 0.30 | inf (not determinable) |
| AC(UniMod4)ANPAAGSVILLENLR | 9 / 10 | 0.029 | 0.018 (no pinning) |

Strip the zeros and the sparse peptides give no LOD, which is the honest answer. The
well-sampled peptide barely moves.

## Scope

Affects the DIA-NN inputs (`bruker_ultra`, `bruker_ultraII`, `bruker_60spd`,
`bruker_100spd`): ~99% of Ultra / Ultra II peptides have a zero-variance noise block, and
~20% of their finite LODs sit on the single value 0.70 (the second-highest dilution step).
The EncyclopeDIA inputs (`exploris_dia`, `il15_prm`) do not show it. `bruker_60spd_pr`
(DIA-NN `pr_matrix`, normalized) piles a different way (~55% near 0.68) because the
normalization, not the fit, sets the low end.

The interpolated LOQ readout (matrix-matched_calcurves#21) does not touch this. LOQ is
smoother because it interpolates a CV crossing; the LOD grid-pinning comes from the input
missingness plus the zero-fill, not from a readout grid.

## Consequence for the manuscript

The detection gain reported for the Bruker DIA-NN sets is inflated by these zero-filled
peptides. On the same `bruker_ultra` input, finite LODs rise from 6,614 (no densification)
to 48,754 (current densify, no gate) — most of the added "detections" are peptides seen at
only one or two real levels.

The detection gate (fix 1, below) is now implemented (`--min_detections`, default 3;
matrix-matched_calcurves#25) and the Bruker sets were regenerated with it (2026-09-29). On
the paper's Ultra (Timbaux) and Ultra II (Desnaux) sets it removes the one- and two-point
peptides:

| set | finite LOD, no gate | finite LOD, gated | removed |
|---|---|---|---|
| Ultra (Timbaux) | 48,754 | 28,781 | 41% |
| Ultra II (Desnaux) | 65,021 | 40,057 | 38% |

These counts are from the earlier Fig 2B inputs, which were missing their lowest levels (see
below). There, the hardware comparison survives the correction. Quantifiable peptides (finite LOQ)
are Ultra 27,562 vs Ultra II 37,810 (+37%); finite LOD is +39%. The gate strips a similar
fraction of fabricated detections from both instruments, so the Ultra II advantage holds and
widens slightly against the pre-gate +33%. What was fabricated is the absolute count, not the
comparison.

Two fixes, both input-aware:
1. **Detection gate (implemented, matrix-matched_calcurves#25).** Require at least N real
   (reported) levels before returning a finite LOD/LOQ; default 3. Counts distinct reported
   levels *before* the zero-fill, so it works for both DIA-NN (missing rows) and EncyclopeDIA
   (dense, never trips). Removes the one- and two-point peptides and deflates the detection
   count to what was actually measured.
2. **Do not treat unreported DIA-NN cells as measured zeros** for the noise-plateau estimate
   (the `bin/calculate-loq.py:141` TODO). Not applied. Would keep the densification where it
   helps (genuine low-end dropout) without fabricating a plateau from nothing.

## A separate problem: levels dropped before the fit (2026-12-28)

The zero-fill works only for runs that are in the input. `src/prep_curves_pep.py`, which
builds the two Fig 2B inputs, drops empty values first. At the lowest levels no human
precursor passed DIA-NN's filter in the merged table, so those runs disappear and the tool
treats them as never measured:

| set | levels in the fit | levels missing |
|---|---|---|
| Ultra (Timbaux) | A–J (10) | K, L, M, N |
| Ultra II (Desnaux) | A–K (11) | L, M, N |

Neither curve has a 0% point, and the two instruments are not fit on the same levels. All
14 levels were acquired; the loss is in the processing. The Fig 2B counts above come from
these inputs and are superseded.

Both instruments were refit on 2026-12-28/29 on the unfiltered `diann_report.tsv` from
searches of all 14 levels together against human + yeast. Every human precursor is now fit on
14 levels. Number of human precursors with a finite value, and the median as fraction human. The
rerun rows are the plotted sets, without the peptides that also occur in a yeast protein (see
[`fom_provenance.md`](fom_provenance.md)); the earlier rows did not have this filter, which removes
less than 1% of precursors:

| set | LOD | LOQ | ULOQ |
|---|---|---|---|
| Ultra, earlier input | 28,781 (0.084) | 27,562 (0.133) | 5,256 (0.440) |
| Ultra, rerun | 43,998 (0.035) | 36,434 (0.125) | 10,287 (0.333) |
| Ultra II, earlier input | 40,057 (0.081) | 37,810 (0.131) | 11,762 (0.421) |
| Ultra II, rerun | 57,382 (0.029) | 49,153 (0.116) | 16,401 (0.288) |

Ultra II still has more precursors with a finite LOQ (+35%) and LOD (+30%). On the 48,924
precursors found by both, Ultra II has the lower LOD in 67.7% and the lower LOQ in 74.1% of
those with a finite value on both instruments.

**Two things changed, not one.** The rerun restores the missing levels, and it also changes
the search: from one human-only search per level, read from the filtered `pr_matrix`, to one
human + yeast search of all levels, read from `diann_report.tsv`. The size of each effect was
not measured separately.

**The gate now removes about 2% of the finite LODs, not about 40%.** The precursors marked
`below_min_detections` were refit with `--min_detections 0` and all other settings the same:

| set | marked | finite LOD, no gate | gated | removed | finite LOQ, no gate | gated | removed |
|---|---|---|---|---|---|---|---|
| Ultra, rerun | 996 of 54,752 | 44,936 | 43,998 | 2.1% | 36,838 | 36,434 | 1.1% |
| Ultra II, rerun | 1,293 of 73,167 | 58,598 | 57,382 | 2.1% | 49,877 | 49,153 | 1.5% |

The search and the levels both changed, and the reason for the drop was not tested. The 41% and
38% above apply only to the earlier inputs.

The points above about filled zeros still apply: the gate removes peptides seen at one or two
levels, but peptides that pass can still have a noise estimate made of filled zeros. The 0%
level also still lists some human precursors; the cause was not checked.

## Reproducing

Against the committed FOM and the raw inputs in `config.yaml`. The `area == 0` share per
level comes from reading each input through the tool (`load_tool().read_input(path, map)`)
and grouping by `curvepoint`. The with/without-zero-fill LOD comes from refitting a peptide
on its densified grid versus its real detected points only (`fit_by_lmfit_yang` +
`calculate_lod`). EncyclopeDIA vs DIA-NN inputs are named in
[`figure_manifest.md`](figure_manifest.md).
