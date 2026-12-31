# Note: how search-engine missingness sets the LOD

Working note for the methods/limitations discussion. Recorded 2026-09-27, reorganized 2026-12-31
to put the current numbers first. Companion to [`fit_weighting_note.md`](fit_weighting_note.md)
and [`loq_note.md`](loq_note.md).

## The finding

The LOD depends on how the search engine reports low-concentration runs, not only on the
data. EncyclopeDIA integrates the expected retention-time / *m/z* window at every run, so it
returns a real quantity even where the peptide does not clear a detection score. DIA-NN
writes a row only where the precursor was identified, so a peptide that drops out of the
low-concentration runs has no row there at all.

The tool fills every missing peptide x run cell with zero. For EncyclopeDIA this changes little,
because the matrix is already dense. For DIA-NN it rebuilds the low end out of filled zeros. That
is fine when a peptide truly drops out at the bottom of an otherwise-sampled curve, but for a
peptide seen at only one or two levels it makes up the whole noise plateau and gives a confident
LOD that was never measured.

The detection gate (`--min_detections`, default 3; matrix-matched_calcurves#25) removes those
one- and two-level peptides.

## Current numbers (Fig 2B, rerun 2026-12-28/29)

Both instruments are fit on the unfiltered `diann_report.tsv` from searches of all 14 levels
together against human + yeast, and every human precursor is fit on 14 levels. Peptides that also
occur in a yeast protein are removed (see [`fom_provenance.md`](fom_provenance.md)). Human
precursors with a finite value, and the median as fraction human:

| set | LOD | LOQ | ULOQ |
|---|---|---|---|
| Ultra | 43,998 (0.035) | 36,434 (0.125) | 10,287 (0.333) |
| Ultra II | 57,382 (0.029) | 49,153 (0.116) | 16,401 (0.288) |

Ultra II has more precursors with a finite LOQ (+35%) and LOD (+30%). On the 48,924
precursors found by both, Ultra II has the lower LOD in 67.7% and the lower LOQ in 74.1% of
those with a finite value on both instruments.

**The gate removes about 2% of the finite LODs.** The precursors marked `below_min_detections`
were refit with `--min_detections 0` and all other settings the same:

| set | marked | finite LOD, no gate | gated | removed | finite LOQ, no gate | gated | removed |
|---|---|---|---|---|---|---|---|
| Ultra | 996 of 54,752 | 44,936 | 43,998 | 2.1% | 36,838 | 36,434 | 1.1% |
| Ultra II | 1,293 of 73,167 | 58,598 | 57,382 | 2.1% | 49,877 | 49,153 | 1.5% |

So the hardware comparison does not depend on the gate.

**What remains.** Peptides that pass the gate can still have a noise estimate made of filled
zeros. Not treating unreported DIA-NN cells as measured zeros in the noise estimate would address
that, but it has not been done (the tool has a TODO at the fill step). The 0% level also still
lists some human precursors; the cause was not checked.

## How the zeros pin the LOD

The LOD is the concentration where the linear segment meets the noise level. For a sparse
peptide the noise level is zero (all filled zeros), and the "linear" segment runs from those zeros
up to the one or two detected points. It crosses the noise level at the last all-zero dilution
step. So the LOD lands on a dilution level: it reports the highest concentration at which the
peptide was still undetected, not a fitted detection limit.

The numbers in this section were measured in September on the earlier Fig 2B inputs (next
section), without the gate. The mechanism is the same; the size of the effect on the current data
was not remeasured, apart from the gate table above.

Share of `area == 0` cells by dilution level, after reading and filling:

| level | Exploris (EncyclopeDIA) | Bruker Ultra (DIA-NN, earlier input) |
|---|---|---|
| bottom (0.007-0.01) | 22-26% | 97-98% |
| 0.03-0.1 | 22-33% | 80-93% |
| 0.3 | 22% | 53% |
| 0.7 | 22% | 22% |
| top (1.0) | 22% | 6% |
| **overall** | **16.5%** | **65.9%** |

Examples from `main/bruker_ultra`:

| peptide | real detections | LOD with zero-fill | LOD without (real points only) |
|---|---|---|---|
| STAGDTHLGGEDFDNR | 1 / 10 | 0.70 | cannot fit (too few points) |
| SLGVSNFNR | 2 / 10 | 0.30 | inf (not determinable) |
| AC(UniMod4)ANPAAGSVILLENLR | 9 / 10 | 0.029 | 0.018 (no pinning) |

About 99% of Ultra / Ultra II peptides had a zero-variance noise block, and about 20% of their
finite LODs sat on the single value 0.70, the second-highest level. The EncyclopeDIA inputs
(`exploris_dia`, `il15_prm`) do not show this. `bruker_60spd_pr` (DIA-NN `pr_matrix`, normalized)
piles up differently (about 55% near 0.68), because the normalization sets its low end.

The interpolated LOQ readout does not affect any of this: it changes how the LOQ is read, not the
LOD.

## The earlier Fig 2B inputs (superseded)

Until 2026-12-28 Fig 2B used per-level `CURVES_pep` files. `src/prep_curves_pep.py`, which
reshapes them, drops empty values first. At the lowest levels no human precursor passed DIA-NN's
filter in the merged table, so those runs disappeared and the tool treated them as never measured:

| set | levels in the fit | levels missing |
|---|---|---|
| Ultra (Timbaux) | A–J (10) | K, L, M, N |
| Ultra II (Desnaux) | A–K (11) | L, M, N |

Neither curve had a 0% point, and the two instruments were not fit on the same levels. All 14
levels were acquired; the loss was in the processing. The counts were:

| set | LOD | LOQ | ULOQ | finite LOD removed by the gate |
|---|---|---|---|---|
| Ultra | 28,781 (0.084) | 27,562 (0.133) | 5,256 (0.440) | 41% (from 48,754) |
| Ultra II | 40,057 (0.081) | 37,810 (0.131) | 11,762 (0.421) | 38% (from 65,021) |

The rerun changed two things at once: it restored the missing levels, and it replaced one
human-only search per level, read from the filtered `pr_matrix`, with one human + yeast search of
all levels, read from `diann_report.tsv`. The size of each effect was not measured, and neither was
the reason the gate now removes so much less. The earlier counts also lack the shared-peptide
filter, which removes less than 1% of precursors.

`CURVES_pep` is now used only by the linear ULOQ examples (S7). Don't use it for new datasets.

## Reproducing

The `area == 0` share per level comes from reading each input through the tool
(`load_tool().read_input(path, map)`) and grouping by `curvepoint`. The with/without-zero-fill LOD
comes from refitting a peptide on its filled grid versus its detected points only
(`fit_by_lmfit_yang` + `calculate_lod`). Inputs are named in
[`figure_manifest.md`](figure_manifest.md) and [`fom_provenance.md`](fom_provenance.md).
