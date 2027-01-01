# EncyclopeDIA reintegration of the Bruker Ultra II (Desnaux) calibration curve

Set up 2026-12-21 after the meeting with Brian Searle. The goal is to re-integrate
the peaks of the DIA-NN-identified precursors with EncyclopeDIA's integrator, so the
calibration-curve figures of merit can be compared across integration engines on the
same identifications and the same raw data.

Brian's settings (from the walkthrough): precursor tolerance **25 ppm**, **Smooth off**,
**Background Subtract on**, **24 GB heap**. Smoothing changes the recorded peak areas in
EncyclopeDIA (unlike Skyline), and DIA-NN/Spectronaut effectively integrate unsmoothed,
so smoothing stays off to be comparable.

## Dataset

`250310_CalCurve_HumanYeast_Desnaux` is the Ultra II (Desnaux) acquisition behind the
paper's `main/bruker_60spd.csv` and `main/bruker_100spd.csv`. The 60 SPD / 75 ms series
is used here (same series as `data/maps/bruker_60spd_map.csv`, 14 points A–N x 3
replicates = 42 runs).

| item | location |
|---|---|
| raw `.d` (as `.d.tar`, ~4 GB each, 42 files, ~175 GB) | `s3://data-pipeline-raw-bucket/250310_CalCurve_HumanYeast_Desnaux/250310_Ultra_HumanYeast_Desnaux_100ng_75ms_60SPD_<A-N>_R<1-3>_DIA.d.tar` |
| DIA-NN 1.8.1 search (quantms, 2025-05-26) | `s3://data-pipeline-experiment-bucket/250526_CalCurve_HumanYeast_Desnaux_60SPD/quantms/diannsummary/diann_report.tsv` (2.65 GB, 2,981,392 rows, 42 runs) |
| local staging root | `D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\` (`tar\`, `raw\`, `diann\`, `encyclopedia\`) |

A newer Ultra II curve exists and is **not** in the paper:
`s3://data-pipeline-raw-bucket/250923_25ng_calcurve_ultra2/` (42 runs, 25 ng, "levaux",
~85 GB) with its DIA-NN report under
`s3://data-pipeline-experiment-bucket/250923_25ng_calcurve_ultra2/quantms/diannsummary/`.
The same recipe applies to it if wanted.

## Software

EncyclopeDIA 6.12.15 (Brian's 2026-12-16 Windows build, from his Drive link), installed
unattended to `D:\tools\EncyclopeDIA\` with its bundled Temurin 21 JRE. Installer SHA-256:
`6D321D8AD30B5240D4FCF50C8624DB37F6306F828EC632A10A9534856DE23FEA`.

- `-reintegrate` is a command-line mode (`-reintegrate -h`), so no GUI is needed.
- It opens Bruker `.d` folders directly (`analysis.tdf` via a pure-Java reader, no
  Bruker DLL).
- Fragment predictions are made locally (JChronologer on CPU via PyTorch) and cached at
  `%LOCALAPPDATA%\SearleLab\EncyclopeDIA\scribetwo-jchronologer-nce<N>-z3-dda.dlib`.
- The GUI's single "Precursor Mass Tolerance" field is `-ptol`/`-ptolunits`; fragment
  tolerance stays at the search default (10 ppm).

## Input constraints found in the build

1. **DIA-NN input must be `.parquet`** (DIA-NN >= 2.0 style). A `.tsv` is routed to the
   Spectronaut reader. Our search is DIA-NN 1.8.1 (TSV only), so the report is converted
   with `tools/encyclopedia/diann_tsv_to_parquet.py`. The reader uses `Run`,
   `Modified.Sequence` (`(UniMod:n)` tokens), `Precursor.Charge`, `Precursor.Mz`, `RT`,
   `Q.Value`, `Protein.Ids`, and `Evidence` (score tie-break). 1.8.1 does not write
   `Precursor.Mz`; the converter computes it (monoisotopic, UniMod:4 = +57.021464; the
   report contains only Carbamidomethyl tokens).
2. **Raw folder names must equal the `Run` value plus `.d`.** The tarballs unpack to
   `<Run>_S1-G1_1_685.d`-style names (instrument suffix), so `stage_raw.ps1` renames
   each to `<Run>.d`. Verified: all runs map (`Raw mapping: ... -> ...d`, 0 unmatched rows).
3. All exported targets are imported regardless of q-value; decoys are dropped; protein
   confidence is not assessed. The elib therefore carries every DIA-NN precursor row,
   including those above 1% FDR, so filter on the DIA-NN q-value downstream if needed.

## Recipe

```powershell
# 1. stage raw data (idempotent; downloads, extracts, renames, deletes the tar)
powershell -ExecutionPolicy Bypass -File tools\encyclopedia\stage_raw.ps1

# 2. convert the DIA-NN 1.8.1 report to parquet (about 40 s)
.venv\Scripts\python.exe tools\encyclopedia\diann_tsv_to_parquet.py D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\diann\diann_report.tsv D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\diann_report_60SPD.parquet

# 3. reintegrate, pass 1 at the default NCE (33)
D:\tools\EncyclopeDIA\jre\bin\java.exe -Xmx24g -jar D:\tools\EncyclopeDIA\encyclopedia-6.12.15.jar -reintegrate -i D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\diann_report_60SPD.parquet -rawDirectory D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\raw -o D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\desnaux_60SPD_nce33.reintegrated.elib -ptol 25 -ptolunits ppm -smoothIntegrations false -subtractBackground true

# 4. estimate the optimal NCE from the pass-1 elib and one raw file (Brian's recommended order)
D:\tools\EncyclopeDIA\jre\bin\java.exe -Xmx24g -jar D:\tools\EncyclopeDIA\encyclopedia-6.12.15.jar -estimateNCE -l D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\desnaux_60SPD_nce33.reintegrated.elib -i D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\raw\250310_Ultra_HumanYeast_Desnaux_100ng_75ms_60SPD_A_R1_DIA.d

# 5. rerun with -defaultNCE <estimate> if it differs from 33
```

Run one EncyclopeDIA job at a time (24 GB heap on a 32 GB machine).

## Smoke test (curve point A, R1-R3), 2026-12-21

`A_smoke.reintegrated.elib` (387 MB), 12 min wall clock at 24 GB heap (resident ~16 GB),
about 4 min per raw file. 214,459 report rows -> 214,153 precursor entries (113 precursors
dropped as unpredictable by the fragment model). 155,974 of 214,153 run/precursor cells have
TotalIntensity > 0. Sanity check against DIA-NN for the same (sequence, charge, run) keys:
log10(EncyclopeDIA TotalIntensity) vs log10(DIA-NN Precursor.Quantity) Pearson r = 0.83
(n = 123,223 unmodified precursors with both > 0); median RT-center difference 0.0 min.

The elib's `peptidequants.SourceFile` is `<Run>.d`, which is exactly the filename key in
`data/maps/bruker_60spd_map.csv`, so the existing map works unchanged. The elib does not
come with text exports; `tools/encyclopedia/elib_to_peptides_txt.py` writes the wide
`*.elib.peptides.txt` the LOD/LOQ tool reads.

## After the full run: export and figures of merit

```powershell
# precursor-level rows (modseq_charge), the same key as the paper's DIA-NN FOM
.venv\Scripts\python.exe tools\encyclopedia\elib_to_peptides_txt.py D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\desnaux_60SPD_nce33.reintegrated.elib D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\desnaux_60SPD_nce33.reintegrated.elib.precursors.txt --precursors

# same tool settings as main/bruker_60spd.csv (mnp=2, min_detections 3), output to local disk
.venv\Scripts\python.exe tools\matrix-matched_calcurves\bin\calculate-loq.py D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\desnaux_60SPD_nce33.reintegrated.elib.precursors.txt data\maps\bruker_60spd_map.csv --model auto --plot n --min_noise_points 2 --min_saturation_points 2 --min_detections 3 --n_threads 6 --output_path D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\encyclopedia\loq_nce33
```

Notes for the comparison with `main/bruker_60spd.csv`:
- The DIA-NN FOM is keyed by `Precursor.Id` with colons stripped (`AAC(UniMod4)K2`); the
  EncyclopeDIA export is keyed `AAC[+57.0214635]K_2`. Harmonize the key before joining.
- Both inputs carry only DIA-NN's 1% FDR rows (the parquet was built from the filtered
  report), so detection counts are the same identifications; what differs is the area.
- A peptide absent from a run is an empty cell; the tool zero-fills it, as it does for the
  DIA-NN long report.

## Full run, pass 1 (42 runs, NCE 33), 2026-12-21

Launched 14:14, finished 16:23 (2 h 9 min wall clock, 24 GB heap, 32 threads). Log:
`encyclopedia\desnaux_60SPD_nce33.reintegrate.log`, `exit=0`.

| Quantity | Value |
|---|---|
| Report rows imported | 2,981,392 (duplicates 0, decoys 0, unmatched 0) |
| Precursor entries written | 2,977,466 (`ReintegrationDroppedPrecursorKeys` = 182) |
| Distinct precursors (modseq, charge) | 119,463 |
| Distinct modified sequences | 107,708 |
| Run/precursor cells with TotalIntensity > 0 | 1,996,595 of 2,977,466 |
| Source files in `peptidequants` | 42 |
| elib size | 5.3 GB |

Rows per run follow the DIA-NN report (A ~71 k, B-D ~100 k, N ~49 k); the blank (N) still
carries 49 k rows because the parquet holds every target row in the DIA-NN report (1% FDR as
reported by DIA-NN; not re-filtered here).

Exports (`elib_to_peptides_txt.py`): `desnaux_60SPD_nce33.reintegrated.elib.precursors.txt`
(119,463 rows x 42 file columns, 2,040,002 empty cells) and `...elib.peptides.txt`
(107,708 rows x 42 file columns, 1,807,925 empty cells).

### NCE estimate from the pass-1 elib

`-estimateNCE -l desnaux_60SPD_nce33.reintegrated.elib -i raw\...60SPD_A_R1_DIA.d`
(38 s; log `encyclopedia\desnaux_60SPD_nce33.estimateNCE.log`). 1,000 precursors sampled
from A_R1 (404 2+, 346 3+, 250 4+), "Adjust NCE for DIA true, reference charge 3".

| Charge | Optimum | Score at optimum | Within 0.005 of optimum |
|---|---|---|---|
| 2+ | 17 | 0.297 | 15-22 |
| 3+ | 29 | 0.246 | 27-32 |
| 4+ | 28 | 0.222 | 25-31, 33 |
| All | **28** | 0.254 | 22-31 |

Score at NCE 33 (all spectra) is 0.248, 0.006 below the optimum, just outside the
within-0.005 band. The 2+ optimum sits at the low edge of the scanned range (15-45), so the
2+ curve is flat and poorly constrained; the recommendation is driven by 3+ and 4+.
Decision on pass 2 (`-defaultNCE 28`) pending.

## Full run, pass 2 (42 runs, NCE 28), 2026-12-22

Same command as pass 1 plus `-defaultNCE 28` (`tools/encyclopedia/run_pass2_nce28.sh`).
Launched 14:14, finished 16:43 (2 h 29 min), `exit=0`. Output
`encyclopedia\desnaux_60SPD_nce28.reintegrated.elib`. Same 2,977,466 entries, 42 runs,
119,463 precursors, 107,708 modified sequences as pass 1; cells with TotalIntensity > 0 rose
from 1,996,595 (NCE 33) to 2,040,670 (NCE 28). Exports `...nce28.reintegrated.elib.precursors.txt`
(119,463 x 42) and `...elib.peptides.txt` (107,708 x 42).

## LOD/LOQ on the NCE 28 precursor table, 2026-12-22

`calculate-loq.py` at submodule `5a4649b` (origin/master, 2026-11-24; the paper's tables
were made at `44e1765`, which differs only in the `notes` codes and pandas fixes, no CLI
change). The new checkout imports `tqdm`, which the paper's `requirements.txt` does not
list; it was added to `.venv` with `uv pip install tqdm`. Settings as for
`main/bruker_60spd.csv`: `--model auto --min_noise_points 2 --min_saturation_points 2
--min_detections 3`, 6 threads, 2 h 43 min, `exit=0`. Output
`encyclopedia\loq_nce28\figuresofmerit.csv` (119,463 rows).

The paper's DIA-NN table dropped yeast rows (`Protein.Names` contains `YEAST`,
`src/prep_curves_pep.py`), so the comparison must do the same. Species comes from the
parquet (`Protein.Names`), joined on the key `(Modified.Sequence, charge)` rewritten to
EncyclopeDIA form (`(UniMod:4)` -> `[+57.0214635]`, `(UniMod:35)` -> `[+15.994915]`); all
119,463 rows matched. The parquet holds 73,462 human, 46,180 yeast and 3 `TRYP_PIG`
precursors; 73,462 + 3 = 73,465, the row count of `main/bruker_60spd.csv`, so the paper's
table is the human (plus trypsin) precursors of this same report. Joined table:
`encyclopedia\loq_nce28\figuresofmerit_with_species.csv`.

| Species | Precursors | Finite LOD | Finite LOQ | Median LOQ | `no_lod` | `loq_no_crossing` | `loq_at_lod` | `below_min_detections` |
|---|---|---|---|---|---|---|---|---|
| human | 73,350 | 64,432 | 23,122 | 0.298 | 7,630 | 41,310 | 582 | 1,288 |
| yeast | 46,110 | 1,521 | 129 | 0.061 | 44,504 | 1,392 | 112 | 85 |
| other | 3 | 2 | 2 | - | 1 | 0 | 2 | 0 |

Yeast is the constant background, so a yeast "LOD" is a fit artifact; only the human rows
are curve analytes. 112 human and 70 yeast precursors are missing relative to the parquet
(the 182 `ReintegrationDroppedPrecursorKeys`).

### Queued for the comparison (one heavy job at a time)

1. NCE 33 fit on `...nce33.reintegrated.elib.precursors.txt` -> `encyclopedia\loq_nce33`
   (`tools/encyclopedia/run_loq_nce33.sh`, 19:28-21:33, `exit=0`; results below).
2. Local regeneration of the paper's DIA-NN table from the staged report with the same tool
   checkout: `tools/encyclopedia/make_diann_noyeast.py` writes
   `diann\diann_report_noYEAST.tsv` (rows with `YEAST` in `Protein.Names` dropped), then
   `tools/encyclopedia/run_loq_diann.sh` fits it -> `encyclopedia\loq_diann` (21:35-23:23,
   `exit=0`; results below). The paper's
   `data/figuresofmerit/main/bruker_60spd.csv` is not on this machine (gitignored; the
   Drive roots in `config.yaml` are not mounted), so the regeneration is the like-for-like
   reference.

## LOD/LOQ on the NCE 33 precursor table and the NCE sensitivity check, 2026-12-22

Same tool checkout and settings as the NCE 28 fit, 2 h 05 min, `exit=0`. Output
`encyclopedia\loq_nce33\figuresofmerit.csv` (119,463 rows); species joined the same way
(all rows matched) into `figuresofmerit_with_species.csv`.

| Species | Precursors | Finite LOD | Finite LOQ | Median LOQ | `no_lod` | `loq_no_crossing` | `loq_at_lod` | `below_min_detections` |
|---|---|---|---|---|---|---|---|---|
| human | 73,350 | 63,927 | 21,558 | 0.301 | 8,135 | 42,369 | 533 | 1,288 |
| yeast | 46,110 | 1,542 | 132 | 0.057 | 44,483 | 1,410 | 114 | 85 |
| other | 3 | 2 | 1 | - | 1 | 1 | 1 | 0 |

Human rows, NCE 28 against NCE 33 on the same 73,350 keys
(`scratchpad/nce33_and_compare.py`):

| | NCE 28 | NCE 33 | both finite | only 28 | only 33 | neither |
|---|---|---|---|---|---|---|
| finite LOD | 64,432 | 63,927 | 61,336 | 3,096 | 2,591 | 6,327 |
| finite LOQ | 23,122 | 21,558 | 19,780 | 3,342 | 1,778 | 48,450 |

On the precursors where both fits give a value, the paired ratio is centred on 1:
log2(LOQ28/LOQ33) median 0.000, IQR (-0.27, +0.09), 92% within 2x, 49% lower at NCE 28,
16% identical; log2(LOD28/LOD33) median 0.000, IQR (-0.49, +0.40), 68% within 2x.
Medians on the both-finite set: LOQ 0.244 (28) vs 0.275 (33); LOD 0.0967 vs 0.0970.
The `notes` crosstab moves 3,025 rows from a finite LOQ at NCE 28 to `loq_no_crossing` at
NCE 33 and 1,520 the other way; `below_min_detections` (1,288) is identical, as expected
since detection comes from the DIA-NN RTs, not from the NCE.

Reading: NCE 28 (the `-estimateNCE` recommendation) gives about 7% more human precursors
with a finite LOQ and slightly lower LOQs on the shared set, so the reintegration is
modestly sensitive to the NCE and the estimate is the better choice. The differences are
within the fit noise for any one precursor, so figures made from either table would look
the same; the NCE 28 table is the one to carry forward.

## DIA-NN table regenerated locally, and EncyclopeDIA against DIA-NN, 2026-12-22

`diann_report_noYEAST.tsv`: 1,343,535 of 2,981,392 report rows kept, 73,465 distinct
`Precursor.Id`, 42 runs. Fit with the same checkout and settings, 1 h 48 min, `exit=0`,
`encyclopedia\loq_diann\figuresofmerit.csv` (73,465 rows; all keys matched the species
map: 73,462 human, 3 `TRYP_PIG`). Against the paper's provenance counts for
`main/bruker_60spd.csv` (`docs/fom_provenance.md`, counted 2026-11-25 at `44e1765`):

| | provenance | regenerated at `5a4649b` |
|---|---|---|
| rows | 73,465 | 73,465 |
| empty (+ `no_lod`, a code `44e1765` did not have) | 58,936 | 44,342 + 14,595 = 58,937 |
| `loq_no_crossing` | 8,249 | 8,248 |
| `loq_at_lod` | 4,984 | 4,984 |
| `below_min_detections` | 1,296 | 1,296 |

One row moved between `loq_no_crossing` and the empty/`no_lod` group; everything else is
identical, so the local regeneration stands in for the paper's table. Finite LOD 57,574,
finite LOQ 49,326, median LOQ 0.116.

Human precursors, EncyclopeDIA NCE 28 against DIA-NN on the harmonized key (elib
`AAC[+57.0214635]K_2` <-> DIA-NN `AAC(UniMod4)K2`; 73,350 shared, 115 DIA-NN-only = the
112 dropped human keys + 3 `TRYP_PIG`; `scratchpad/diann_compare.py`, joined table
`encyclopedia\compare_nce28_vs_diann_human.csv`):

| | EncyclopeDIA | DIA-NN | both finite | only EncyclopeDIA | only DIA-NN |
|---|---|---|---|---|---|
| finite LOD | 64,432 | 57,484 | 52,751 | 11,681 | 4,733 |
| finite LOQ | 23,122 | 49,254 | 14,132 | 8,990 | 35,122 |

On the both-finite set the medians are LOD 0.100 vs 0.030 and LOQ 0.360 vs 0.027;
log2(EncyclopeDIA/DIA-NN) has median 1.79 for LOD (26% within 2x) and 2.96 for LOQ (13%
within 2x, 4.6% lower in EncyclopeDIA). The `notes` crosstab sends 30,778 precursors from
`loq_no_crossing` in EncyclopeDIA to a finite LOQ in DIA-NN. So the reintegrated table
gives fewer and higher limits, by about 8x at the LOQ.

### Why: the reintegrated table is a thinned copy of the DIA-NN table

Cell-level check on the 73,350 x 42 human grid (`scratchpad/cells.py`,
`scratchpad/zero_cells.py`):

- An EncyclopeDIA value exists only where DIA-NN reported that precursor in that run:
  P(area > 0 | no DIA-NN row) = 0.000. `-reintegrate` writes one `peptidequants` entry per
  report row (2,977,466 entries for 2,981,392 rows); it does not integrate the runs DIA-NN
  did not identify. The `below_min_detections` gate therefore reads DIA-NN's detection
  call in both tables (1,288 vs 1,296, the difference being dropped keys).
- Of the 1,341,715 DIA-NN-identified human cells, 858,704 (64%) come back with a
  positive area and 483,011 (36%) come back as zero. The loss is at every level: at the
  top point DIA-NN identifies 96% of cells and EncyclopeDIA keeps 72% (75% of identified);
  at 0.01 it is 16% vs 9%. Per precursor, 71,421 of 73,350 have fewer nonzero runs in
  EncyclopeDIA, none has more, 1,214 are all-zero (940 of them identified by DIA-NN in
  6+ runs). Median nonzero spiked levels 5 vs 7; precursors with 3+ nonzero levels 65,078
  vs 72,047.
- In the elib every zero cell has `NumberOfQuantIons = 0`, and every positive cell has
  `BestFragmentCorrelation >= 0.90` (mean 0.97) while the zero cells average 0.54 (max
  0.95). This is consistent with a quant-ion selection gate at correlation 0.9: when no
  fragment chromatogram passes it, the cell gets no quant ions and a zero area, not a
  background-subtracted integral. Unverified against the EncyclopeDIA source; a question
  for Brian.
- Where both tables have a value, log10 areas correlate at r = 0.81 and the EncyclopeDIA
  area is about 4.5x lower (median log10 ratio -0.65), as expected for fragment-only
  quant ions after background subtraction.

Reading: as run, the comparison is not EncyclopeDIA-vs-DIA-NN quantification on the same
points. The reintegrated table has strictly fewer data points than the DIA-NN table and
loses a third of the identified cells, mostly at the low end, so it cannot reach lower
limits and the higher LOD/LOQ follow from the thinning, not from the integration. Two
settings to ask about before any figure uses this table: (1) whether reintegration can
integrate every run at the predicted or aligned RT rather than only the DIA-NN-reported
rows, which is what would give the noise plateau a value instead of a zero-fill; (2) the
quant-ion correlation gate (0.9 by the elib) and whether it can be relaxed for calibration
curves, where a low-concentration point is expected to correlate poorly.

## Status

- [x] EncyclopeDIA installed; `-reintegrate` exercised end to end on the 3-run subset
      (parquet accepted, 0 unmatched rows, 3/3 raw files mapped, predictions local).
- [x] Full 42-run parquet written (`diann_report_60SPD.parquet`, 2,981,392 rows).
- [x] All 42 runs staged to `D:\data\250310_CalCurve_HumanYeast_Desnaux_60SPD\raw` (160 GB;
      log `stage_raw.log`); tarballs deleted after extraction.
- [x] Full reintegration pass 1 at NCE 33: 2 h 9 min, `exit=0`, 2,977,466 entries, 42 runs.
- [x] `-estimateNCE` on the pass-1 elib: recommended NCE 28 (within-0.005 band 22-31; 33 is
      just outside it).
- [x] Pass 2 at `-defaultNCE 28`: 2 h 29 min, `exit=0`, `desnaux_60SPD_nce28.reintegrated.elib`.
- [x] Submodule `matrix-matched_calcurves` moved to origin/master `5a4649b` (uncommitted
      pointer change); `tqdm` added to `.venv`.
- [x] LOD/LOQ on the NCE 28 precursor table (`loq_nce28`, 2 h 43 min); species joined.
- [x] LOD/LOQ on the NCE 33 table (`loq_nce33`, 2 h 05 min); NCE 28 gives ~7% more finite
      human LOQs, paired ratios centred on 1. NCE 28 table carried forward.
- [x] DIA-NN human-only table regenerated locally (`loq_diann`, 1 h 48 min); matches the
      paper's provenance counts to within one row.
- [x] EncyclopeDIA-vs-DIA-NN comparison on the harmonized key: reintegrated LOQs ~8x higher
      and half as many finite, because the reintegrated table only covers DIA-NN-reported
      cells and zeroes 36% of those (quant-ion correlation gate, consistent with 0.9).
- [ ] Ask Brian: integrate every run (not only reported rows) and relax/expose the quant-ion
      correlation gate; then rerun pass 2 and the fit.
