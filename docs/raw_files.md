# Raw files behind each figure

Which raw MS files the paper uses, and whether each still needs depositing. Checked against the
figures and legends in the manuscript draft on 2026-12-31. Update this file when a figure changes
data set.

[`data/raw_files.csv`](../data/raw_files.csv) lists every timsTOF dilution curve and HeLa load run
(306) by file name. The data sets that other groups acquired are listed here only.

## To deposit: timsTOF runs

One PRIDE submission, 306 runs, about 650 GB. None is deposited yet.

| series (`data/raw_files.csv`) | instrument | method | runs | figures |
|---|---|---|---|---|
| `SCP_11min` | timsTOF SCP | 100 SPD (11 min), 75 ms | 42 | 1C, 2A |
| `SCP_22min` | timsTOF SCP | 60 SPD (22 min), 75 ms | 42 | 1C, 2A |
| `Ultra_60SPD` | timsTOF Ultra | 60 SPD, 75 ms | 42 | 1C, 2B |
| `UltraII_60SPD` | timsTOF Ultra II | 60 SPD, 75 ms | 42 | 1C, 2B, 2C, S1, S2, S7 |
| `UltraII_100SPD` | timsTOF Ultra II | 100 SPD, 50 ms | 42 | S1, S2 |
| `Ultra2023_75ms` | timsTOF Ultra | 60 SPD, 75 ms | 42 | 1C |
| `Ultra2023_50ms` | timsTOF Ultra | 60 SPD, 50 ms (reinjections) | 42 | S1, S2, S3 |
| `HeLa_load` | timsTOF Ultra II | 60 SPD, 100 to 1000 ng HeLa, ion charge control off and on | 12 | S9 |

Each dilution curve is human in yeast at 14 levels (A to N), three replicates each. The times in ms
are TIMS accumulation times.

- **`Ultra2023_75ms`, level N:** the three pure-yeast runs were acquired with the 50 ms method,
  although their names say 75 ms.
- **`UltraII_100SPD`** is no longer in Fig 2A, but S1 and S2 still use it.

## Data sets from other groups

| data set | instrument | runs | figures | status |
|---|---|---|---|---|
| Exploris 480 DIA, 15-point curve | Exploris 480 | 15 | 1B, S7, S10 (planned) | not deposited; waiting on the raw files from the group that acquired them |
| IL-15/IL-2 PRM, 9-point curve | Stellar | 9 | S7, S10 (planned) | already public with Shannon et al. 2025 ([PXD052847](https://www.omicsdi.org/dataset/panorama/PXD052847), [MSV000094904](https://www.omicsdi.org/dataset/massive/MSV000094904)); cite, do not redeposit |
| SIS peptide curves | timsTOF Ultra | 15 | S8 | not deposited here; deposition not settled with the group that acquired them |

Run names for these are in `data/maps/exploris_filenamemap.csv`, `data/maps/il15_filenamemap.csv` and
`output/sis_run/sis_ultra_map.csv`.

## No raw files to deposit

- **Fig 1A and S5 (C, D)** use the sample data in the
  [`matrix-matched_calcurves`](https://github.com/lindsaypino/matrix-matched_calcurves) repository.
- **S4, S5 (A, B) and S6** are simulations.
