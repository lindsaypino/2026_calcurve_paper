# Matrix-matched calibration curves — paper figures

Figure-generation code for the JASMS matrix-matched calibration curves paper. The
LOD/LOQ/**ULOQ** algorithm itself lives in a separate repository, pinned here as a
submodule ([`matrix-matched_calcurves`](https://github.com/lindsaypino/matrix-matched_calcurves)).

**Tool version.** The submodule is pinned at **`44e1765`** ("min-detections-gate":
the `--min_detections` gate that stops fabricated LOD/LOQ on sparse DIA-NN inputs).
The eight DIA-NN figures of merit in `data/figuresofmerit/` were regenerated against this
pin. The two EncyclopeDIA sets were made with `6a017bb`; the gate does not affect them,
because their input has a value at every run. [`docs/fom_provenance.md`](docs/fom_provenance.md) records,
per CSV, the exact input, concentration map, `min_noise_points`, and producing commit.
`legacy_mnp2/` stays frozen at the original pre-fix tool by design (only the RT / m/z / abundance figure plots it).

> **What's left to do:** see the [open issues](https://github.com/lindsaypino/2026_calcurve_paper/issues).

## Layout

```
config.yaml              central paths (edit `raw:` for your machine)
requirements.txt         figure-making dependencies
run_all.py               regenerate every figure
src/                     shared code
  style.py               vizta 'talk' theme + talusbio palette (the ONE style source)
  fom_io.py              load figures-of-merit CSVs + config
  prep_curves_pep.py     reshape the Bruker separate-search CURVES_pep files
  drop_shared_sequences.py   human-only figures of merit for Fig 2, S1 and two figures not in the paper
figures/                 one script per panel (import src)
data/
  figuresofmerit/        LOD/LOQ/ULOQ outputs — GITIGNORED (manuscript supplemental
                         tables); reproduce locally (see "Regenerating the
                         figures-of-merit" below)
    main/                mnp=2 (Exploris mnp=2, IL15 mnp=0) — the paper's main panels
    fig2/                main/ sets without peptides that human and yeast share (Fig 2)
    supp_mnp0/           DIA-NN datasets re-run at min_noise_points=0
    supp_mnp0_human/     the same, without shared peptides (S1)
    legacy_mnp2/         original pre-fix outputs (NOT reproducible here)
  maps/                  filename -> concentration maps (tracked; recipe inputs)
  raw_files.csv          every timsTOF run the paper uses, with the figures it is in
  raw/                   (gitignored) large MS data — see config.yaml
tools/matrix-matched_calcurves/   the LOD/LOQ tool (submodule, pinned)
output/                  generated figures (gitignored), plus small tracked run inputs:
  sis_run/               SIS peptide-response curve: inputs, maps, figures of merit
  hela_load_series/      HeLa load series, ICC on/off (Supp S7): per-run ion currents
  fig2b_human_yeast/     scripts for the Fig 2A and 2B reports (human + yeast searches), 2B map
docs/                    figure_manifest.md (panel -> script -> data -> settings),
                         raw_files.md (raw files behind each figure, deposit status),
                         fom_provenance.md, diagnostics.md, method notes
```

## Setup

```bash
git clone --recurse-submodules <this repo>
# or, if already cloned:  git submodule update --init --recursive
python -m venv .venv && . .venv/Scripts/activate   # Windows; use bin/activate on *nix
pip install -r requirements.txt
pip install -r tools/matrix-matched_calcurves/requirements.txt   # the LOD/LOQ tool
```

## Regenerate figures

Figures read `data/figuresofmerit/` (gitignored). First populate it — drop in the
manuscript supplemental FOM tables, or regenerate from raw data (see below):

```bash
python -m src.drop_shared_sequences   # once: makes fig2/ and supp_mnp0_human/ (needs the search FASTA)
python run_all.py             # panels that need no raw MS data (FOM CSVs, simulations, S6, S7)
python run_all.py --with-raw  # also the example-curve / RT-m/z-abundance figures (need raw MS data)
```

Once the FOM CSVs are present, most panels regenerate in seconds — no multi-GB
DIA-NN reports or multi-hour LOD/LOQ runs. Only the example-curve figures (Fig 1B
examples, the RT/m/z/abundance supplement, linear ULOQ examples) refit raw data and need `config.yaml → raw:`
to point at the MS data on your machine.

## Regenerating the figures-of-merit

The FOM CSVs (`data/figuresofmerit/`, gitignored) are distributed with the manuscript
as supplemental tables, alongside the raw `diann_report` outputs. To regenerate one
from its raw input, run the pinned tool:

```bash
python tools/matrix-matched_calcurves/bin/calculate-loq.py \
    <input> <map.csv> --model auto --plot n \
    --min_noise_points <N> --min_saturation_points 2 --output_path <dir>
# then rename/move the resulting figuresofmerit.csv to data/figuresofmerit/<...>.csv
```

Per dataset (paths relative to the Google Drive roots in `config.yaml`; `A` =
`2025_calcurves_asms/data`, `B` = `2023_bruker_ultra/data`):

| output CSV | dataset directory | input file | `min_noise_points` |
|---|---|---|---|
| `main/exploris_dia.csv`   | `A/Exhausted_CD8_DimethylBackground_DIA_Exploris480` | `calcurve2_KBB.elib.peptides.txt` | 2 |
| `main/il15_prm.csv`       | `A/IL15_IL2_stimulated_CD8_Curves` | `50perCycle_Quant.elib.peptides.txt` | **0** (single injection) |
| `main/bruker_scp_11min_hy.csv` (Fig 2A) | 11 min timsTOF SCP search output | `diann_report.tsv` § | 2 |
| `main/bruker_scp_22min_hy.csv` (Fig 2A) | 22 min timsTOF SCP search output | `diann_report.tsv` § | 2 |
| `main/bruker_60spd.csv` (Fig 2C) | `B/asms/60SPD`    | `diann_report_noYEAST.tsv` | 2 |
| `main/bruker_100spd.csv` (LOD recovery count) | `B/asms/100SPD`   | `diann_report_noYEAST.tsv` | 2 |
| `main/bruker_ultra_50ms_hy.csv` (LOD recovery count) | 50 ms timsTOF Ultra search output | `diann_report.tsv` § | 2 |
| `main/bruker_60spd_pr.csv` (Fig 2C) | `B/asms/60SPD_pr` | `diann_report.pr_matrix_noYEAST.tsv` | 2 |
| `main/bruker_ultra_hy.csv` (Fig 2B) | `250515_CalCurve_HumanYeast_Timbaux` search output | `diann_report.tsv` § | 2 |
| `main/bruker_ultraII_hy.csv` (Fig 2B) | `B/asms/60SPD` | `diann_report.tsv` § | 2 |
| `main/bruker_ultra_{50,75}ms_noN.csv` (accumulation time; not in the paper) | 50 and 75 ms timsTOF Ultra search output | `diann_report.tsv`, human precursors, without level N | 2 |
| `main/bruker_ultraII.csv` (S5 only) | `B/250320_Desnaux_UltraII_HumanYeast_22min` | `UltraII_60spd_100ng_CURVES_pep.tsv` † | 2 |
| `supp_mnp0/bruker_{60,100}spd.csv` (S1) | `B/asms/{60,100}SPD` | `diann_report_noYEAST.tsv` | **0** |

The DIA-NN sets also need `--min_detections 3`. Maps are in `data/maps/`; the Ultra map for Fig 2B is `output/fig2b_human_yeast/ultra_map.csv`.
**§** Unfiltered report, yeast included; yeast is removed after the fit. See
[`docs/fom_provenance.md`](docs/fom_provenance.md).
**†** Hand-merged per-point `CURVES_pep` file; reshape into a DIA-NN report + A–N map first:
`python -m src.prep_curves_pep <CURVES_pep.tsv> report.tsv map.csv`, then run the tool
on `report.tsv map.csv`. **Known problem:** this step drops empty values, so dilution
levels with no reported human precursor never reach the tool. See
[`docs/lod_missingness_note.md`](docs/lod_missingness_note.md); do not use it for new
datasets.

- **Fig 2, S1, the `min_noise_points` comparison and the accumulation-time figure read filtered sets**, in `fig2/` and `supp_mnp0_human/`.
  `src/drop_shared_sequences.py` makes them: it removes human precursors whose sequence also
  occurs in a yeast protein (I = L), and contaminants. The RT / m/z / abundance figure is not filtered.
- **Ultra vs Ultra II** are method-matched (60 SPD, 100 ng, 250310); the instrument
  identity is only the nickname — **Timbaux = Ultra**, **Desnaux = Ultra II**.
- `legacy_mnp2/` is from the ORIGINAL pre-fix tool;
  reproduce it only by checking out an earlier tool commit.
- Write tool output to **local disk**, not Google Drive — Drive rejects the tool's
  per-row `fsync` under concurrent writers (`OSError: Errno 22`).
