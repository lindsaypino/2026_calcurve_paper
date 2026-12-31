# TODO — what's left

Last updated 2026-12-31.

## Data / analysis
- [ ] **Decide whether the EncyclopeDIA sets keep TIC normalization.** It changes the ULOQ:
      without it, about 30% fewer Exploris peptides have one. The ULOQ counts in the
      Results draft are blank until this is decided.
- [ ] **Decide whether to bump the tool submodule** from `44e1765` to current `master`
      before the final run. No figure of merit changes for the inputs used here; the
      differences are the `notes` codes (`no_lod`, stable failure codes), the ULOQ legend
      entry, a seeded plot resample and reader fixes. If bumped, update the commit in
      Methods and re-count the codes in [`fom_provenance.md`](fom_provenance.md).
- [ ] **Fix or retire `src/prep_curves_pep.py`.** Fig 2B no longer uses it, but
      `fig_uloq_examples_linear.py` (S7) does, so the Ultra II examples there are still fit
      without the lowest levels.
- [ ] **Audit `n_sat` behind the ULOQ panels** (Fig 1B distributions, Fig 2, the S7 example
      peptides). An example peptide resting on a thin plateau would be a weak feature. Needs a
      machine that has `data/figuresofmerit/` and the raw inputs. See
      [`diagnostics.md`](diagnostics.md).
- [ ] *(optional)* Regenerate `asms/ultra` with the current tool at mnp=2, so S3's LOQ no longer
      comes from `legacy_mnp2/bruker_ultra.csv`. Cosmetic — values are close.

## Manuscript text
- [ ] **Fig 2: check that the final figure, legend and text match the current data.** Counts from
      `data/figuresofmerit/fig2/`:
      - 2A, SCP 11 / 22 min: finite LOD 21,291 / 21,978 (**+3%**); LOQ 16,997 / 18,599
        (**+9%**); ULOQ 382 / 163.
      - 2B, Ultra / Ultra II: finite LOD 43,998 / 57,382 (**+30%**); LOQ 36,434 / 49,153
        (**+35%**); ULOQ 10,287 / 16,401.
      - 2C, report / `pr_matrix`: finite LOD 57,382 / 65,238; LOQ 49,153 / 46,221; ULOQ
        16,401 / 10.

      Methods should cover the 2A dataset (75 ms for both gradients), the 2B searches (one human
      + yeast search of all levels) and the shared-peptide filter. The text should say that 2B
      Ultra II and the 2C report are the same data, and explain 2B's ULOQs (see
      [`diagnostics.md`](diagnostics.md)).
- [ ] Fill the remaining `[n]` counts in Results: Exploris and PRM ULOQ, PRM LOQ, and the
      LODs recovered at `min_noise_points=0`.
- [ ] Confirm the instrument nickname mapping for Fig 2B: **Timbaux = Ultra**,
      **Desnaux = Ultra II** (both filenames say "Ultra" = product family).

## Figures
- [ ] **S8 (SIS curves): finish the final version.** Decided 2026-12-29: a small supplement with
      no ULOQ claim. `figures/supp_sis_examples.py` still draws the earlier version.
- [ ] Coauthor review of example-peptide selection and panel labels.

## Repo
- [ ] Point `config.yaml → raw:` at wherever the MS data lives for anyone reproducing
      the raw-data figures (`run_all.py --with-raw`). The SIS entries still point at a
      local `Downloads` path.

## Settled
Kept so these are not reopened; details are in the linked notes.

- **Fig 2A** is timsTOF SCP at 11 vs 22 min, both at 75 ms (2026-12-29). It replaced Ultra II at 60 vs
  100 SPD, which also differed in accumulation time.
- **Fig 2B** was rerun on all 14 levels (2026-12-29):
  [`lod_missingness_note.md`](lod_missingness_note.md).
- **Fig 2B stays, and the paper explains its ULOQs** as likely ion overload (2026-12-31):
  [`diagnostics.md`](diagnostics.md), S9.
- **Peptides shared by human and yeast** are removed from all Fig 2 sets:
  [`fom_provenance.md`](fom_provenance.md).
- **Search-engine missingness** and the detection gate:
  [`lod_missingness_note.md`](lod_missingness_note.md).
- **Resampling:** keep case resampling. **LOQ readout:** interpolated crossing with an explicit
  no-crossing outcome: [`loq_note.md`](loq_note.md).
- **SIS curves have no ULOQ**, and no settings change gives a sound one:
  [`diagnostics.md`](diagnostics.md).
- **Supplement numbers** S1–S9: [`figure_manifest.md`](figure_manifest.md).
