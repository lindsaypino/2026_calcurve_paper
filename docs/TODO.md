# TODO — what's left

Last updated 2026-12-29. Status of the paper's figures + analysis. All figure scripts run; the four
FOM-only panels reproduce pixel-identically, the three raw-data figures reproduce
the same content (see `run_all.py --with-raw`).

## Data / analysis
- [x] **Rerun Fig 2B on complete curves.** Done 2026-12-29. Both instruments were refit on the
      unfiltered `diann_report.tsv` from the human + yeast searches, and every human precursor
      now has all 14 levels. Counts and what changed are in
      [`lod_missingness_note.md`](lod_missingness_note.md).
- [x] **New data for Fig 2A.** Done 2026-12-29: timsTOF SCP at 11 vs 22 min, both at 75 ms, in
      place of Ultra II at 60 vs 100 SPD, which also differed in accumulation time.
- [x] **Remove peptides that human and yeast share from Fig 2.** Done 2026-12-29 for all six sets
      with `src/drop_shared_sequences.py`; counts in [`fom_provenance.md`](fom_provenance.md).
- [ ] **Fix or retire `src/prep_curves_pep.py`.** Fig 2B no longer uses it, but
      `fig_uloq_examples_linear.py` (S7) does, so the Ultra II examples there are still fit
      without the lowest levels.
- [ ] **Decide whether the EncyclopeDIA sets keep TIC normalization.** It changes the ULOQ:
      without it, about 30% fewer Exploris peptides have one. The ULOQ counts in the
      Results draft are blank until this is decided.
- [ ] **Decide whether to bump the tool submodule** from `44e1765` to current `master`
      before the final run. No figure of merit changes for the inputs used here; the
      differences are the `notes` codes (`no_lod`, stable failure codes), the ULOQ legend
      entry, a seeded plot resample and reader fixes. If bumped, update the commit in
      Methods and re-count the codes in [`fom_provenance.md`](fom_provenance.md).
- [x] **Regenerate all FOMs against the interpolated-readout tool.** Done 2026-09-23: all
      10 non-legacy CSVs regenerated against `6a017bb` (submodule `ffff0e8`), running one
      1.2 GB DIA-NN report at a time. LOD and ULOQ unchanged, LOQ shifts small; see
      [`fom_provenance.md`](fom_provenance.md) and
      [`loq_readout_change_impact.md`](loq_readout_change_impact.md). `legacy_mnp2` stays
      frozen.
- [x] **LOQ readout: decided and merged.** The CV crossing is now interpolated on a grid
      matched to the dilution design (log for a log-spaced series), with an explicit
      no-crossing outcome, replacing grid-snap on a uniform `linspace`. Merged as tool PR
      #23 (`6a017bb`); submodule bumped (`ffff0e8`). LOD and ULOQ unchanged; LOQ shifts
      small (see [`loq_readout_change_impact.md`](loq_readout_change_impact.md)). All FOMs
      were regenerated afterwards (item above).
- [x] **Separate Bruker dataset with a ULOQ** — located (`240610_SIS_peptide_response_
      Ultra_BC_refined`) and run through the tool. **It has no ULOQ in it**: the
      saturation clause fails 26/26 because the curves are still climbing at the top
      spike level (top step 2.2–2.8x vs nominal 3.0). Not a settings problem — needs
      acquisition above the current top point. Full write-up in
      [`docs/diagnostics.md`](diagnostics.md).
- [ ] **Decide the SIS dataset's fate** — no ULOQ panel, but two defensible supplements:
      "the Ultra's linear range extends past the top of a 5-point SIS curve", and/or the
      mnp=0 rescue demonstration (6/26 → 19/26 finite LODs). Collaborator has been asked
      whether higher spike levels are feasible.
- [ ] **Send the collaborator email** — draft at
      [`output/sis_run/sis_collaborator_update.md`](../output/sis_run/sis_collaborator_update.md),
      needs only `[Name]` filled in. It asks whether spike levels above the current top
      point are feasible, which is the only route to a real ULOQ from this experiment.
      It deliberately does *not* mention the `--min_saturation_points 1` workaround —
      keep it that way.
- [ ] **Audit `n_sat` behind the existing ULOQ panels** (Fig 1B distributions, Fig 2
      triptychs, the ULOQ example peptides). Untested, and an example peptide resting on
      a thin plateau would be a weak feature. Needs a machine that has
      `data/figuresofmerit/` and the raw inputs. See [`docs/diagnostics.md`](diagnostics.md).
- [ ] *(optional)* Regenerate `asms/ultra` with the **new code at mnp=2** so the RT/m/z/abundance
      supplement's (formerly Fig 3) LOQ comes from a current-tool FOM instead of `legacy_mnp2/bruker_ultra.csv`
      (the original pre-fix output). Cosmetic — values are close.

## Manuscript text
- [x] **Methods:** in the draft (checked 2026-12-29). Was: describe the algorithm changes — trilinear (noise+linear+
      saturation) fit + `--min_saturation_points` + the ULOQ figure of merit; the
      `min_noise_points=0` rescue fix (compare vs lowest *nonzero* curve point);
      never-drop-a-peptide noted rows. Three things surfaced by the SIS work that
      Methods should also state (details in [`docs/diagnostics.md`](diagnostics.md)):
      the trilinear fit requires **≥5 distinct curve points**; the LOQ thresholds the CV
      of bootstrap-resampled *means* rather than raw replicate CV (~1.7x apart at n=3);
      and LOQ is CV-gated while ULOQ is purely geometric.
- [ ] **Results / Fig 2: replace the figure, legend and counts in the draft.** New counts, from
      `data/figuresofmerit/fig2/`:
      - 2A, SCP 11 / 22 min: finite LOD 21,291 / 21,978 (**+3%**); LOQ 16,997 / 18,599
        (**+9%**); ULOQ 382 / 163.
      - 2B, Ultra / Ultra II: finite LOD 43,998 / 57,382 (**+30%**); LOQ 36,434 / 49,153
        (**+35%**); ULOQ 10,287 / 16,401.
      - 2C, report / `pr_matrix`: finite LOD 57,382 / 65,238; LOQ 49,153 / 46,221; ULOQ
        16,401 / 10.

      Methods also needs to change: the 2A dataset and its 75 ms accumulation, the 2B searches
      (now one human + yeast search of all levels), and the shared-peptide filter. The text
      should say that 2B Ultra II and the 2C report are the same data.
- [ ] Confirm the instrument nickname mapping for Fig 2B: **Timbaux = Ultra**,
      **Desnaux = Ultra II** (both filenames say "Ultra" = product family).
- [x] **Methods/limitations: search-engine missingness sets the LOD.** The zero-fill and
      the gate are in Methods, and Results gives the counts with and without the gate. DIA-NN reports a
      row only where a precursor is identified; the tool backfills missing cells with zero,
      which fabricates a noise plateau for sparse peptides and pins their LOD to a dilution
      level. EncyclopeDIA integrates the background so its matrix is dense and does not show
      this. Inflates the Bruker detection counts. Write-up + numbers in
      [`lod_missingness_note.md`](lod_missingness_note.md).
- [x] **Fig 2A: accumulation time.** The 60 SPD runs used 75 ms and the 100 SPD runs 50 ms,
      so 2A does not isolate gradient length. Stated in Methods and Results. Superseded
      2026-12-29: the new 2A uses 75 ms for both gradients, so that text must go.
- [ ] Fill the remaining `[n]` counts in Results: Exploris and PRM ULOQ, PRM LOQ, and the
      LODs recovered at `min_noise_points=0`.

## Figures
- [x] **Fig 2: render and check the fourth box-and-whisker panel (raised 2026-08-31).** Checked
      2026-12-29 on the new Figure 2, which is now one single-column image
      (`output/FIG2_triptychs.png`, 3.25 in wide) with the box plots under each density.
      The edit to `figures/fig02_triptychs.py` is committed (`92583dc`, on `master`):
      each triptych now has four axes, the three FOM densities plus a panel repeating
      them as box-and-whisker pairs (1.5x IQR whiskers, fliers hidden because n is in
      the thousands). The draft legend already describes the box plots.
- [ ] Coauthor review of example-peptide selection and panel labels.
- [x] Order of the supplements: S1–S8 have legends in the draft; the numbers are in
      [`figure_manifest.md`](figure_manifest.md). S8 (SIS examples) waits on the SIS decision
      above.

## Repo
- [x] Push the figure-port commit.
- [x] Add a `LICENSE`. Apache-2.0 (matches the pinned tool), copyright 2026 Lindsay K. Pino.
- [ ] Point `config.yaml → raw:` at wherever the MS data lives for anyone reproducing
      the raw-data figures (`run_all.py --with-raw`). The SIS entries still point at a
      local `Downloads` path — move to the Drive root once the data lands there. (Left
      as-is for now; `config.yaml` is machine-local and edited per machine.)
- [x] Dead references dropped: `figures/fig03_loq_model.py` (never written) removed from
      `figure_manifest.md`; `build_fom.py` (never existed) repointed to the
      "Regenerating the figures-of-merit" instructions in README + `.gitignore`;
      `scikit-learn` removed from `requirements.txt` (no `sklearn` usage in the code).
      Also refreshed the README "Tool version" paragraph (pin `44e1765`, all 10 FOMs
      regenerated).

## Done
- [x] **Resampling scheme: keep case resampling.** Stratified, wild and Bayesian were
      implemented and scored against a simulated ground truth; case resampling — what
      the tool already does — is the best calibrated of the four (bootstrap CV / true
      CV of 0.96–0.97 against 0.80–0.86), and every alternative understates
      uncertainty by 15–20%. The `--bootstrap` flag written for that evaluation was
      deliberately reverted. See `SUPP_bootstrap_calibration` and the note; the tool
      repo's `doc/TODO.md` records it so it is not reopened.
- [x] **Three methods supplements** (`SUPP_bootstrap_calibration`,
      `SUPP_curve_spacing`, `SUPP_loq_readout`) — simulation-based, no raw data
      needed, registered in `run_all.py` and the figure manifest.
- [x] Fig 1B (distributions + examples), Fig 2A/2B/2C LOD/LOQ/ULOQ triptychs,
      before/after + tier supplements, ULOQ linear examples. Fig 3 moved to the supplement
      (S3).
- [x] **SIS good/bad/ugly example-curve figure** (`figures/supp_sis_examples.py`).
- [x] Tool changes (trilinear/ULOQ, mnp=0 rescue, noted rows) committed + pinned.
- [x] Repo scaffolded, smoke-tested, initial commit pushed.
