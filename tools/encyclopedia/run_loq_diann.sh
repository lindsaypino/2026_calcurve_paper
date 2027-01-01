#!/usr/bin/env bash
# Regenerate the paper's DIA-NN figures of merit (main/bruker_60spd.csv recipe) locally with
# the same tool checkout as the EncyclopeDIA fits, for a like-for-like comparison.
# Waits for the human-only report and for the NCE 33 fit to exit (one heavy job at a time).
set -u
ROOT="D:/data/250310_CalCurve_HumanYeast_Desnaux_60SPD"
REPO="D:/projects/2026_calcurve_paper"
PY="$REPO/.venv/Scripts/python.exe"
IN="$ROOT/diann/diann_report_noYEAST.tsv"
OUTDIR="$ROOT/encyclopedia/loq_diann"
export PYTHONIOENCODING=utf-8
echo "[$(date +%H:%M:%S)] waiting for noYEAST report and the NCE 33 fit"
until [ -f "$ROOT/diann/noyeast.done" ] && grep -q "^loq exit=" "$ROOT/encyclopedia/loq_nce33/calculate-loq.log" 2>/dev/null; do sleep 120; done
echo "[$(date +%H:%M:%S)] starting DIA-NN fit"
mkdir -p "$OUTDIR"; cd "$REPO"
"$PY" tools/matrix-matched_calcurves/bin/calculate-loq.py \
  "$IN" data/maps/bruker_60spd_map.csv \
  --model auto --plot n --min_noise_points 2 --min_saturation_points 2 \
  --min_detections 3 --n_threads 6 \
  --output_path "$OUTDIR" > "$OUTDIR/calculate-loq.log" 2>&1
echo "loq exit=$?" >> "$OUTDIR/calculate-loq.log"
echo "[$(date +%H:%M:%S)] done"
