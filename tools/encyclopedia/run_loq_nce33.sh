#!/usr/bin/env bash
# LOD/LOQ fit on the NCE 33 (pass 1) precursor table, queued behind the NCE 28 fit so the
# two heavy jobs do not run at once.
set -u
ROOT="D:/data/250310_CalCurve_HumanYeast_Desnaux_60SPD"
REPO="D:/projects/2026_calcurve_paper"
PY="$REPO/.venv/Scripts/python.exe"
IN="$ROOT/encyclopedia/desnaux_60SPD_nce33.reintegrated.elib.precursors.txt"
OUTDIR="$ROOT/encyclopedia/loq_nce33"
WAITLOG="$ROOT/encyclopedia/loq_nce28/calculate-loq.log"
export PYTHONIOENCODING=utf-8
echo "[$(date +%H:%M:%S)] waiting for the NCE 28 fit to exit"
until grep -q "^loq exit=" "$WAITLOG" 2>/dev/null; do sleep 120; done
echo "[$(date +%H:%M:%S)] NCE 28 fit exited; starting NCE 33 fit"
mkdir -p "$OUTDIR"
cd "$REPO"
"$PY" tools/matrix-matched_calcurves/bin/calculate-loq.py \
  "$IN" data/maps/bruker_60spd_map.csv \
  --model auto --plot n --min_noise_points 2 --min_saturation_points 2 \
  --min_detections 3 --n_threads 6 \
  --output_path "$OUTDIR" > "$OUTDIR/calculate-loq.log" 2>&1
echo "loq exit=$?" >> "$OUTDIR/calculate-loq.log"
tail -n 5 "$OUTDIR/calculate-loq.log"
echo "[$(date +%H:%M:%S)] done"
