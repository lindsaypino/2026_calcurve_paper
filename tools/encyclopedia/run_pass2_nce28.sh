#!/usr/bin/env bash
# Pass 2 of the Desnaux 60SPD reintegration at the NCE recommended by -estimateNCE (28),
# then the wide-table exports and the LOD/LOQ run on the precursor-level table.
set -u
ROOT="D:/data/250310_CalCurve_HumanYeast_Desnaux_60SPD"
JAVA="D:/tools/EncyclopeDIA/jre/bin/java.exe"
JAR="D:/tools/EncyclopeDIA/encyclopedia-6.12.15.jar"
REPO="D:/projects/2026_calcurve_paper"
PY="$REPO/.venv/Scripts/python.exe"
NCE=28
OUT="$ROOT/encyclopedia/desnaux_60SPD_nce${NCE}.reintegrated.elib"
LOG="$ROOT/encyclopedia/desnaux_60SPD_nce${NCE}.reintegrate.log"
export PYTHONIOENCODING=utf-8

echo "[$(date +%H:%M:%S)] launching pass 2 (NCE $NCE) -> $OUT"
rm -f "$OUT"
"$JAVA" -Xmx24g -jar "$JAR" -reintegrate \
  -i "$ROOT/encyclopedia/diann_report_60SPD.parquet" \
  -rawDirectory "$ROOT/raw" \
  -o "$OUT" \
  -defaultNCE $NCE \
  -ptol 25 -ptolunits ppm -smoothIntegrations false -subtractBackground true \
  > "$LOG" 2>&1
rc=$?
echo "exit=$rc" >> "$LOG"
echo "[$(date +%H:%M:%S)] pass 2 finished rc=$rc"
if [ "$rc" != "0" ] || [ ! -s "$OUT" ]; then echo "pass 2 failed; stopping"; exit 2; fi

echo "[$(date +%H:%M:%S)] exporting wide tables"
"$PY" "$REPO/tools/encyclopedia/elib_to_peptides_txt.py" "$OUT" "$OUT.precursors.txt" --precursors
"$PY" "$REPO/tools/encyclopedia/elib_to_peptides_txt.py" "$OUT" "$OUT.peptides.txt"

echo "[$(date +%H:%M:%S)] LOD/LOQ on precursor table"
mkdir -p "$ROOT/encyclopedia/loq_nce${NCE}"
cd "$REPO"
"$PY" tools/matrix-matched_calcurves/bin/calculate-loq.py \
  "$OUT.precursors.txt" data/maps/bruker_60spd_map.csv \
  --model auto --plot n --min_noise_points 2 --min_saturation_points 2 \
  --min_detections 3 --n_threads 6 \
  --output_path "$ROOT/encyclopedia/loq_nce${NCE}" \
  > "$ROOT/encyclopedia/loq_nce${NCE}/calculate-loq.log" 2>&1
echo "loq exit=$?" >> "$ROOT/encyclopedia/loq_nce${NCE}/calculate-loq.log"
tail -n 5 "$ROOT/encyclopedia/loq_nce${NCE}/calculate-loq.log"
echo "[$(date +%H:%M:%S)] done"
