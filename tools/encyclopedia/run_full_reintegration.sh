#!/usr/bin/env bash
# Pass 1 of the full Desnaux 60SPD reintegration (default NCE 33). Waits until all
# 42 raw folders are staged and no other EncyclopeDIA job is running, then launches.
set -u
ROOT="D:/data/250310_CalCurve_HumanYeast_Desnaux_60SPD"
JAVA="D:/tools/EncyclopeDIA/jre/bin/java.exe"
JAR="D:/tools/EncyclopeDIA/encyclopedia-6.12.15.jar"
OUT="$ROOT/encyclopedia/desnaux_60SPD_nce33.reintegrated.elib"
LOG="$ROOT/encyclopedia/desnaux_60SPD_nce33.reintegrate.log"
echo "[$(date +%H:%M:%S)] waiting for staging (42 runs) and for the smoke run to exit"
while true; do
  n=$(ls "$ROOT"/raw/*/analysis.tdf 2>/dev/null | wc -l)
  smoke_done=$(grep -c "^exit=" "$ROOT/encyclopedia/A_smoke.reintegrate.log" 2>/dev/null)
  stage_done=$(grep -c "^exit=0" "$ROOT/stage_raw.log" 2>/dev/null)
  if [ "$n" -eq 42 ] && [ "${smoke_done:-0}" -ge 1 ] && [ "${stage_done:-0}" -ge 1 ]; then break; fi
  if grep -q "^exit=[1-9]" "$ROOT/stage_raw.log" 2>/dev/null; then echo "staging failed; not launching"; exit 2; fi
  sleep 60
done
echo "[$(date +%H:%M:%S)] staged=$n, launching pass 1 -> $OUT"
rm -f "$OUT"
"$JAVA" -Xmx24g -jar "$JAR" -reintegrate \
  -i "$ROOT/encyclopedia/diann_report_60SPD.parquet" \
  -rawDirectory "$ROOT/raw" \
  -o "$OUT" \
  -ptol 25 -ptolunits ppm -smoothIntegrations false -subtractBackground true \
  > "$LOG" 2>&1
rc=$?
echo "exit=$rc" >> "$LOG"
echo "[$(date +%H:%M:%S)] pass 1 finished rc=$rc"
exit $rc
