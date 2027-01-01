#!/usr/bin/env bash
# After pass 1 exits cleanly: estimate the optimal NCE from the pass-1 elib and one raw
# file (Brian's recommended order), then export the precursor-level wide table.
set -u
ROOT="D:/data/250310_CalCurve_HumanYeast_Desnaux_60SPD"
JAVA="D:/tools/EncyclopeDIA/jre/bin/java.exe"
JAR="D:/tools/EncyclopeDIA/encyclopedia-6.12.15.jar"
PY="D:/projects/2026_calcurve_paper/.venv/Scripts/python.exe"
ELIB="$ROOT/encyclopedia/desnaux_60SPD_nce33.reintegrated.elib"
P1LOG="$ROOT/encyclopedia/desnaux_60SPD_nce33.reintegrate.log"
NCELOG="$ROOT/encyclopedia/desnaux_60SPD_nce33.estimateNCE.log"
RAW="$ROOT/raw/250310_Ultra_HumanYeast_Desnaux_100ng_75ms_60SPD_A_R1_DIA.d"
export PYTHONIOENCODING=utf-8
echo "[$(date +%H:%M:%S)] waiting for pass 1 to exit"
until grep -q "^exit=" "$P1LOG" 2>/dev/null; do sleep 60; done
rc=$(grep "^exit=" "$P1LOG" | tail -1 | cut -d= -f2)
if [ "$rc" != "0" ] || [ ! -s "$ELIB" ]; then echo "pass 1 failed (rc=$rc); stopping"; exit 2; fi
echo "[$(date +%H:%M:%S)] pass 1 ok; estimating NCE"
"$JAVA" -Xmx24g -jar "$JAR" -estimateNCE -l "$ELIB" -i "$RAW" > "$NCELOG" 2>&1
echo "exit=$?" >> "$NCELOG"
grep -i "nce" "$NCELOG" | grep -iv "thermo" | tail -5
echo "[$(date +%H:%M:%S)] exporting wide tables"
"$PY" D:/projects/2026_calcurve_paper/tools/encyclopedia/elib_to_peptides_txt.py "$ELIB" "$ELIB.precursors.txt" --precursors
"$PY" D:/projects/2026_calcurve_paper/tools/encyclopedia/elib_to_peptides_txt.py "$ELIB" "$ELIB.peptides.txt"
echo "[$(date +%H:%M:%S)] done"
