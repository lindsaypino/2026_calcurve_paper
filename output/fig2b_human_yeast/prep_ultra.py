"""Filter the existing Ultra human+yeast DIA-NN report (250515_CalCurve_HumanYeast_Timbaux)
to human precursors in the 42 curve runs, and write the report + map calculate-loq.py reads.

The 12 blanks are dropped: they are not dilution points. The zero point stays level N (0% human).
Streams line by line, so memory use stays small.

--check-60spd: apply the same human filter to the local 60SPD report and compare its row
count with the committed-recipe input diann_report_noYEAST.tsv.
"""
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).parent
B = Path("G:/My Drive/Lindsay Pino/proj/2023_bruker_ultra/data/asms/60SPD")
AN = {"A": 1, "B": 0.7, "C": 0.5, "D": 0.3, "E": 0.1, "F": 0.07, "G": 0.05,
      "H": 0.03, "I": 0.01, "J": 0.007, "K": 0.005, "L": 0.003, "M": 0.001, "N": 0}


def rows(path, cols):
    with open(path, encoding="utf-8", newline="") as f:
        head = f.readline().rstrip("\r\n").split("\t")
        ix = [head.index(c) for c in cols]
        for line in f:
            p = line.rstrip("\r\n").split("\t")
            assert len(p) == len(head), "column count changed"
            yield [p[i] for i in ix]


if "--check-60spd" in sys.argv:
    for name in ("diann_report.tsv", "diann_report_noYEAST.tsv"):
        c = Counter("YEAST" in r[0] for r in rows(B / name, ["Protein.Names"]))
        print(name, "human/other", c[False], "yeast", c[True], flush=True)
    sys.exit()

runs, curve, seen_rows = {}, {}, Counter()
kept, zero, bad, seen, precs = 0, 0, 0, set(), set()
levels = Counter()
with open(HERE / "ultra_report_human.tsv", "w", encoding="utf-8", newline="") as out:
    out.write("File.Name\tPrecursor.Id\tStripped.Sequence\tPrecursor.Quantity\n")
    for fn, prot, pid, seq, qty in rows(HERE / "ultra_250515_diann_report.tsv",
                                        ["File.Name", "Protein.Names", "Precursor.Id", "Stripped.Sequence", "Precursor.Quantity"]):
        if fn not in runs:
            runs[fn] = re.split(r"[\\/]", fn)[-1]
            m = re.search(r"_60SPD_([A-N])_R\d", runs[fn])
            curve[fn] = m.group(1) if m else None
        yeast = "YEAST" in prot
        seen_rows[yeast] += 1
        if yeast or curve[fn] is None:
            continue
        try:
            zero += float(qty) == 0
        except ValueError:
            bad += 1
        seen.add(hash((runs[fn], pid)))
        precs.add(pid)
        levels[curve[fn]] += 1
        kept += 1
        out.write(f"{runs[fn]}\t{pid}\t{seq}\t{qty}\n")
print("rows human/other", seen_rows[False], "yeast", seen_rows[True])
print("runs", len(runs), "curve runs", sum(v is not None for v in curve.values()),
      "excluded", sorted(runs[r] for r in runs if curve[r] is None))
print("kept", kept, "precursors", len(precs), "zero qty", zero, "unparsed qty", bad, "duplicate precursor/run", kept - len(seen))
print("rows per level", dict(sorted(levels.items())))
with open(HERE / "ultra_map.csv", "w", encoding="utf-8", newline="") as f:
    f.write("filename,concentration\n")
    for r, lv in sorted(curve.items(), key=lambda x: runs[x[0]]):
        if lv:
            f.write(f"{runs[r]},{AN[lv]}\n")
print("wrote ultra_report_human.tsv and ultra_map.csv")
