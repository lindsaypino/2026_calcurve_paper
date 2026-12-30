"""Copy the columns calculate-loq.py reads from an unfiltered DIA-NN diann_report.tsv.
Every row is kept (all species, all runs, no FDR or empty-value filter) and values are copied as text.
Only the unused columns go: the tool discards them itself, but reading them needs much more memory.
usage: copy_report_columns.py <report> <map> <out.tsv> <out_species.csv>"""
import csv, sys
from collections import Counter
rep, mp, out, sp = sys.argv[1:]
mapped = {r["filename"] for r in csv.DictReader(open(mp, encoding="utf-8-sig"))}
C = ["File.Name", "Precursor.Id", "Stripped.Sequence", "Precursor.Quantity"]
runs, species, n, empty = Counter(), {}, 0, 0
with open(rep, encoding="utf-8", newline="") as f, open(out, "w", encoding="utf-8", newline="") as o:
    h = f.readline().rstrip("\r\n").split("\t"); ix = [h.index(c) for c in C]; ip = h.index("Protein.Names")
    o.write("\t".join(C) + "\n")
    for line in f:
        p = line.rstrip("\r\n").split("\t"); assert len(p) == len(h)
        v = [p[i] for i in ix]; o.write("\t".join(v) + "\n"); n += 1
        runs[v[0]] += 1; empty += v[3] == ""; species.setdefault(v[1], set()).add("YEAST" in p[ip])
with open(sp, "w", encoding="utf-8", newline="") as s:
    w = csv.writer(s, lineterminator="\n"); w.writerow(["precursor", "yeast"])
    w.writerows((k, "mixed" if len(v) > 1 else str(True in v)) for k, v in species.items())
print(out, "rows", n, "empty qty", empty, "runs", len(runs), "mapped", len(mapped & set(runs)), "of", len(mapped),
      "unmapped", sorted(set(runs) - mapped)[:3], "precursors", len(species), Counter(len(v) > 1 and "mixed" or (True in v and "yeast" or "human/other") for v in species.values()))
