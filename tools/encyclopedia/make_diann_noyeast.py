"""Write a human-only copy of the staged DIA-NN report (drop rows whose Protein.Names
contains YEAST), the same filter the paper used for main/bruker_60spd.csv
(src/prep_curves_pep.py). Chunked so it fits in memory; prints counts before and after."""
import sys, pandas as pd
src, dst = sys.argv[1], sys.argv[2]
n_in = n_out = 0; prec_in = set(); prec_out = set(); runs = set()
first = True
for chunk in pd.read_csv(src, sep="\t", chunksize=500_000, dtype=str, encoding="utf-8"):
    n_in += len(chunk); prec_in.update(chunk["Precursor.Id"]); runs.update(chunk["Run"])
    keep = chunk[~chunk["Protein.Names"].str.contains("YEAST", na=False)]
    n_out += len(keep); prec_out.update(keep["Precursor.Id"])
    keep.to_csv(dst, sep="\t", index=False, header=first, mode="w" if first else "a", lineterminator="\n", encoding="utf-8")
    first = False
print(f"rows in={n_in:,} out={n_out:,}; distinct Precursor.Id in={len(prec_in):,} out={len(prec_out):,}; runs={len(runs)}")
