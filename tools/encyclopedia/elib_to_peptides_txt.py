"""Export an EncyclopeDIA (reintegrated) .elib to the wide `*.elib.peptides.txt`
layout that matrix-matched_calcurves/bin/calculate-loq.py reads:

    Peptide  Protein  numFragments  <SourceFile 1>  <SourceFile 2> ...

Areas are `peptidequants.TotalIntensity`. By default one row per modified
sequence, summing charge states within a run (EncyclopeDIA's own peptides.txt
convention). With --precursors the key is "<modseq>_<charge>" instead
(one row per precursor; DIA-NN pr_matrix style).

Usage:
  python elib_to_peptides_txt.py in.elib out.txt [--precursors]
"""
import argparse
import sqlite3
import sys

import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("elib")
    ap.add_argument("out")
    ap.add_argument("--precursors", action="store_true", help="key rows by modseq+charge")
    args = ap.parse_args()

    con = sqlite3.connect(args.elib)
    pq = pd.read_sql(
        "select PeptideModSeq, PeptideSeq, PrecursorCharge, SourceFile, TotalIntensity, "
        "NumberOfQuantIons from peptidequants", con)
    p2p = pd.read_sql("select PeptideSeq, ProteinAccession from peptidetoprotein where isDecoy=0", con)
    con.close()
    print(f"peptidequants rows={len(pq):,}, sources={pq.SourceFile.nunique()}, "
          f"modseqs={pq.PeptideModSeq.nunique():,}, precursors="
          f"{pq[['PeptideModSeq','PrecursorCharge']].drop_duplicates().shape[0]:,}")
    print(f"TotalIntensity > 0: {(pq.TotalIntensity > 0).sum():,}; null: {pq.TotalIntensity.isna().sum()}")

    if args.precursors:
        pq["Peptide"] = pq.PeptideModSeq + "_" + pq.PrecursorCharge.astype(str)
    else:
        pq["Peptide"] = pq.PeptideModSeq
    g = pq.groupby(["Peptide", "SourceFile"], sort=False)
    area = g["TotalIntensity"].sum().unstack("SourceFile")
    nfrag = pq.groupby("Peptide", sort=False)["NumberOfQuantIons"].max()
    prot = (p2p.groupby("PeptideSeq")["ProteinAccession"]
            .agg(lambda s: ";".join(sorted(set(s)))))
    seq_of = pq.drop_duplicates("Peptide").set_index("Peptide")["PeptideSeq"]

    out = pd.DataFrame({"Peptide": area.index})
    out["Protein"] = out.Peptide.map(seq_of).map(prot).fillna("")
    out["numFragments"] = out.Peptide.map(nfrag).fillna(0).astype(int).values
    files = sorted(area.columns)
    for f in files:
        out[f] = area[f].values
    n_missing = out[files].isna().sum().sum()
    print(f"rows={len(out):,}, file columns={len(files)}, empty cells (peptide absent in run)={n_missing:,}")
    out.to_csv(args.out, sep="\t", index=False, lineterminator="\n", encoding="utf-8")
    print("wrote", args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
