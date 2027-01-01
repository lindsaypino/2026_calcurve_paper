"""Convert a DIA-NN 1.8.x main report (TSV) to the Parquet layout that
EncyclopeDIA 6.12 "Reintegrate from external search" expects.

EncyclopeDIA's DIA-NN reader only opens `.parquet` (DIA-NN >= 2.0 output). A
1.8.1 report has the same column names except that it lacks `Precursor.Mz`,
which this script computes from `Modified.Sequence` + `Precursor.Charge`
(monoisotopic, UniMod deltas). Columns kept are those the reader reads
(`Run`, `Modified.Sequence`, `Precursor.Charge`, `Precursor.Mz`, `RT`,
`Q.Value`, `Protein.Ids`, `Evidence`, `CScore`) plus a few useful extras.

Usage:
  python diann_tsv_to_parquet.py diann_report.tsv out.parquet [--runs REGEX]

`--runs` keeps only rows whose `Run` matches the regex (smoke tests).
Prints row counts, per-run counts and dtypes before and after.
"""
import argparse
import re
import sys

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pyteomics import mass

PROTON = 1.007276466812
UNIMOD_DELTA = {
    "1": 42.010565,    # Acetyl
    "4": 57.021464,    # Carbamidomethyl
    "35": 15.994915,   # Oxidation
}
TOKEN = re.compile(r"\(UniMod:(\d+)\)")

KEEP = [
    "File.Name", "Run", "Protein.Group", "Protein.Ids", "Protein.Names", "Genes",
    "Modified.Sequence", "Stripped.Sequence", "Precursor.Id", "Precursor.Charge",
    "Q.Value", "PEP", "Global.Q.Value", "Protein.Q.Value", "PG.Q.Value",
    "Global.PG.Q.Value", "Proteotypic", "Precursor.Quantity", "Precursor.Normalised",
    "RT", "RT.Start", "RT.Stop", "iRT", "Predicted.RT", "Predicted.iRT",
    "Evidence", "CScore", "Decoy.Evidence", "Decoy.CScore", "IM", "iIM",
]
STRING_COLS = {"File.Name", "Run", "Protein.Group", "Protein.Ids", "Protein.Names",
               "Genes", "Modified.Sequence", "Stripped.Sequence", "Precursor.Id"}


def precursor_mz(modseq: str, charge: int, cache: dict) -> float:
    key = (modseq, charge)
    if key in cache:
        return cache[key]
    delta = 0.0
    for tok in TOKEN.findall(modseq):
        if tok not in UNIMOD_DELTA:
            raise ValueError(f"unknown UniMod:{tok} in {modseq}; add it to UNIMOD_DELTA")
        delta += UNIMOD_DELTA[tok]
    stripped = TOKEN.sub("", modseq)
    if not stripped.isalpha():
        raise ValueError(f"unsupported sequence syntax: {modseq}")
    neutral = mass.calculate_mass(sequence=stripped) + delta
    mz = (neutral + charge * PROTON) / charge
    cache[key] = mz
    return mz


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("tsv")
    ap.add_argument("parquet")
    ap.add_argument("--runs", default=None, help="regex; keep rows whose Run matches")
    args = ap.parse_args()

    header = pd.read_csv(args.tsv, sep="\t", nrows=0, encoding="utf-8").columns.tolist()
    missing = [c for c in ("Run", "Modified.Sequence", "Precursor.Charge", "RT", "Q.Value",
                           "Protein.Ids") if c not in header]
    if missing:
        sys.exit(f"input lacks required columns: {missing}")
    usecols = [c for c in KEEP if c in header]
    dtypes = {c: "string" for c in usecols if c in STRING_COLS}
    df = pd.read_csv(args.tsv, sep="\t", usecols=usecols, dtype=dtypes, encoding="utf-8")
    print(f"read {len(df):,} rows x {df.shape[1]} cols from {args.tsv}")
    print("runs:", df["Run"].nunique())

    if args.runs:
        before = len(df)
        df = df[df["Run"].str.contains(args.runs, regex=True)].reset_index(drop=True)
        print(f"--runs {args.runs!r}: {before:,} -> {len(df):,} rows, runs={df['Run'].nunique()}")

    if "Decoy.Evidence" in df.columns:
        # 1.8.1 writes -1e+07 as "no decoy evidence"; keep as-is, reader ignores it.
        pass

    n_null = df["Modified.Sequence"].isna().sum()
    if n_null:
        sys.exit(f"{n_null} rows have null Modified.Sequence")

    df["Precursor.Charge"] = df["Precursor.Charge"].astype("int32")
    cache: dict = {}
    pairs = df[["Modified.Sequence", "Precursor.Charge"]].drop_duplicates()
    mz_map = {(s, z): precursor_mz(s, int(z), cache) for s, z in zip(pairs["Modified.Sequence"], pairs["Precursor.Charge"])}
    df["Precursor.Mz"] = [mz_map[(s, z)] for s, z in zip(df["Modified.Sequence"], df["Precursor.Charge"])]
    print(f"computed Precursor.Mz for {len(mz_map):,} unique precursors; "
          f"range {df['Precursor.Mz'].min():.4f}-{df['Precursor.Mz'].max():.4f}")

    for c in df.columns:
        if c not in STRING_COLS and c != "Precursor.Charge":
            df[c] = pd.to_numeric(df[c], errors="raise").astype("float64")
    for c in STRING_COLS & set(df.columns):
        if df[c].isna().any():
            print(f"note: {c} has {df[c].isna().sum()} nulls -> filled with ''")
            df[c] = df[c].fillna("")

    print("per-run rows:")
    print(df["Run"].value_counts().sort_index().to_string())
    print("dtypes:")
    print(df.dtypes.to_string())
    table = pa.Table.from_pandas(df, preserve_index=False)
    pq.write_table(table, args.parquet, compression="snappy")
    back = pq.read_metadata(args.parquet)
    print(f"wrote {args.parquet}: {back.num_rows:,} rows, {back.num_columns} cols, "
          f"{back.num_row_groups} row groups")
    return 0


if __name__ == "__main__":
    sys.exit(main())
