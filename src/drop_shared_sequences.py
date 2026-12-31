"""Make the human-only figures of merit that Fig 2 and Supp S1, S2, S3 and S11 plot.

Two groups of precursors are removed, after the fit, by peptide sequence:

  shared       the sequence also occurs in a yeast protein, so yeast background adds signal
  contaminant  the sequence occurs in no human protein (e.g. pig trypsin)

I and L count as the same residue, because MS cannot tell them apart. A sequence matches
anywhere in a protein, whether or not the ends are tryptic. The FASTA is the one used for the
searches (`search_fasta` in config.yaml).

usage: python -m src.drop_shared_sequences
    main/*.csv         -> fig2/*.csv               (the sets in FIG2, S11 and S1_MNP2)
    supp_mnp0/*.csv    -> supp_mnp0_human/*.csv    (S1 and S2)
    legacy_mnp2/*.csv  -> legacy_mnp2_human/*.csv  (S3)
"""
import os
import re

import pandas as pd

from src.fom_io import finite, load_config, load_fom, repo_path

# every input is already without yeast precursors (removed before the fit, or by split_species.py)
FIG2 = ["bruker_scp_11min_hy", "bruker_scp_22min_hy", "bruker_ultra_hy", "bruker_ultraII_hy",
        "bruker_60spd", "bruker_60spd_pr"]
S11 = ["bruker_ultra_50ms_noN", "bruker_ultra_75ms_noN"]
# S1 at min_noise_points=2; its 60 SPD set is bruker_60spd, in FIG2
S1_MNP2 = ["bruker_ultra_50ms_hy", "bruker_100spd"]
# (input group, output group, sets), group names as in config.yaml
TABLES = [("main", "fig2", FIG2 + S11 + S1_MNP2),
          ("mnp0", "mnp0_human", ["bruker_ultra", "bruker_60spd", "bruker_100spd"]),
          ("legacy", "legacy_human", ["bruker_ultra"])]
K = 7  # seed length; DIA-NN reports no shorter peptide


def sequence(precursor):
    """AAC(UniMod4)DEIK2 or AAC(UniMod:4)DEIK_2 -> AACDELK (no modifications, no charge, I = L)."""
    s = re.sub(r"\(UniMod:?\d+\)", "", precursor)
    s = re.sub(r"_?\d+$", "", s).replace("I", "L")
    if not re.fullmatch(f"[A-Z]{{{K},}}", s):
        raise ValueError(f"cannot read a sequence from {precursor!r}")
    return s


def read_fasta(path):
    """[(header, sequence with I = L), ...]"""
    proteins = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                proteins.append((line.split()[0], []))
            else:
                proteins[-1][1].append(line.strip())
    return [(h, "".join(s).replace("I", "L")) for h, s in proteins]


def found_in(peptides, proteins):
    """The peptides that occur in at least one of the proteins."""
    seeds = {}
    for p in peptides:
        seeds.setdefault(p[:K], []).append(p)
    hits = set()
    for _, s in proteins:
        for i in range(len(s) - K + 1):
            for p in seeds.get(s[i:i + K], ()):
                if s.startswith(p, i):
                    hits.add(p)
    return hits


def main():
    cfg = load_config()
    proteins = read_fasta(repo_path(cfg["raw"]["search_fasta"]))
    human = [p for p in proteins if p[0].endswith("_HUMAN")]
    yeast = [p for p in proteins if p[0].endswith("_YEAST")]
    print(f"FASTA: {len(proteins)} proteins, {len(human)} human, {len(yeast)} yeast")
    data = {(src, dst, n): load_fom(src, n, cfg) for src, dst, names in TABLES for n in names}
    seqs = {k: d.peptide.map(sequence) for k, d in data.items()}
    peptides = set().union(*seqs.values())
    in_human, in_yeast = found_in(peptides, human), found_in(peptides, yeast)

    for (src, dst, n), d in data.items():
        out_dir = repo_path(cfg["fom"][dst])
        os.makedirs(out_dir, exist_ok=True)
        contaminant = ~seqs[src, dst, n].isin(in_human)
        shared = seqs[src, dst, n].isin(in_yeast) & ~contaminant
        kept = d[~contaminant & ~shared]
        kept.to_csv(os.path.join(out_dir, f"{n}.csv"), index=False, lineterminator="\n")
        # legacy_mnp2 is from the original tool, which wrote no n_curvepoints and no ULOQ
        levels = sorted(kept.n_curvepoints.unique().tolist()) if "n_curvepoints" in kept else "not recorded"
        print(f"{src}/{n}: {len(d)} rows, {contaminant.sum()} contaminant, {shared.sum()} shared, "
              f"{len(kept)} kept; n_curvepoints {levels}")
        for fom in [c for c in ("LOD", "LOQ", "ULOQ") if c in kept]:
            a, b = pd.Series(finite(d[fom])), pd.Series(finite(kept[fom]))
            print(f"    {fom:4} finite {len(a)} -> {len(b)}, median {a.median():.4f} -> {b.median():.4f}")


if __name__ == "__main__":
    main()
