"""Keep the non-yeast precursors from a finished calculate-loq.py run.

Species is separated after the fit, so nothing is filtered from the DIA-NN report first.
usage: split_species.py <figuresofmerit.csv> <species.csv from copy_report_columns.py> <out.csv>"""
import sys
import pandas as pd

fom, species, out = sys.argv[1:]
d = pd.read_csv(fom)
sp = pd.read_csv(species, dtype=str)
assert not (sp.yeast == "mixed").any(), "precursor assigned to both species"
key = lambda s: s.astype(str).str.replace(":", "", regex=False)  # the tool strips ":" from names
human = d[key(d.peptide).isin(set(key(sp.precursor[sp.yeast == "False"])))]
human.to_csv(out, index=False, lineterminator="\n")
print(out, len(d), "->", len(human))
