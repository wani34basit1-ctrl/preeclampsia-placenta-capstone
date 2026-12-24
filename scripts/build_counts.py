from pathlib import Path
import pandas as pd

RAW = Path("data/raw/counts")
OUT = Path("results")

columns = {}
for f in sorted(RAW.glob("*_VT.count.txt.gz")):
    sample = f.name.split("_")[0]          # e.g. GSM6175116
    table = pd.read_csv(f, sep="\t", header=None, index_col=0)
    columns[sample] = table[1]

counts = pd.DataFrame(columns)
counts = counts[~counts.index.str.startswith("__")]   # drop HTSeq receipt rows
counts.index.name = "gene"

print("Genes x samples:", counts.shape)
print(counts.iloc[:5, :4])
counts.to_csv(OUT / "counts_villous.csv")
