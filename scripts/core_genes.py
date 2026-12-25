from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path("results")
pre = pd.read_csv(OUT / "de_PE_vs_Preterm.csv", index_col=0)
term = pd.read_csv(OUT / "de_PE_vs_Term.csv", index_col=0).loc[pre.index]

def hit(res):
    return (res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 1)

same_way = np.sign(pre["log2FoldChange"]) == np.sign(term["log2FoldChange"])
core = hit(pre) & hit(term) & same_way

table = pd.DataFrame({
    "log2fc_vs_preterm": pre["log2FoldChange"],
    "padj_vs_preterm": pre["padj"],
    "log2fc_vs_term": term["log2FoldChange"],
    "padj_vs_term": term["padj"],
})[core].sort_values("padj_vs_preterm")

up = (table["log2fc_vs_preterm"] > 0).sum()
print(f"Core genes: {len(table)} ({up} up, {len(table) - up} down)")
print(table.loc[table.index.intersection(["FLT1", "ENG", "LEP"])].round(3))
table.to_csv(OUT / "core_genes.csv")
