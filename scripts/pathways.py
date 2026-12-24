from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control

OUT = Path("results")
pre = pd.read_csv(OUT / "de_PE_vs_Preterm.csv", index_col=0)
term = pd.read_csv(OUT / "de_PE_vs_Term.csv", index_col=0).loc[pre.index]
core = pd.read_csv(OUT / "core_genes.csv", index_col=0)

sets = {}
for line in open("data/reference/hallmark_v2024.1.gmt"):
    name, _, *genes = line.rstrip("\n").split("\t")
    sets[name] = set(genes)

tested = set(pre.index[pre["padj"].notna() & term["padj"].notna()])
background = tested & set().union(*sets.values())

rows = []
for way, sign in (("up", 1), ("down", -1)):
    hits = set(core.index[np.sign(core["log2fc_vs_preterm"]) == sign]) & background
    for name, genes in sets.items():
        genes = genes & background
        both = hits & genes
        p = hypergeom.sf(len(both) - 1, len(background), len(genes), len(hits))
        rows.append({"pathway": name, "direction": way, "hits": len(both),
                     "set_size": len(genes), "pvalue": p, "genes": ";".join(sorted(both))})

res = pd.DataFrame(rows)
res["padj"] = false_discovery_control(res["pvalue"])
res = res.sort_values("pvalue")
res.to_csv(OUT / "pathways.csv", index=False)
print(res[res["padj"] < 0.05].drop(columns="genes").to_string(index=False))
