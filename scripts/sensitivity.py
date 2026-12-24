from pathlib import Path
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

OUT = Path("results")
meta = pd.read_csv(OUT / "samples.csv", index_col=0)
counts = pd.read_csv(OUT / "counts_villous.csv", index_col=0)[meta.index]
counts = counts[(counts >= 10).sum(axis=1) >= 5]
core = pd.read_csv(OUT / "core_genes.csv", index_col=0)

base = meta["group"].isin(["PE", "Preterm"])
checks = {
    "PE and preterm only": (base, "~sex + group"),
    "Adjusted for gestational age": (base, "~sex + ga_weeks + group"),
    "Adjusted for decidua score": (base, "~sex + decidua_score + group"),
    "Decidua samples removed": (base & ~meta["decidua_flag"], "~sex + group"),
    "No growth restriction": (base & (meta["clinical_group"] != "EOPE+FGR"), "~sex + group"),
}

rows, always = [], set(core.index)
for name, (mask, design) in checks.items():
    keep = meta.index[mask]
    dds = DeseqDataSet(counts=counts[keep].T, metadata=meta.loc[keep], design=design, quiet=True)
    dds.deseq2()
    res = DeseqStats(dds, contrast=["group", "PE", "Preterm"], quiet=True)
    res.summary()
    r = res.results_df.loc[core.index]
    hit = (r["padj"] < 0.05) & (r["log2FoldChange"].abs() >= 1)
    same = np.sign(r["log2FoldChange"]) == np.sign(core["log2fc_vs_preterm"])
    always &= set(r.index[hit])
    rows.append({"check": name, "still_significant": int(hit.sum()), "same_direction": int(same.sum())})
    print(rows[-1])

pd.DataFrame(rows).to_csv(OUT / "sensitivity.csv", index=False)
print("Pass every check:", len(always), "of", len(core))
