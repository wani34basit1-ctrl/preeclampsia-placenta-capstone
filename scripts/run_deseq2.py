from pathlib import Path
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

OUT = Path("results")
counts = pd.read_csv(OUT / "counts_villous.csv", index_col="gene")
samples = pd.read_csv(OUT / "samples.csv", index_col="gsm")
counts = counts[samples.index]

# Keep genes with at least 10 reads in at least 5 samples
keep = (counts >= 10).sum(axis=1) >= 5
counts = counts[keep]
print("Genes kept:", keep.sum(), "of", len(keep))

dds = DeseqDataSet(counts=counts.T, metadata=samples,
                   design="~sex + group", quiet=True)
dds.deseq2()

for control in ["Preterm", "Term"]:
    stats = DeseqStats(dds, contrast=["group", "PE", control], quiet=True)
    stats.summary()
    res = stats.results_df.sort_values("pvalue")
    res.to_csv(OUT / f"de_PE_vs_{control}.csv")
    fdr = (res["padj"] < 0.05).sum()
    big = ((res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 1)).sum()
    print(f"PE vs {control}: FDR<0.05 = {fdr}, and two-fold = {big}")
