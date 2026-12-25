from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT, FIG = Path("results"), Path("figures")
counts = pd.read_csv(OUT / "counts_villous.csv", index_col="gene")
samples = pd.read_csv(OUT / "samples.csv", index_col="gsm")
counts = counts[samples.index]
log_cpm = np.log2(counts / counts.sum() * 1e6 + 1)

genes = ["FLT1", "ENG", "LEP", "HTRA4", "P4HA1", "LDHA"]
order = ["PE", "FGR", "Preterm", "Term"]
labels = ["Pre-\neclampsia", "Growth\nrestriction", "Preterm\ncontrol", "Term\ncontrol"]
colors = ["#C44E1C", "#8A6FB0", "#2F6DA8", "#6B6B6B"]
markers = ["o", "D", "s", "^"]

fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), layout="constrained")
for ax, gene in zip(axes.flat, genes):
    for x, group in enumerate(order):
        y = log_cpm.loc[gene, samples.index[samples["group"] == group]].sort_values()
        shift = np.resize([-0.28, -0.14, 0, 0.14, 0.28], len(y))   # spread dots sideways
        ax.scatter(x + shift, y, color=colors[x], marker=markers[x], s=24, zorder=3)
        ax.plot([x - 0.35, x + 0.35], [y.median()] * 2, color="black", lw=1.5)
    ax.set_title(gene, loc="left", style="italic")
    ax.set_xticks(range(4), labels, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
for ax in axes[:, 0]:
    ax.set_ylabel("Expression (log2 CPM)")

fig.savefig(FIG / "fig3_key_genes.png", dpi=200)
medians = log_cpm.loc[genes].T.groupby(samples["group"]).median().T
print(medians[order].round(1))
