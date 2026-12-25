from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT, FIG = Path("results"), Path("figures")
pre = pd.read_csv(OUT / "de_PE_vs_Preterm.csv", index_col=0)
term = pd.read_csv(OUT / "de_PE_vs_Term.csv", index_col=0).loc[pre.index]
core = pd.read_csv(OUT / "core_genes.csv", index_col=0)

def hit(res):
    return (res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 1)

both = pre.index.isin(core.index)
one = (hit(pre) | hit(term)) & ~both
neither = ~both & ~one
x, y = pre["log2FoldChange"], term["log2FoldChange"]

fig, ax = plt.subplots(figsize=(7, 6.4), layout="constrained")
ax.axhline(0, color="#BBBBBB", lw=0.8)
ax.axvline(0, color="#BBBBBB", lw=0.8)
ax.scatter(x[neither], y[neither], s=4, color="#D5D5D5", label=f"Neither ({neither.sum():,})")
ax.scatter(x[one], y[one], s=9, color="#7FA6CC", label=f"Differs from one control group ({one.sum()})")
ax.scatter(x[both], y[both], s=14, color="#C44E1C", label=f"Differs from both: core genes ({both.sum()})")

# Gene name: where to write its label on the plot
names = {"LEP": (4.9, 8.4), "HTRA4": (1.9, 8.0), "FLT1": (1.0, 6.6), "ENG": (3.6, -1.9)}
for gene, place in names.items():
    ax.annotate(gene, (x[gene], y[gene]), xytext=place, style="italic", ha="center",
                arrowprops={"arrowstyle": "-", "lw": 0.7})

ax.set_xlabel("log2 fold change, preeclampsia vs preterm controls")
ax.set_ylabel("log2 fold change, preeclampsia vs term controls")
ax.set_title("Genes that change against both control groups", loc="left")
ax.spines[["top", "right"]].set_visible(False)
fig.legend(loc="outside lower center", frameon=False, markerscale=2)
fig.savefig(FIG / "fig2_two_controls.png", dpi=200)
print("Neither:", neither.sum(), "| One:", one.sum(), "| Both:", both.sum())
