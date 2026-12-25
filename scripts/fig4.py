from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT, FIG = Path("results"), Path("figures")
top = pd.read_csv(OUT / "pathways.csv").sort_values("padj").head(8)
top = top.iloc[::-1]                         # best pathway at the top of the plot
score = -np.log10(top["padj"])
names = [f"{p}, {d} ({h} of {n})" for p, d, h, n in
         zip(top["pathway"], top["direction"], top["hits"], top["set_size"])]
colors = np.where(top["padj"] < 0.05, "#C44E1C", "#BBBBBB")

fig, ax = plt.subplots(figsize=(8.5, 4), layout="constrained")
ax.barh(names, score, color=colors, height=0.6)
ax.axvline(-np.log10(0.05), color="black", ls="--", lw=1)
ax.set_xlabel("-log10 adjusted p-value (dashed line: FDR 0.05)")
ax.set_title("Hypoxia and glycolysis genes are enriched", loc="left")
ax.spines[["top", "right"]].set_visible(False)

fig.savefig(FIG / "fig4_pathways.png", dpi=200)
print("Pathways past the line:", (top["padj"] < 0.05).sum())
