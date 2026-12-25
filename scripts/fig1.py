from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FIG = Path("figures")
FIG.mkdir(exist_ok=True)
samples = pd.read_csv("results/samples.csv", index_col="gsm")

order = ["PE", "FGR", "Preterm", "Term"]
labels = ["Preeclampsia", "Growth\nrestriction", "Preterm\ncontrol", "Term\ncontrol"]
colors = ["#C44E1C", "#8A6FB0", "#2F6DA8", "#6B6B6B"]
markers = ["o", "D", "s", "^"]

def dots(ax, column):
    for x, group in enumerate(order):
        y = samples.loc[samples["group"] == group, column].sort_values()
        shift = np.resize([-0.28, -0.14, 0, 0.14, 0.28], len(y))   # spread dots sideways
        ax.scatter(x + shift, y, color=colors[x], marker=markers[x], s=30, zorder=3)
        ax.plot([x - 0.35, x + 0.35], [y.median()] * 2, color="black", lw=1.5)
    ax.set_xticks(range(4), labels)
    ax.spines[["top", "right"]].set_visible(False)

fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")

dots(left, "ga_weeks")
left.set_title("Term controls are weeks older", loc="left")
left.set_ylabel("Gestational age at delivery (weeks)")

dots(right, "decidua_score")
right.axhline(5, color="grey", ls="--", lw=1)
right.set_title("Three samples carry maternal tissue", loc="left")
right.set_ylabel("Decidua score (PRL and IGFBP1, log2 CPM)")

fig.savefig(FIG / "fig1_confounders.png", dpi=200)
print("Saved figures/fig1_confounders.png")
print(samples.groupby("group")["ga_weeks"].median().round(1))
