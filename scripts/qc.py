from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path("results")
counts = pd.read_csv(OUT / "counts_villous.csv", index_col="gene")
samples = pd.read_csv(OUT / "samples.csv", index_col="gsm")
counts = counts[samples.index]

# Counts per million: scales away differences in sequencing depth
cpm = counts / counts.sum() * 1e6
log_cpm = np.log2(cpm + 1)

# 1. Sequencing depth
samples["million_reads"] = (counts.sum() / 1e6).round(1)

# 2. Sex check: RPS4Y1 sits on the Y chromosome, so only male placentas express it
samples["sex_from_rna"] = np.where(cpm.loc["RPS4Y1"] > 10, "Male", "Female")

# 3. Maternal contamination: PRL and IGFBP1 are made by the mother's decidua
samples["decidua_score"] = log_cpm.loc[["PRL", "IGFBP1"]].mean().round(2)
samples["decidua_flag"] = samples["decidua_score"] > 5

print(samples[["group", "million_reads", "sex", "sex_from_rna", "decidua_score"]])
print("\nSex mismatches:", (samples["sex"] != samples["sex_from_rna"]).sum())
print("Decidua-flagged:", list(samples.index[samples["decidua_flag"]]))
samples.to_csv(OUT / "samples.csv")
