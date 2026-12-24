import gzip
from pathlib import Path
import pandas as pd

RAW = Path("data/raw/GSE203507_series_matrix.txt.gz")
OUT = Path("results")

ids, fields = None, {}
with gzip.open(RAW, "rt") as handle:
    for line in handle:
        cells = [c.strip('"') for c in line.rstrip("\n").split("\t")]
        if cells[0] == "!Sample_geo_accession":
            ids = cells[1:]
        elif cells[0] == "!Sample_characteristics_ch1":
            for i, cell in enumerate(cells[1:]):
                if ": " in cell:
                    key, value = cell.split(": ", 1)
                    fields.setdefault(key, {})[i] = value

meta = pd.DataFrame({k: pd.Series(v) for k, v in fields.items()})
meta.index = ids
meta = meta[meta["tissue"].str.contains("villous")]

# Gestational age is written weeks.days, so 33.4 means 33 weeks + 4 days
ga = meta["gestational age_at_delivery_(weeks.days)"].str.split(".", expand=True)
weeks = ga[0].astype(float) + ga[1].fillna("0").astype(float) / 7

groups = {"EOPE": "PE", "EOPE+FGR": "PE", "FGR": "FGR", "iPTB": "Preterm", "TB": "Term"}
samples = pd.DataFrame({
    "clinical_group": meta["clinical group"],
    "group": meta["clinical group"].map(groups),
    "ga_weeks": weeks.round(2),
    "sex": meta["assigned neonatal_sex"],
    "race": meta["maternal race"],
})
samples.index.name = "gsm"

print(samples.groupby("group").agg(n=("sex", "size"), mean_ga=("ga_weeks", "mean")).round(1))
samples.to_csv(OUT / "samples.csv")
