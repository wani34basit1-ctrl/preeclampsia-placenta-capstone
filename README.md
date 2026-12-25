# Placental gene expression in early-onset preeclampsia

A reanalysis of 30 placenta RNA-seq samples from the public dataset [GSE203507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203507).

**Main result:** 241 genes differ at least two-fold (FDR below 0.05) in preeclampsia compared with both preterm and term controls. Genes linked to hypoxia and glycolysis are enriched among those that go up. These are associations and do not prove cause.

![Genes that change against both control groups](figures/fig2_two_controls.png)

## Biological question

**Which genes are more or less active in the placenta in early-onset preeclampsia?**

Babies in this group are born early, at about 30 weeks, so there is no perfect control placenta:

| Group | Samples | Mean age at delivery | Labour |
|---|---|---|---|
| Early-onset preeclampsia | 15 | 30.2 weeks | No |
| Preterm controls | 5 | 31.5 weeks | **Yes** |
| Term controls | 5 | **39.2 weeks** | No |
| Growth restriction only | 5 | 29.1 weeks | No |

Preterm controls have a similar age but went through labour. Term controls had no labour but are about nine weeks older. A gene that changes the same way against both is hard to explain by age alone or by labour alone, so I kept only those genes and call them **core genes**.

## Methods

1. **Data:** raw gene counts from GEO. Only the 30 villous samples (the fetal side of the placenta) are used.
2. **Quality checks:** sequencing depth, fetal sex checked against a Y-linked gene, and contamination by maternal tissue.
3. **Filtering:** genes with at least 10 reads in at least 5 samples (15,835 of 26,485).
4. **Testing:** DESeq2 (PyDESeq2) on all 30 samples, with fetal sex in the model.
5. **Multiple-testing control:** Benjamini-Hochberg, FDR below 0.05, plus at least a two-fold change.
6. **Core genes:** significant against both control groups, in the same direction.
7. **Sensitivity checks:** the preterm comparison repeated in five ways.
8. **Pathways:** hypergeometric test on 50 Hallmark gene sets, FDR corrected.

## Results

| Comparison | Raw p < 0.05 | FDR < 0.05 | FDR < 0.05 and two-fold |
|---|---|---|---|
| Preeclampsia vs preterm controls | 4,600 | 2,470 | 536 |
| Preeclampsia vs term controls | 4,414 | 2,230 | 544 |
| **Both, same direction** | | | **241** (165 up, 76 down) |

**Key genes.** *FLT1*, *ENG* and *LEP* are all higher in preeclampsia. *FLT1* is about eight times higher than in preterm controls.

![Expression of six key genes](figures/fig3_key_genes.png)

**Pathways.** Three gene sets are enriched among the genes that go up: hypoxia (21 genes), glycolysis (13) and mTORC1 signalling (12). They share many genes, so I treat them as one overlapping signal.

![Pathway enrichment](figures/fig4_pathways.png)

**Sensitivity checks.** All 241 genes keep the same direction in every check, and 107 stay significant in all five.

| Check | Core genes still significant |
|---|---|
| Preeclampsia and preterm samples only | 199 |
| Adjusted for gestational age | 218 |
| Adjusted for maternal tissue score | 206 |
| Contaminated samples removed | 137 |
| Cases with growth restriction removed | 153 |

## Interpretation

- **The result agrees with earlier work.** Placental sFlt1, which is made from *FLT1*, is known to be raised in preeclampsia ([Maynard et al. 2003](https://doi.org/10.1172/JCI17189)).
- **The hypoxia signal is consistent with reduced oxygen supply to the placenta, but oxygen was not measured.** Growth signals or a different mix of cells could switch on the same genes.
- **Not every placenta looks the same.** *LDHA*, a glycolysis gene, is above all controls in 13 of 15 preeclampsia samples. The original authors also reported a glycolytic shift in only some of these placentas ([Ackerman et al. 2023](https://doi.org/10.1161/hypertensionaha.122.20807)), so this finding is not new.
- **The choice of control matters.** *HTRA4* has a log2 fold change of 5.5 against term controls but 2.8 against preterm controls. Using term controls alone would have overstated the effect.

## Confounders and limitations

![Gestational age and maternal tissue by group](figures/fig1_confounders.png)

- **Gestational age and labour:** each control group is affected by one of these. Comparing with both reduces the problem but does not remove it.
- **Maternal tissue:** three samples have high maternal markers, and two of them are preterm controls. I kept them, because removing them leaves only three preterm controls, and tested the effect separately.
- **Small groups:** there are only five samples in each control group.
- **Shared samples:** both comparisons use the same 15 preeclampsia samples, so they are not independent.
- **Treatment:** medicines given before delivery are not recorded in the public data and could affect gene expression.
- **Ancestry:** all five term controls are recorded as White, while the other groups are mixed.
- **Mixed cells:** a gene can seem to change because the mix of cells changed.
- **Timing:** placentas were collected at delivery, so this cannot show what came first or predict the disease early.
- **Exploratory:** the two-control rule was not planned before the data were first examined, and no independent dataset was tested.

## How to run it

You need Python 3.13 and conda. The download is about 6.5 MB, and the full run takes a few minutes.

```bash
conda create -n preeclampsia python=3.13 -y
conda activate preeclampsia
pip install -r requirements.txt

mkdir -p data/raw/counts results figures
curl -o data/raw/GSE203507_RAW.tar https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203507/suppl/GSE203507_RAW.tar
curl -o data/raw/GSE203507_series_matrix.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203507/matrix/GSE203507_series_matrix.txt.gz
tar -xf data/raw/GSE203507_RAW.tar -C data/raw/counts

python scripts/build_counts.py
python scripts/build_samples.py
python scripts/qc.py
python scripts/run_deseq2.py
python scripts/core_genes.py
python scripts/sensitivity.py
python scripts/pathways.py
python scripts/fig1.py
python scripts/fig2.py
python scripts/fig3.py
python scripts/fig4.py
```

Run the scripts in this order, from the main project folder. The list of core genes is in `results/core_genes.csv`.

## Sources

- **Data:** Ackerman et al. 2023, *Hypertension*, GEO accession GSE203507.
- **DESeq2:** [Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8). **PyDESeq2:** [Muzellec et al. 2023](https://doi.org/10.1093/bioinformatics/btad547).
- **Hallmark gene sets:** MSigDB v2024.1, [Liberzon et al. 2015](https://doi.org/10.1016/j.cels.2015.12.004).

I worked through this project step by step with guidance from an AI assistant (Claude), which also helped write the code and this README. I ran every step myself.
