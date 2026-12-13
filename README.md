# Gene Expression Versus Chromosome 3 Loss for Predicting Progression in Uveal Melanoma

**Deepak Gude | MS Applied Data Science | Clarkson University | 2026**

## Overview

This capstone investigates whether gene expression improves the prediction of progression-free survival (PFS) in uveal melanoma beyond chromosome 3 loss, an established prognostic marker. It uses clinical, copy-number, mutation and RNA expression data from the TCGA PanCancer Atlas cohort available through cBioPortal.

The outcome is time to recorded progression or censoring, not a simple binary classification target. The analysis compares penalized survival models and random survival forests, with feature selection and standardization within training folds.

## Dataset

| Characteristic | Value |
| --- | ---: |
| Original cohort | 80 patients |
| Prepared cohort | 76 patients |
| Clinical/genomic variables in prepared patient table | 26 |
| Gene expression features before filtering | 20,511 |
| Main matched survival analysis | 72 patients |
| Progression events in main analysis | 27 |

Four patients who died without recorded progression or metastasis were excluded. The main matched analysis excludes additional records with missing required values. No missing clinical values were imputed.

Source: [Uveal Melanoma (TCGA, PanCancer Atlas) — cBioPortal](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018). Study ID: `uvm_tcga_pan_can_atlas_2018`. See [data instructions](data/README.md).

## Methodology

1. Integrate clinical, timeline, mutation, chromosome-arm copy-number and gene expression files; align samples and encode events and markers.
2. Explore missingness, patient outcomes, marker associations and gene expression with descriptive statistics, Spearman correlations, Kaplan–Meier curves, log-rank tests and PCA.
3. Compare clinical/genomic baseline Cox models and four gene expression survival models using repeated stratified five-fold cross-validation. For gene models, select 1,000 high-variance genes, rank by training-fold concordance, select 20 genes and standardize using training-fold statistics.
4. Evaluate mean concordance index (C-index) and fold-level standard deviation; perform outcome permutation checks and examine frequently selected genes.
5. Assess incremental predictive value on matched splits using chromosome 3 alone, PCA gene features alone, and their combination; estimate uncertainty via patient-level bootstrap reweighting of held-out predictions and within-chromosome-3-group permutation.

## Key results

| Model | Mean C-index | Fold SD |
| --- | ---: | ---: |
| Chromosome 3 only | 0.76 | 0.09 |
| Ridge-penalized Cox (20 genes) | 0.84 | 0.11 |
| Elastic-net Cox (20 genes) | 0.83 | 0.10 |
| PCA + Cox (20 genes, 3 PCs) | 0.84 | 0.12 |
| Random survival forest (20 genes) | 0.82 | 0.10 |

![Reported survival model comparison](results/figures/model-comparison.png)

The gene-only models above used five repetitions of five-fold cross-validation; the chromosome 3 baseline used ten. The separate incremental-value analysis used identical folds for the three compared models and PCA on the 1,000 highest-variance training genes.

| Matched incremental-value analysis | Mean C-index | AUC at 36 months |
| --- | ---: | ---: |
| Chromosome 3 only | 0.76 | 0.70 |
| Gene expression only (PCA) | 0.80 | 0.76 |
| Chromosome 3 + gene expression (PCA) | 0.80 | 0.75 |

**Incremental C-index: +0.04 (bootstrap 95% interval: −0.01 to 0.09; permutation p = 0.13).** The reported 36-month AUC compares observed cases by 36 months against patients followed beyond 36 months; it is not an IPCW estimate.

![Reported incremental predictive value and sensitivity analyses](results/figures/incremental-predictive-value.png)

Gene expression contained predictive information, but the study did not establish a statistically significant improvement beyond chromosome 3 loss. The high-dimensional dataset, limited sample size, missing data, possible selection bias and absence of external validation restrict generalizability. This is exploratory academic research, not a clinically validated tool.

## Repository structure

```text
uveal-melanoma-survival-analysis/
├── README.md
├── uveal_melanoma_analysis.ipynb
├── requirements.txt
├── .gitignore
├── data/
│   └── README.md
└── results/
    └── figures/
        ├── model-comparison.png
        └── incremental-predictive-value.png
```

## Running the analysis

Use Python 3.10 (the original notebook records Python 3.10.11) or a compatible environment. From the repository root:

```bash
python -m venv .venv
```

Activate the environment on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

Or on macOS/Linux:

```bash
source .venv/bin/activate
```

Then:

```bash
python -m pip install -r requirements.txt
jupyter lab
```

Download and organize the required dataset files as described in [data/README.md](data/README.md). Open `uveal_melanoma_analysis.ipynb` from the repository root and run cells sequentially. The permutation tests can take substantial time. The notebook writes intermediate CSVs to `data/processed/` and generated figures to `results/generated/`; these directories are excluded from version control. The included figures are aggregate results saved in the original notebook, not newly reproduced results.

## Tools and skills

Python · pandas · NumPy · SciPy · Matplotlib · scikit-learn · lifelines · scikit-survival · Jupyter · survival analysis · genomic data integration · feature selection · cross-validation · statistical validation

## Research credits and references

Capstone report authors: Deepak Gude, Sumona Mondal and Naveen Ramachandra Reddy (Clarkson University).

- Onken, M. D., Worley, L. A., Ehlers, J. P., & Harbour, J. W. (2004). Gene expression profiling in uveal melanoma reveals two molecular classes and predicts metastatic death. *Cancer Research, 64*(20), 7205–7209.
- Damato, B., Dopierala, J. A., & Coupland, S. E. (2010). Genotypic profiling of 452 choroidal melanomas with multiplex ligation-dependent probe amplification. *Clinical Cancer Research, 16*(24), 6083–6092.
- Robertson, A. G., Shih, J., Yau, C., et al. (2017). Integrative analysis identifies four molecular and clinical subsets in uveal melanoma. *Cancer Cell, 32*(2), 204–220.e15.
- cBioPortal for Cancer Genomics. Uveal Melanoma (TCGA, PanCancer Atlas). https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018

## Reproducibility and sharing notes

The notebook is adapted from the original capstone: local paths were replaced, output directories and input checks added, and the model dictionary moved ahead of its first use. Stored notebook outputs were cleared because some contain sample identifiers. The underlying data were not supplied for this packaging step, so the notebook has been checked for Python syntax and notebook structure, but not rerun end-to-end. Dependency versions are not locked to the original environment. The original report and presentation are not bundled; seek appropriate author and institutional permission before posting them, and check the dataset's redistribution terms before sharing any patient-level data. No software license has been selected.
