# Gene Expression Versus Chromosome 3 Loss for Predicting Progression in Uveal Melanoma

**Master’s capstone | Deepak Gude | MS Applied Data Science, Clarkson University**

Survival modeling · Clinical and genomic data integration · Python · TCGA

## Overview

Does gene expression improve progression-free survival (PFS) prediction beyond chromosome 3 loss, an established prognostic marker for uveal melanoma? This study integrates clinical, copy-number, mutation and RNA expression records from TCGA, compares survival models and evaluates the incremental predictive value of gene expression on held-out patients.

**Key finding:** Gene expression improved the mean C-index from 0.76 to 0.80 in the matched comparison. However, the bootstrap interval crossed zero and the conditional permutation test was not significant (p = 0.1287). The study therefore did not establish additional PFS predictive benefit beyond chromosome 3 status.

| Dataset and performance | Result |
|---|---:|
| Original / prepared patients | 80 / 76 |
| Prepared clinical and genomic variables | 26 |
| Gene expression features before modeling filters | 20,511 |
| Primary comparison | 72 patients, 27 events |
| Best gene-only mean C-index (separate experiment) | 0.84 |
| Added C-index in matched comparison | +0.0369 |
| 95% bootstrap interval | −0.0072 to +0.0872 |
| Conditional permutation p-value | 0.1287 |

[Notebook](uveal_melanoma_analysis.ipynb) · [Detailed methodology](docs/methodology.md) · [Aggregate results](results/aggregate/) · [Data dictionary](docs/data_dictionary.md)

## Research workflow

![Research workflow](docs/research_workflow.png)

Six source files are integrated into a sample-aligned expression matrix and patient table. Four patients who died without recorded progression or metastasis are excluded under the study eligibility criteria. Exploratory analyses examine missingness, clinical and genomic associations and Kaplan–Meier curves. Prediction uses repeated stratified five-fold cross-validation; supervised feature selection, scaling and model PCA are fitted within training folds. The primary matched comparison uses the same patients and folds for the baseline and combined model.

## Findings

### Survival analysis

![Kaplan–Meier survival curves](results/figures/kaplan-meier.png)

The descriptive survival curves compare observed progression-free survival across clinical and genomic groups. They show associations, not causal effects.

### Exploratory gene-only models

| Model | Mean held-out C-index |
|---|---:|
| Chromosome 3 only | 0.76 |
| Ridge Cox | 0.84 |
| Elastic-net Cox | 0.83 |
| PCA + Cox | 0.84 |
| Random survival forest | 0.82 |

![Gene model comparison](results/figures/model-comparison.png)

The gene-only experiments and the primary incremental-value experiment have different feature pipelines and CV repetition counts; their scores should not be interpreted as one head-to-head model ranking.

### Primary incremental predictive value

| Matched model | Mean C-index |
|---|---:|
| Chromosome 3 only | 0.76 |
| Genes only (PCA) | 0.80 |
| Chromosome 3 + genes (PCA) | 0.80 |

![Incremental predictive value](results/figures/incremental-predictive-value.png)

The point estimate favors the combined model, but uncertainty remains substantial. The secondary time-to-metastasis analysis excludes one record with metastasis preceding diagnosis; its nominal p-value of 0.0099 is exploratory and does not alter the primary conclusion. See [reproducibility](docs/reproducibility.md) for input verification and execution instructions and [all figures](results/figures/).

## Repository structure

```text
├── uveal_melanoma_analysis.ipynb   # Notebook orchestration and visualization
├── src/
│   ├── data_preprocessing.py       # Clinical/genomic integration and validation
│   ├── survival_analysis.py        # Cox baseline and discrimination metrics
│   ├── modeling.py                 # Gene models and training-fold features
│   ├── evaluation.py               # Matched CV, bootstrap and permutation
│   └── visualization.py            # Shared chart and table formatting
├── tests/                          # Fast synthetic-data tests
├── data/README.md                  # Dataset acquisition and placement
├── docs/                           # Methodology, dictionary, workflow, reproduction
├── results/
│   ├── aggregate/                  # Verified aggregate results
│   └── figures/                    # Reviewed research figures
├── requirements.txt
└── README.md
```

## Reproduce locally

Use Python 3.10.11 (the version in the recorded run). From the repository root, on Windows PowerShell:

```powershell
py -3.10 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

On macOS/Linux use `python3.10 -m venv .venv` and `.venv/bin/python` in place of the Windows executable. For the six TCGA inputs follow [data setup](data/README.md). Open the notebook in VS Code with Jupyter support, choose the environment, and run all cells. The permutation experiments are computationally intensive. The notebook writes its output to `results/generated/reproducibility/`, including `capstone_aggregate_results.zip` containing only aggregate results. Do not commit generated notebooks or patient-level files.

The recorded environment and input fingerprints are in [results/aggregate](results/aggregate/). The complete notebook was executed successfully with the recorded environment and all six input fingerprints matched. All 17 exported aggregate artifacts matched the reference run byte-for-byte. The tests cover alignment, event and duration validation, expression filtering, fold separation, training-only feature construction and the horizon AUC calculation. All 10 automated tests passed in the recorded local Python environment.

## Limitations

The small cohort, outcome-based exclusion, complete-case modeling and cohort-wide outcome-independent zero-expression filtering may affect estimates. Repeated internal CV is not external validation; the bootstrap reweights held-out predictions rather than refitting models, and the horizon AUC is not IPCW-adjusted. Secondary analyses are exploratory and not multiplicity-adjusted. The study is not a clinically validated prediction tool. See the [full limitations and methodology](docs/methodology.md#13-limitations).

## Research credits and references

The repository presents the computational analysis of the Clarkson University capstone. No patient-level records are distributed here. No software license has been selected.

**Capstone report authors:** Deepak Gude, Sumona Mondal and Naveen Ramachandra Reddy — Clarkson University.

- Onken, M. D., Worley, L. A., Ehlers, J. P., & Harbour, J. W. (2004). Gene expression profiling in uveal melanoma reveals two molecular classes and predicts metastatic death. *Cancer Research, 64*(20), 7205–7209.
- Damato, B., Dopierala, J. A., & Coupland, S. E. (2010). Genotypic profiling of 452 choroidal melanomas with multiplex ligation-dependent probe amplification. *Clinical Cancer Research, 16*(24), 6083–6092.
- Robertson, A. G., Shih, J., Yau, C., et al. (2017). Integrative analysis identifies four molecular and clinical subsets in uveal melanoma. *Cancer Cell, 32*(2), 204–220.e15.
- cBioPortal for Cancer Genomics. [Uveal Melanoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018).
- Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association, 53*(282), 457–481.
- Cox, D. R. (1972). Regression models and life-tables. *Journal of the Royal Statistical Society: Series B, 34*(2), 187–220.
- Simon, N., Friedman, J., Hastie, T., & Tibshirani, R. (2011). Regularization paths for Cox's proportional hazards model via coordinate descent. *Journal of Statistical Software, 39*(5), 1–13.
- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: A review and recent developments. *Philosophical Transactions of the Royal Society A, 374*, 20150202.
- Ishwaran, H., Kogalur, U. B., Blackstone, E. H., & Lauer, M. S. (2008). Random survival forests. *Annals of Applied Statistics, 2*(3), 841–860.
- Harrell, F. E., Jr., Lee, K. L., & Mark, D. B. (1996). Multivariable prognostic models: Issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Statistics in Medicine, 15*(4), 361–387.
- Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.
- Heagerty, P. J., Lumley, T., & Pepe, M. S. (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics, 56*(2), 337–344.
