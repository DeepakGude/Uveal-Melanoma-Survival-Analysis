# Detailed research methodology and results

**Master's Capstone Project — Deepak Gude | MS Applied Data Science | Clarkson University | 2026**

## 1. Project Overview

Uveal melanoma (UVM) is a rare malignancy of the uvea. Chromosome 3 loss is an established prognostic marker; gene expression profiles may capture additional risk information but may also reflect the same underlying chromosomal alterations.

**Research question: Does gene expression improve the prediction of progression-free survival (PFS) beyond chromosome 3 loss alone?**

This project integrates clinical, chromosome-arm copy-number, somatic mutation and RNA expression data from The Cancer Genome Atlas (TCGA). It compares clinical and genomic survival models, investigates overlap between molecular predictors and quantifies incremental predictive performance using held-out patients, bootstrap uncertainty and conditional permutation testing.

| Key metric | Result |
|---|---:|
| Original TCGA cohort | 80 patients |
| Prepared cohort | 76 patients, 26 patient variables |
| Gene expression features | 20,511 before modeling filters |
| Primary matched cohort | 72 patients, 27 progression events |
| Best gene-only mean C-index | 0.84 |
| Chromosome 3-only mean C-index (primary comparison) | 0.76 |
| Combined mean C-index (primary comparison) | 0.80 |
| Incremental C-index | +0.0369 |
| 95% bootstrap interval | −0.0072 to +0.0872 |
| Conditional permutation p-value | 0.1287 |

**Main finding:** The study did not establish statistically significant additional PFS prediction from gene expression beyond chromosome 3 loss. The reported primary findings were reproduced in a complete local notebook run on December 16, 2026. This is exploratory academic research, not a clinically validated prediction tool.

[Aggregate results](../results/aggregate/) · [Notebook](../uveal_melanoma_analysis.ipynb) · [Data setup](../data/README.md) · [Reproducibility notes](../docs/reproducibility.md)

### Table of Contents

- [2. Research Background](#2-research-background)
- [3. Data Sources and Variables](#3-data-sources-and-variables)
- [4. Data Preparation](#4-data-preparation)
- [5. Exploratory Data Analysis](#5-exploratory-data-analysis)
- [6. Survival Analysis](#6-survival-analysis)
- [7. Gene Expression Analysis](#7-gene-expression-analysis)
- [8. Predictive Modeling](#8-predictive-modeling)
- [9. Cross-Validation and Performance](#9-cross-validation-and-performance)
- [10. Statistical Validation](#10-statistical-validation)
- [11. Incremental Predictive Value](#11-incremental-predictive-value)
- [12. Conclusions](#12-conclusions)
- [13. Limitations](#13-limitations)
- [14. Technologies and Skills](#14-technologies-and-skills)
- [15. Reproducibility and Execution](#15-reproducibility-and-execution)
- [16. Research Credits and References](#16-research-credits-and-references)

## 2. Research Background

Progression refers to recorded worsening or recurrence of disease; metastasis is spread to distant organs. Overall survival (OS) measures time to death. The primary endpoint uses the recorded TCGA PFS time and event status. Right-censored observations represent patients whose event time is not observed, rather than patients known to remain permanently event-free.

| Prior research | Relevance |
|---|---|
| Onken et al. (2004) | Gene expression profiles identify molecular classes associated with metastatic death. |
| Damato et al. (2010) | Chromosome 3 loss and 8q gain are associated with adverse outcomes. |
| Robertson et al. (2017) | Multi-platform analysis identifies four molecular and clinical subsets in the TCGA UVM cohort. |

The objective is to test whether gene expression adds risk-ranking information when chromosome 3 status is already available, rather than simply testing whether expression predicts progression on its own.

## 3. Data Sources and Variables

Source: [cBioPortal — Uveal Melanoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018). Study ID: `uvm_tcga_pan_can_atlas_2018`.

| Input file | Purpose |
|---|---|
| `uvm_tcga_pan_can_atlas_2018_clinical_data.tsv` | Clinical export, IDs, PFS/OS and genomic summary measures |
| `data_timeline_status.txt` | Diagnosis, age, tumor classification, stage, metastasis and follow-up |
| `data_armlevel_cna.txt` | Chromosome-arm copy-number status |
| `data_mutations.txt` | Somatic mutation records |
| `data_clinical_patient.txt` | Patient sex |
| `data_mrna_seq_v2_rsem.txt` | RNA expression matrix |

### Prepared data dictionary

| Variable | Description |
|---|---|
| `patient_id`, `sample_id` | Patient and tumor sample identifiers |
| `pfs_months`, `pfs_status`, `pfs_event` | Recorded progression-free time, status and binary event |
| `os_months`, `os_status`, `os_event` | Overall survival time, status and death indicator |
| `metastasis_months`, `metastasis_event` | Time to recorded metastasis or follow-up/death, and event indicator |
| `age`, `sex` | Age at diagnosis and recorded sex |
| `tumor_size_class`, `stage` | Clinical T classification and cancer stage |
| `aneuploidy_score`, `fraction_genome_altered` | Chromosomal alterations and affected genome fraction |
| `mutation_count`, `tmb` | Mutation count and nonsynonymous tumor mutational burden |
| `chr3_loss` | Both chromosome 3 arms (3p and 3q) recorded as Loss |
| `chr8q_gain`, `chr6p_gain` | Recorded chromosome-arm gains |
| `bap1_mutated`, `sf3b1_mutated`, `eif1ax_mutated`, `gnaq_mutated`, `gna11_mutated` | Presence of a mutation record for the specified gene |

Mutation flags do not separately establish pathogenicity. Copy-number flags retain missingness when the required arm measurements are unavailable. The aligned RNA matrix contains 76 samples × 20,511 genes. Raw and processed patient-level files are excluded from version control.

## 4. Data Preparation

```mermaid
flowchart TD
  A[Clinical and timeline records] --> D[Patient table]
  B[Copy-number and mutation records] --> D
  C[RNA expression] --> E[Log-transformed expression matrix]
  D --> F[Align samples and apply cohort criteria]
  E --> F
  F --> G[Exploratory and survival analysis]
  F --> H[Training-fold feature engineering and modeling]
  H --> I[Repeated stratified cross-validation]
  I --> J[Bootstrap and conditional permutation analysis]
  J --> K[Aggregate results and diagnostics]
```

The clinical export starts with 80 rows and 60 columns. All-empty columns are removed, and the remaining variables are selected and joined using patient or sample identifiers. Event labels are checked before binary encoding. Timeline dates are converted from days to months by dividing by 30.44. Gene symbols are cleaned, duplicated symbols averaged, and expression transformed as `log2(expression + 1)`. The sample order, unique identifiers, finite expression values and event indicators are validated.

Four patients who died without recorded progression or metastasis are excluded from the prepared cohort under the study eligibility criteria because their cause of death was unknown. This exclusion may introduce selection bias. Missing covariates are handled through analysis-specific complete cases.

### Cohort counts

| Analysis | Patients | Progression events |
|---|---:|---:|
| Original cohort | 80 | 30 |
| Prepared cohort | 76 | 30 |
| Recorded PFS time | 75 | 29 |
| Clinical/genomic baseline comparison | 71 | 26 |
| Primary matched comparison | 72 | 27 |
| Complete chromosome 3-loss subgroup | 36 | 22 |

### Time-to-metastasis eligibility

One patient has a timeline record indicating that first distant metastasis occurred four days before initial diagnosis (day zero). A diagnosis-origin analysis of incident metastasis cannot treat that negative duration as a post-diagnosis event. That patient is retained in the prepared cohort and all otherwise eligible analyses, but excluded from the secondary time-to-metastasis analysis only. There are 75 patients after this eligibility restriction and 72 patients (14 events) after the required complete-case restriction. No negative duration is recoded to zero. This endpoint-specific eligibility rule does not alter the PFS or OS cohort criteria.

## 5. Exploratory Data Analysis

### Missingness and patient outcomes

![Missing values](../results/figures/missing-values.png)

Five of the 26 variables have missing values: 8q gain (13), chromosome 3 status (3), 6p gain (2), tumor size (1) and PFS time (1). Sample sizes therefore vary by analysis.

![Patient outcomes](../results/figures/patient-outcomes.png)

| Recorded outcome | Patients | Share of prepared cohort |
|---|---:|---:|
| Progression | 30 | 39.5% |
| Death | 19 | 25.0% |
| Distant metastasis | 16 | 21.1% |

![Outcome overlap](../results/figures/outcome-overlap.png)

The outcomes overlap. All 16 patients with recorded metastasis experienced progression; 19 of the 30 with recorded progression died. The outcome pattern reflects the cohort exclusions. Reverse Kaplan–Meier median follow-up was approximately 31.8 months. Median observed PFS time was 25.8 months in the censored group and 12.5 months among patients with progression; these are descriptive observed times, not Kaplan–Meier median PFS.

### Clinical and genomic distributions

![Numerical distributions](../results/figures/numerical-distributions.png)

![Numerical group comparisons](../results/figures/numerical-group-comparisons.png)

Age spans approximately 22–86 years; aneuploidy score and fraction of genome altered are right-skewed. The progression and chromosome 3-loss groups have higher aneuploidy and altered genome fractions, while age and mutation count overlap considerably.

![Spearman correlation](../results/figures/spearman-correlation.png)

Chromosome 3 loss has a Spearman correlation of approximately 0.50 with recorded progression. Aneuploidy score and fraction of genome altered correlate at 0.96, suggesting redundancy. These descriptive associations do not account for varying follow-up or establish causality.

### Genetic and clinical markers

![Progression by genetic marker](../results/figures/genetic-marker-progression.png)

| Marker | Progression without marker | Progression with marker |
|---|---:|---:|
| Complete chromosome 3 loss | 14% (5/36) | 61% (22/36) |
| 8q gain | 25% | 55% |
| EIF1AX mutation | 43% | 10% |

![Marker overlap](../results/figures/marker-overlap.png)

8q gain and BAP1 mutation overlap with chromosome 3 loss. 6p gain, SF3B1 and EIF1AX mutations are more common without complete chromosome 3 loss. Labels such as “intact” in the figures mean without complete loss, not necessarily absence of any chromosome 3 alteration.

![Categorical progression](../results/figures/categorical-progression.png)

Progression rates are similar by sex; stage appears associated with recorded progression, but the Stage IV group contains only two patients. Small categories and unequal follow-up limit interpretation.

## 6. Survival Analysis

![Kaplan–Meier curves](../results/figures/kaplan-meier.png)

Kaplan–Meier curves estimate the probability of remaining progression-free while accounting for right-censored observations. Log-rank comparisons are exploratory and unadjusted for multiple testing.

| Comparison | Log-rank p-value |
|---|---:|
| Chromosome 3 status | < 0.001 |
| 8q gain | 0.010 |
| Tumor size | 0.091 |
| Cancer stage | < 0.001 |

Chromosome 3 loss is associated with shorter PFS and serves as the reference genomic predictor.

## 7. Gene Expression Analysis

![Gene expression PCA](../results/figures/gene-expression-pca.png)

The first two descriptive principal components explain about 33% of expression variation (19% and 14%). The chromosome 3 groups show partial separation, while progression groups overlap. This whole-cohort visualization is distinct from the training-fold PCA used in predictive models.

The modeling filter excludes 13 specified sex-linked gene names where present and genes with zero expression across the prepared samples, leaving 19,490 features. The all-zero filter is cohort-wide but not outcome-based. The four gene-only models select the 1,000 most variable genes and rank them by absolute departure of training-set concordance from 0.5. The top 20 genes are standardized using training statistics. Feature ranking, scaling and model fitting are performed inside each training fold; the same fitted transformations are applied to held-out patients.

## 8. Predictive Modeling

| Model family | Predictors / specification |
|---|---|
| Clinical Cox | Age in decades and numeric tumor size; penalizer 0.1 |
| Genomic Cox | Chromosome 3 only, chromosome 3 + BAP1, chromosome 3 + age + tumor size; penalizer 0.1 |
| Ridge Cox | 20 selected genes; penalizer 1.0 |
| Elastic-net Cox | 20 selected genes; penalizer 0.5, L1 ratio 0.5 |
| PCA + Cox | 3 components from 20 selected genes; penalizer 0.1 |
| Random survival forest | 20 selected genes; 200 trees, minimum leaf size 5 |
| Matched incremental-value Cox | Chromosome 3, 3 PCs from 1,000 variable genes, or both; penalizer 0.1 |

The last experiment is distinct from the four gene-only models: it uses variance filtering followed by PCA without outcome-based gene ranking. This directly compares adding gene expression to chromosome 3 on identical patients and folds.

## 9. Cross-Validation and Performance

![Cross-validation design](../results/figures/cross-validation.png)

Repeated five-fold stratified cross-validation holds out patients in each fold. Clinical/genomic baselines and the primary matched comparison use ten repetitions (50 folds); the four gene-only models use five repetitions (25 folds). Splits are stratified by event status. The gene-model comparison shares the same cohort with the reference but uses a different number of repetitions; the primary matched comparison uses identical folds for all three models.

The concordance index measures the ranking of comparable patient pairs while accounting for censoring. A score of 0.5 represents chance-level ranking and 1.0 perfect ranking. Fold standard deviations describe variability, not confidence intervals or classification accuracy.

### Baseline models — 71 patients, 26 events

![Baseline models](../results/figures/baseline-models.png)

| Model | Mean C-index | Fold SD |
|---|---:|---:|
| Age + tumor size | 0.65 | 0.17 |
| Chromosome 3 only | 0.77 | 0.06 |
| Chromosome 3 + BAP1 | 0.75 | 0.08 |
| Chromosome 3 + age + tumor size | 0.80 | 0.12 |

### Gene expression models — 72 patients, 27 events

![Model comparison](../results/figures/model-comparison.png)

| Model | Mean C-index | Fold SD |
|---|---:|---:|
| Chromosome 3 only | 0.76 | 0.09 |
| Ridge Cox | 0.84 | 0.11 |
| Elastic-net Cox | 0.83 | 0.10 |
| PCA + Cox | 0.84 | 0.12 |
| Random survival forest | 0.82 | 0.10 |

Gene-only performance does not, by itself, establish additional predictive value beyond chromosome 3.

## 10. Statistical Validation

### Outcome permutation

![Outcome permutation](../results/figures/outcome-permutation.png)

Paired survival times and event labels are shuffled ten times per gene model, with two repetitions of five-fold CV per shuffle. Feature selection and fitting are repeated. This exploratory comparison is not a formal test with a matched evaluation design or adequate permutations for precise tail probabilities.

| Model | Observed | Mean shuffled | Highest shuffled |
|---|---:|---:|---:|
| Ridge Cox | 0.84 | 0.49 | 0.66 |
| Elastic-net Cox | 0.83 | 0.50 | 0.70 |
| PCA + Cox | 0.84 | 0.49 | 0.65 |
| Random survival forest | 0.82 | 0.49 | 0.59 |

### Frequently selected genes

The ridge selection procedure is repeated over 25 training folds. The ten most frequently selected genes are compared between chromosome 3 groups using Mann–Whitney U tests.

| Gene | Selected folds | Mean log2 expression difference (loss − no complete loss) | p-value |
|---|---:|---:|---:|
| HTRA3 | 25/25 | +3.5 | 3e-12 |
| ST8SIA2 | 25/25 | +2.9 | 2e-09 |
| SSX5 | 24/25 | +4.1 | 4e-10 |
| GEM | 24/25 | +2.9 | 3e-10 |
| ANPEP | 23/25 | +2.5 | 9e-08 |
| ISM1 | 22/25 | +4.1 | 6e-11 |
| LIMS2 | 19/25 | −2.9 | 2e-11 |
| SLC1A1 | 19/25 | +2.5 | 2e-08 |
| CORO6 | 19/25 | +2.6 | 8e-10 |
| JPH1 | 18/25 | +2.8 | 1e-10 |

All listed selection counts and reported expression contrasts were reproduced. These post-selection, unadjusted tests are exploratory; they suggest overlap with chromosome 3 status rather than demonstrate independent prognostic biomarkers.

### Chromosome 3-loss subgroup

Among 36 patients with complete chromosome 3 loss (22 progression events), ridge Cox achieved a mean C-index of 0.557 (fold SD 0.192), versus mean shuffled score 0.484 and maximum shuffled score 0.753. The small subgroup and high variability do not establish reliable within-group risk prediction.

## 11. Incremental Predictive Value

### Matched primary experiment

The primary comparison uses 72 patients, 27 progression events and identical repeated CV splits. In each training fold, the 1,000 highest-variance genes are standardized, projected onto three PCs and component scores scaled using the training data. Penalized Cox models use chromosome 3 only, PCs only, or both.

The chromosome 3 indicator is multiplied by 100 before Cox fitting. `lifelines` Cox fitting internally standardizes predictors; multiplying a predictor by a constant should not be assumed to reduce its effective penalty. The analysis uses a scalar penalty of 0.1, and no special unpenalized chromosome 3 coefficient is claimed. An explicit differential-penalty experiment would require separate validation.

| Model | Mean C-index | Fold SD | Observed-case/control AUC at 36 months |
|---|---:|---:|---:|
| Chromosome 3 only | 0.76 | 0.09 | 0.70 |
| Gene expression only | 0.80 | 0.12 | 0.76 |
| Chromosome 3 + gene expression | 0.80 | 0.11 | 0.75 |

The 36-month AUC compares observed events by the horizon against patients followed beyond it. Patients censored by the horizon without an event are not included as controls. It is not an inverse-probability-of-censoring-weighted (IPCW) AUC.

### Bootstrap and conditional permutation

The incremental C-index is the mean paired difference in held-out fold scores between the combined and reference models. The 95% interval uses 500 patient-level bootstrap resamples to reweight existing held-out predictions, not retrain the entire model. A conditional permutation test shuffles expression profiles within chromosome 3 groups, preserving the group relationship while disrupting within-group outcome associations. It uses 100 permutations, with three CV repetitions for both its observed statistic and each permutation (separate from the ten-repetition descriptive estimate).

![Incremental predictive value](../results/figures/incremental-predictive-value.png)

| Analysis | Patients | Events | Reference C-index | Combined C-index | Δ C-index | 95% interval | Permutation p |
|---|---:|---:|---:|---:|---:|---|---:|
| Primary PFS | 72 | 27 | 0.76 | 0.80 | +0.0369 | −0.0072 to +0.0872 | 0.1287 |
| PFS without 200 chr3-linked genes | 72 | 27 | 0.76 | 0.79 | +0.0311 | −0.0146 to +0.0807 | 0.1881 |
| Overall survival | 73 | 18 | 0.79 | 0.84 | +0.0431 | −0.0114 to +0.1019 | 0.1386 |
| Metastasis (eligible cohort) | 72 | 14 | 0.78 | 0.87 | +0.0858 | +0.0301 to +0.1382 | 0.0099 |

Differences use unrounded fold scores, so subtracting rounded columns may give a different value. The 200 genes most associated with chromosome 3 are selected for exclusion separately within each training fold. The primary PFS interval includes zero and the conditional p-value exceeds 0.05.

The diagnosis-origin metastasis analysis shows a positive observed improvement (combined C-index 0.87, incremental C-index +0.0858). Including the pre-diagnosis event in a sensitivity comparison produced a combined score of 0.85 and an incremental score of approximately +0.07; that comparison illustrates sensitivity to endpoint eligibility, rather than a valid incident-metastasis estimate. It is an exploratory secondary endpoint, sensitive to cohort eligibility and based on only 14 events. The p-value is nominal, not adjusted across analyses; the result is not independent validation and does not overturn the primary PFS conclusion. Death without metastasis is treated as censoring in this analysis; competing-risk methods would be an important extension.

### Proportional hazards diagnostic

Rank-transformed proportional hazards tests on the full-cohort combined Cox fit returned p-values of 0.8358 (chromosome 3), 0.6527 (PC1), 0.8778 (PC2) and 0.2112 (PC3). No test rejects at 0.05, but power is limited and these are in-sample model diagnostics.

## 12. Conclusions

| Research objective | Finding |
|---|---|
| Establish a chromosome 3 baseline | Complete loss is associated with worse observed PFS. |
| Evaluate gene-only models | Mean held-out C-index ranges from 0.82 to 0.84. |
| Assess molecular overlap | Frequently selected genes differ substantially by chromosome 3 status. |
| Evaluate within-loss prediction | Reliable improvement is not established in the small subgroup. |
| Test additional PFS predictive value | Mean improvement +0.0369; interval includes zero and permutation p = 0.1287. |

Gene expression carries risk-ranking information in this cohort, but the primary analysis does not establish a significant additional predictive benefit beyond chromosome 3 loss. A larger independent cohort, a prespecified analysis plan and external validation are needed.

## 13. Limitations

- **Sample size:** 72 patients and 27 events in the main comparison, with thousands of candidate features and high fold-to-fold variability.
- **Selection and missingness:** Exclusions based on observed outcomes and complete-case analyses may bias results. Sensitivity to including the four excluded patients has not been evaluated here.
- **Internal validation:** Repeated CV reuses the same cohort; it is not external validation. Hyperparameters and the number of selected genes are fixed rather than optimized in nested CV.
- **Preprocessing:** The cohort-wide zero-expression filter uses no outcome labels but is not strictly training-fold-only. All supervised feature selection and model PCA occur within training folds.
- **Uncertainty:** The bootstrap reweights existing predictions rather than retraining models; it does not capture all model-fitting uncertainty. Secondary analyses and post-selection gene tests are exploratory and not multiplicity-adjusted.
- **Censoring and competing risks:** Short follow-up, recorded PFS definitions, censoring assumptions and death as a competing event limit interpretation. The horizon-specific AUC is not IPCW-adjusted.
- **Model use:** No calibration, clinical utility assessment or deployment validation. The study is not a patient-level clinical tool.

## 14. Technologies and Skills

| Technology | Application |
|---|---|
| Python, pandas, NumPy | Data integration, cleaning, feature engineering and numerical analysis |
| SciPy | Statistical tests and rank calculations |
| Matplotlib | Research figures and statistical summaries |
| scikit-learn | PCA and repeated stratified cross-validation |
| lifelines | Kaplan–Meier, log-rank, Cox regression, concordance and diagnostics |
| scikit-survival | Random survival forest |
| Jupyter Notebook, VS Code | Research workflow and reproducible execution |
| Git, GitHub | Version control, documentation and safe data exclusions |

## 15. Reproducibility and Execution

```text
Uveal-Melanoma-Survival-Analysis/
├── README.md
├── uveal_melanoma_analysis.ipynb
├── requirements.txt
├── .gitignore
├── .gitattributes
├── docs/
│   ├── methodology.md
│   ├── data_dictionary.md
│   ├── research_workflow.png
│   └── reproducibility.md
├── src/
├── tests/
├── data/
│   └── README.md
└── results/
    ├── figures/       # Research figures
    └── aggregate/     # Reproduced aggregate metrics, fingerprints and environment
```

### Verified local environment

The notebook reached its final export on Windows on December 16, 2026. The direct dependency versions from that run are pinned in `requirements.txt` (not a full transitive lock).

| Dependency | Version |
|---|---|
| Python | 3.10.11 |
| pandas | 2.3.3 |
| NumPy | 2.2.6 |
| SciPy | 1.15.3 |
| Matplotlib | 3.10.9 |
| scikit-learn | 1.7.2 |
| lifelines | 0.30.0 |
| scikit-survival | 0.25.0 |
| ipykernel | 7.3.0 |

JupyterLab was not installed during the verified run; VS Code with a Python kernel was used. PCA random states are fixed to 0. The notebook records package versions, SHA-256 input hashes and cohort checks. All six input files matched the recorded SHA-256 fingerprints and byte counts, including the clinical TSV export. See [environment metadata](../results/aggregate/environment.json) and [input fingerprints](../results/aggregate/input_fingerprints.json).

### Run locally

Clone the repository, create an isolated environment using Python 3.10.11, and install the pinned dependencies. For Windows PowerShell with the Python launcher:

```powershell
git clone https://github.com/DeepakGude/Uveal-Melanoma-Survival-Analysis.git
cd Uveal-Melanoma-Survival-Analysis
py -3.10 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

For macOS/Linux, substitute `python3.10 -m venv .venv` and `.venv/bin/python -m pip install -r requirements.txt`.

Obtain the six input files using [data/README.md](../data/README.md). Verify the inputs against the recorded hashes if reproducing this exact run; different exports may yield different results. Open the notebook in VS Code with Python and Jupyter support, select the virtual environment as the kernel, and run all cells from the project root. If using JupyterLab instead, install it separately. Permutation testing can be computationally intensive.

A successful run writes its own `results/generated/reproducibility/` folder with processed data, generated figures, aggregate tables, and `capstone_aggregate_results.zip`. Its completion marker indicates the final export was reached, not that every research assumption is valid. The committed [aggregate results](../results/aggregate/README.md) are the verified local run. The notebook imports reusable modules from `src/`; outputs are cleared for privacy. The research figures include descriptive summaries and the incremental-value plot based on the aggregate results. All 10 unit tests passed, and the complete local execution produced 17 aggregate artifacts identical to the reference run.

Do not commit raw datasets, processed patient tables, generated patient-identifying plots, or executed notebook outputs. The `.gitignore` excludes these paths and permits reviewed aggregate CSVs under `results/aggregate/`. Obtain appropriate permissions before distributing academic materials or patient-level datasets. No software license has been selected.

## 16. Research Credits and References

This repository presents the computational analysis from the Clarkson University master’s capstone. See [reproducibility notes](../docs/reproducibility.md) for execution and verification details.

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
