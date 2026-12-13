# Gene Expression Versus Chromosome 3 Loss for Predicting Progression in Uveal Melanoma

**Master's Capstone Project — Deepak Gude | MS Applied Data Science | Clarkson University | 2026**

## 1. Project Overview

Uveal melanoma (UVM) is a rare cancer that develops in the uvea of the eye. Even after treatment of the primary tumor, patients can experience disease progression or distant metastasis. Identifying patients with a higher risk of progression is an important research problem because it may inform future approaches to follow-up care.

Chromosome 3 loss is an established prognostic marker in UVM. However, gene expression captures the activity of thousands of genes within a tumor and may contain additional information about progression risk. Since chromosome 3 loss is associated with changes in gene expression, these two sources of information may overlap.

### Research Question

**Does gene expression improve the prediction of progression-free survival beyond chromosome 3 loss alone?**

The project integrates clinical data, chromosome-arm copy-number alterations, somatic mutations and RNA expression from The Cancer Genome Atlas (TCGA). It evaluates clinical and genomic baseline models, compares four gene expression-based survival models and tests whether a combined model provides additional predictive value.

### Results at a Glance

| Metric | Result |
| --- | --- |
| Original TCGA cohort | 80 patients |
| Prepared dataset | 76 patients, 26 patient variables |
| Gene expression features | 20,511 before modeling filters |
| Main matched analysis | 72 patients, 27 progression events |
| Chromosome 3-only mean C-index | 0.76 |
| Best gene expression model mean C-index | 0.84 |
| Combined model improvement (matched comparison) | +0.04 C-index |
| Bootstrap 95% interval | −0.01 to 0.09 |
| Permutation test | p = 0.13 |

**Main finding:** Gene expression contains information about progression risk, but the study did not establish a statistically significant improvement beyond chromosome 3 loss. This is exploratory academic research, not a clinically validated prediction tool.

### Table of Contents

- [2. Research Background](#2-research-background)
- [3. Data Sources and Variables](#3-data-sources-and-variables)
- [4. Data Preparation](#4-data-preparation)
- [5. Exploratory Data Analysis](#5-exploratory-data-analysis)
- [6. Survival Analysis](#6-survival-analysis)
- [7. Gene Expression Analysis](#7-gene-expression-analysis)
- [8. Predictive Modeling](#8-predictive-modeling)
- [9. Cross-Validation and Model Performance](#9-cross-validation-and-model-performance)
- [10. Statistical Validation](#10-statistical-validation)
- [11. Additional Predictive Value](#11-additional-predictive-value)
- [12. Key Findings and Conclusion](#12-key-findings-and-conclusion)
- [13. Limitations](#13-limitations)
- [14. Technologies and Skills](#14-technologies-and-skills)
- [15. Repository Structure and Execution](#15-repository-structure-and-execution)
- [16. Research Credits and References](#16-research-credits-and-references)

---

## 2. Research Background

### Progression, Metastasis and Survival

Progression refers to recorded worsening or recurrence of disease; metastasis is spread to distant organs. Overall survival measures time to death, whereas progression-free survival (PFS) is the primary outcome used in this study. Patients without recorded progression are censored at their last recorded follow-up. A patient who is censored is not necessarily permanently progression-free.

A time-to-event approach is used instead of ordinary binary classification because patients have different follow-up durations and some have not experienced the event by the end of observation.

### Literature Review

| Study | Approach | Main finding | Relevance to this project |
| --- | --- | --- | --- |
| Onken et al. (2004) | Gene expression profiling of primary UVM | Identified molecular classes associated with metastatic death | Motivates gene expression-based prediction |
| Damato et al. (2010) | Copy-number profiling of 452 choroidal melanomas | Chromosome 3 loss and 8q gain were associated with adverse outcomes | Supports chromosome 3 as the baseline predictor |
| Robertson et al. (2017) | Multi-platform analysis of 80 TCGA UVM tumors | Identified four molecular and clinical subsets associated with chromosome status and mutations | Provides the same patient cohort analyzed in this project |

### Research Gap and Objectives

Prior research establishes the importance of chromosome 3 status and gene expression. This project focuses specifically on whether the latter improves risk ranking when chromosome 3 status is already available.

- Integrate multiple genomic and clinical sources at the patient/sample level.
- Explore relationships between genetic markers and disease progression.
- Establish clinical and genomic baseline survival models.
- Compare gene expression-based approaches with held-out patient evaluation.
- Investigate whether predictive gene expression patterns reflect chromosome 3 status.
- Quantify the incremental performance of a combined model and its uncertainty.

---

## 3. Data Sources and Variables

### TCGA Uveal Melanoma Dataset

Source: [Uveal Melanoma (TCGA, PanCancer Atlas) — cBioPortal](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018)

Study ID: `uvm_tcga_pan_can_atlas_2018`

The original cohort contains 80 patients, with one primary tumor sample per patient. The analysis uses the following study files. Raw and processed patient data are not distributed in this repository; see [dataset setup instructions](data/README.md).

| File | Purpose |
| --- | --- |
| `uvm_tcga_pan_can_atlas_2018_clinical_data.tsv` | Clinical export, patient/sample IDs, progression and overall survival, genomic summary measures |
| `data_timeline_status.txt` | Diagnosis, age, clinical tumor size and stage, metastasis and follow-up dates |
| `data_armlevel_cna.txt` | Chromosome-arm gains and losses |
| `data_mutations.txt` | Gene symbols and tumor sample barcodes for mutation indicators |
| `data_clinical_patient.txt` | Patient sex |
| `data_mrna_seq_v2_rsem.txt` | RNA expression matrix |

### Data Dictionary — Prepared Patient Table

| Variable | Description |
| --- | --- |
| `patient_id` | Unique patient identifier |
| `sample_id` | Tumor sample identifier used to align genomic records |
| `pfs_months` | Observed progression-free survival time in months |
| `pfs_status` | Original progression/censoring status |
| `pfs_event` | 1 = recorded progression; 0 = censored |
| `os_months` | Observed overall survival time in months |
| `os_status` | Original overall survival status |
| `os_event` | 1 = death; 0 = censored/alive at last follow-up |
| `metastasis_event` | 1 = distant metastasis recorded; 0 = none recorded |
| `metastasis_months` | Months to recorded metastasis or last follow-up/death when available |
| `age` | Age at initial diagnosis, in years |
| `sex` | Recorded patient sex |
| `tumor_size_class` | Original clinical T classification |
| `stage` | Original clinical cancer stage |
| `aneuploidy_score` | Summary measure of chromosome-arm alterations |
| `fraction_genome_altered` | Fraction of genome affected by copy-number alterations |
| `mutation_count` | Recorded tumor mutation count |
| `tmb` | Nonsynonymous tumor mutational burden |
| `chr3_loss` | Loss of both chromosome 3 arms (3p and 3q) |
| `chr8q_gain` | Gain of chromosome arm 8q |
| `chr6p_gain` | Gain of chromosome arm 6p |
| `bap1_mutated` | BAP1 mutation record present |
| `sf3b1_mutated` | SF3B1 mutation record present |
| `eif1ax_mutated` | EIF1AX mutation record present |
| `gnaq_mutated` | GNAQ mutation record present |
| `gna11_mutated` | GNA11 mutation record present |

The copy-number indicators retain missing values when required arm measurements are unavailable. Mutation indicators represent presence of a mutation record in the source, not a separate assessment of pathogenicity.

### Gene Expression Dataset

The prepared gene expression matrix contains 76 tumor samples and 20,511 gene columns. Gene symbols identify columns, and sample IDs identify rows. The matrix is aligned with the prepared patient table before analysis.

---

## 4. Data Preparation

### End-to-End Workflow

```mermaid
flowchart TD
    A[TCGA clinical and timeline data] --> D[Patient-level clinical table]
    B[Copy-number and mutation data] --> D
    C[RNA expression data] --> E[Log-transformed gene matrix]
    D --> F[Align samples and apply cohort exclusions]
    E --> F
    F --> G[Exploratory data analysis]
    F --> H[Survival modeling]
    H --> I[Repeated stratified cross-validation]
    I --> J[Statistical validation and incremental-value analysis]
```

### 4.1 Clinical Data Cleaning

- Read the clinical TSV into a pandas DataFrame (80 patients × 60 columns).
- Drop 31 columns that are entirely missing, leaving 29 columns.
- Retain identifiers, progression-free and overall survival outcomes, and selected genomic summary measures.
- Check the original event labels before converting them into binary event indicators.

### 4.2 Timeline and Patient Data Integration

The timeline file is used to retrieve age at initial diagnosis, clinical T classification and cancer stage. The earliest recorded distant metastasis date is selected per patient. Last follow-up or death dates provide censoring times for patients without recorded metastasis. Timeline days are converted to months by dividing by 30.44. Patient sex is mapped from the patient-level clinical file.

### 4.3 Chromosomal Copy-Number Features

The arm-level copy-number table is transposed to obtain one record per tumor sample. The notebook creates three indicators:

| Feature | Rule |
| --- | --- |
| Chromosome 3 loss | Both 3p and 3q have status `Loss` |
| 8q gain | 8q has status `Gain` |
| 6p gain | 6p has status `Gain` |

Partial chromosome 3 loss does not satisfy the complete-loss definition. In the charts, the label “intact” refers to the comparison group without complete chromosome 3 loss, not necessarily absence of every chromosome 3 alteration.

### 4.4 Mutation Features

Mutation records are matched using tumor sample barcodes. BAP1, SF3B1, EIF1AX, GNAQ and GNA11 are represented as binary indicators: 1 if a corresponding mutation record exists, 0 otherwise.

### 4.5 Gene Expression Transformation

Rows without a gene symbol are removed, duplicate gene symbols are averaged, and the expression values are transformed using:

```text
Transformed expression = log2(expression + 1)
```

The expression matrix is transposed so that each row corresponds to a tumor sample. The patient and gene expression tables are aligned using sample IDs, with patient ID uniqueness and matching sample order checked.

### 4.6 Cohort Exclusions and Missing Data

Four patients who died without recorded progression or metastasis were excluded because their cause of death was unknown. This produced the prepared cohort of 76 patients. Missing clinical data were not imputed; analyses use the records with the required variables available.

| Analysis | Patients | Progression events |
| --- | ---: | ---: |
| Original cohort | 80 | 30 |
| Prepared cohort / EDA | 76 | 30 |
| Patients with recorded PFS time | 75 | 29 |
| Four-model clinical/genomic baseline comparison | 71 | 26 |
| Main matched gene expression comparison | 72 | 27 |
| Complete chromosome 3-loss subgroup | 36 | 22 |

The notebook writes the two prepared datasets to `data/processed/base_table.csv` and `data/processed/gene_expression.csv`. Both are kept out of version control.

---

## 5. Exploratory Data Analysis

### 5.1 Missing Values

![Missing values by variable](results/figures/missing-values.png)

Five of the 26 prepared patient variables contain missing values. Chromosome 8q gain has the largest amount of missing data (13 of 76 patients), followed by chromosome 3 status (3), chromosome 6p gain (2), tumor size (1) and PFS time (1). The remaining 21 variables are complete. This is why sample sizes vary between analyses.

### 5.2 Distribution of Patient Outcomes

![Distribution of recorded outcomes](results/figures/patient-outcomes.png)

| Outcome | Patients | Percentage of prepared cohort |
| --- | ---: | ---: |
| Progression | 30 | 39.5% |
| Death | 19 | 25.0% |
| Distant metastasis | 16 | 21.1% |

These outcomes overlap and are not mutually exclusive.

![Overlap of progression, survival and metastasis](results/figures/outcome-overlap.png)

All 16 patients with recorded metastasis also experienced progression. Among the 30 patients with progression, 19 died and 11 were alive at the last follow-up. The 46 patients without recorded progression were alive and had no recorded metastasis in the prepared cohort. This pattern must be interpreted in light of the four excluded patients.

### 5.3 Follow-Up Time

| Group | Patients with PFS time | Median observed time (months) | Minimum | Maximum |
| --- | ---: | ---: | ---: | ---: |
| No recorded progression | 46 | 25.8 | 0.1 | 82.2 |
| Progression | 29 | 12.5 | 1.2 | 66.4 |
| All patients with PFS time | 75 | 22.0 | 0.1 | 82.2 |

The reverse Kaplan–Meier estimate of median follow-up was 31.8 months. The median observed times in the table are descriptive and should not be confused with Kaplan–Meier median PFS estimates. Short follow-up makes it important to account for censoring.

### 5.4 Numerical Variables

![Distributions of numerical variables](results/figures/numerical-distributions.png)

- **Age:** approximately 22–86 years, with a median near 62.
- **Aneuploidy score:** right-skewed, with a median near 4 and a small number of high values.
- **Fraction of genome altered:** right-skewed, with a median near 0.14.
- **Mutation count:** approximately 4–21 mutations, with a median near 12.

### 5.5 Numerical Variables by Progression and Chromosome 3 Status

![Numerical group comparisons](results/figures/numerical-group-comparisons.png)

Dots show medians, thick bars show interquartile ranges and thin bars show the 5th to 95th percentiles. Patients with recorded progression and patients with chromosome 3 loss tended to have higher aneuploidy scores and fractions of genome altered. Differences were more pronounced between chromosome 3 groups; age and mutation count showed substantial overlap.

### 5.6 Spearman Correlation Analysis

![Spearman correlation heatmap](results/figures/spearman-correlation.png)

| Variable pair | Spearman correlation |
| --- | ---: |
| Chromosome 3 loss and progression | 0.50 |
| Aneuploidy score and progression | 0.29 |
| Fraction of genome altered and progression | 0.28 |
| Aneuploidy score and fraction of genome altered | 0.96 |

Chromosome 3 loss had the strongest association with progression among the variables shown. The high correlation between aneuploidy score and fraction of genome altered suggests substantial redundancy. These are descriptive associations, not causal effects or survival-model coefficients.

### 5.7 Progression by Genetic Marker

![Progression rates by genetic marker](results/figures/genetic-marker-progression.png)

| Marker | Without marker | With marker |
| --- | ---: | ---: |
| Chromosome 3 loss | 14% (5/36) | 61% (22/36) |
| Chromosome 8q gain | 25% | 55% |
| EIF1AX mutation | 43% | 10% |

Chromosome 3 loss produced the largest difference in observed progression rates. Chromosome 8q gain was also associated with higher progression, while EIF1AX mutation was associated with a lower observed rate; the latter group included only ten patients. These percentages use available marker data and do not adjust for follow-up time.

### 5.8 Genetic Markers by Chromosome 3 Status

![Genetic marker overlap by chromosome 3 status](results/figures/marker-overlap.png)

Chromosome 8q gain occurred in approximately 91% of patients with complete chromosome 3 loss and 38% of patients without complete loss (among patients with the relevant measurements). BAP1 mutations were observed only in the complete-loss group. Chromosome 6p gain, SF3B1 and EIF1AX mutations were more common in the group without complete chromosome 3 loss.

These relationships suggest that several genomic features may carry overlapping information. This motivates the incremental-value analysis rather than assuming that adding more genomic predictors automatically improves prediction.

### 5.9 Progression by Sex, Tumor Size and Cancer Stage

![Progression by categorical variables](results/figures/categorical-progression.png)

Progression rates were similar for female and male patients (38% and 39%). Tumor size did not show a consistent progression pattern. Observed progression rates increased across stage groups (29% for Stage II, 44% for Stage III and 100% for Stage IV). However, Stage IV contained only two patients, and size 2 contained four; yellow bars identify groups with fewer than five patients. These small groups should not be used to draw strong conclusions.

---

## 6. Survival Analysis

### Kaplan–Meier Curves

The Kaplan–Meier estimator describes the estimated probability of remaining progression-free over time while accounting for right-censored observations. Log-rank tests compare survival curves between patient groups.

![Kaplan–Meier progression-free survival curves](results/figures/kaplan-meier.png)

| Comparison | Log-rank p-value | Interpretation |
| --- | ---: | --- |
| Chromosome 3 status | < 0.001 | Shorter PFS in patients with complete loss |
| Chromosome 8q gain | 0.010 | Shorter PFS in patients with gain |
| Tumor size | 0.091 | No statistically significant difference at 0.05 |
| Cancer stage | < 0.001 | Differences across stages; very small Stage IV group |

These exploratory, unadjusted comparisons reinforce the selection of chromosome 3 status as the main baseline. They do not establish independent causal effects, and the p-values are not presented as multiplicity-adjusted.

---

## 7. Gene Expression Analysis

### 7.1 Principal Component Analysis (PCA)

PCA was used to visualize the high-dimensional gene expression dataset in two dimensions. The first two components explain approximately 33% of the variation (19% and 14%).

![PCA of gene expression by chromosome 3 status and progression](results/figures/gene-expression-pca.png)

The chromosome 3 groups show partial separation, whereas progression groups overlap considerably. This indicates that gene expression patterns are associated with chromosome 3 status, but the first two components alone do not cleanly distinguish progression groups. This PCA is descriptive and is separate from the training-fold PCA used in predictive models. The plotted samples are unlabeled.

### 7.2 Preparing Gene Features for Modeling

The original matrix has far more gene features than patients. Before modeling, the notebook removes a specified list of sex-linked genes and genes with zero expression in every prepared sample, leaving 19,490 features. The all-zero filter uses the prepared cohort and is not outcome-based. For the four gene expression models, further feature selection is performed within each training fold:

1. Select the 1,000 genes with the highest training-set variance.
2. Compute the individual concordance index of each gene with training-set PFS.
3. Rank genes by the absolute difference between their C-index and 0.5, capturing associations in either direction.
4. Select the 20 highest-ranked genes.
5. Standardize the selected genes using training-set means and standard deviations; apply those same statistics to the held-out set.
6. Fit the survival model and predict risk for held-out patients.

The outcome-based ranking, standardization and model PCA are not fitted on held-out patients. The number of genes was fixed before evaluation rather than selected using test-fold performance.

---

## 8. Predictive Modeling

### 8.1 Clinical and Genomic Baseline Models

Four penalized Cox proportional hazards models (penalizer = 0.1) were evaluated on the same 71 patients with complete required variables, including 26 progression events. Age was expressed in decades and clinical tumor size was converted into a numeric group.

| Model | Predictors |
| --- | --- |
| Clinical baseline | Age + tumor size |
| Main genomic baseline | Chromosome 3 status |
| Genomic combination | Chromosome 3 status + BAP1 mutation |
| Clinical/genomic combination | Chromosome 3 status + age + tumor size |

### 8.2 Gene Expression-Based Models

The four gene models were evaluated on 72 patients and 27 progression events, with the 20 genes selected in each training fold as described above.

| Model | Implementation | Fixed settings |
| --- | --- | --- |
| Ridge-penalized Cox | `lifelines.CoxPHFitter` | Penalizer = 1.0 |
| Elastic-net Cox | `lifelines.CoxPHFitter` | Penalizer = 0.5, L1 ratio = 0.5 |
| PCA + Cox | `sklearn.decomposition.PCA` + Cox | 3 components, penalizer = 0.1 |
| Random survival forest | `sksurv.ensemble.RandomSurvivalForest` | 200 trees, minimum leaf size = 5 |

**Ridge Cox:** Adds an L2 penalty to the Cox model to shrink coefficients and reduce instability when correlated gene features are used.

**Elastic-net Cox:** Combines L1 and L2 regularization to shrink coefficients and allow sparse solutions.

**PCA + Cox:** Combines the 20 selected genes into three principal components fitted on the standardized training data, then models those components with Cox regression.

**Random survival forest:** Uses an ensemble of survival trees to model potentially nonlinear relationships and interactions without assuming the Cox proportional hazards form.

---

## 9. Cross-Validation and Model Performance

### 9.1 Repeated Stratified Five-Fold Cross-Validation

![Five-fold cross-validation diagram](results/figures/cross-validation.png)

Each patient belongs to one test fold per repetition. Stratification preserves approximately similar proportions of progression events across folds. Four folds are used to fit the preprocessing and model, and the fifth is used for evaluation. Repetitions use different patient splits.

The four-model baseline comparison uses 10 repetitions (50 test folds). Each gene expression model uses five repetitions (25 test folds); the chromosome 3 reference uses 10. The separate incremental-value analysis uses identical folds across all three models, allowing a paired comparison.

### 9.2 Evaluation Metric — Concordance Index

The C-index evaluates how often a model assigns a higher predicted risk to a patient who experiences an earlier observed event, among comparable patient pairs. It accounts for censoring when determining which pairs are comparable.

| C-index | Meaning |
| ---: | --- |
| 0.50 | Chance-level ranking |
| 1.00 | Perfect ranking of comparable pairs |

The notebook reports the mean and standard deviation of the test-fold C-index values. Standard deviation measures variation across folds; it is not a confidence interval or a classification accuracy percentage.

### 9.3 Baseline Results (71 Patients)

![Baseline survival model results](results/figures/baseline-models.png)

| Model | Mean C-index | Fold SD |
| --- | ---: | ---: |
| Age + tumor size | 0.65 | 0.17 |
| Chromosome 3 only | 0.77 | 0.06 |
| Chromosome 3 + BAP1 | 0.75 | 0.08 |
| Chromosome 3 + age + tumor size | 0.80 | 0.12 |

The chromosome 3-only model performed better than the clinical baseline. The model including chromosome 3, age and tumor size achieved a slightly higher mean score, but the variation across folds does not establish a reliable improvement. Chromosome 3 was retained as the reference predictor.

### 9.4 Gene Expression Results (72 Patients)

![Gene expression model performance comparison](results/figures/model-comparison.png)

| Model | Mean C-index | Fold SD |
| --- | ---: | ---: |
| Chromosome 3 only | 0.76 | 0.09 |
| Ridge-penalized Cox (20 genes) | 0.84 | 0.11 |
| Elastic-net Cox (20 genes) | 0.83 | 0.10 |
| PCA + Cox (20 genes, 3 components) | 0.84 | 0.12 |
| Random survival forest (20 genes) | 0.82 | 0.10 |

The four gene expression models achieved mean C-index values from 0.82 to 0.84. Ridge Cox and PCA + Cox tied at 0.84 when rounded. The chromosome 3 reference differs slightly from the previous table because the patient cohort is different. These results show that gene expression carries useful risk-ranking information, but higher mean C-index values alone do not establish statistically significant improvement beyond chromosome 3.

---

## 10. Statistical Validation

### 10.1 Outcome-Permutation Analysis

To investigate whether the gene models were learning meaningful associations, the notebook randomly shuffled the paired survival time and event labels ten times per model and repeated the feature selection and model evaluation. The shuffled evaluations used two repetitions of five-fold CV, while the original gene models used five repetitions.

![Original outcomes versus shuffled outcomes](results/figures/outcome-permutation.png)

| Model | Original C-index | Mean shuffled score | Highest shuffled score |
| --- | ---: | ---: | ---: |
| Ridge Cox | 0.84 | 0.49 | 0.66 |
| Elastic-net Cox | 0.83 | 0.50 | 0.70 |
| PCA + Cox | 0.84 | 0.49 | 0.65 |
| Random survival forest | 0.82 | 0.49 | 0.59 |

All four models performed better with the original outcomes than in any of their ten shuffled evaluations. These limited permutation checks support the presence of predictive information, but do not show that it is independent of chromosome 3 status or constitute a formal proof of generalizability.

### 10.2 Most Frequently Selected Genes

The ridge Cox feature-selection process was repeated across 25 training folds, recording the selected genes. The ten most frequently selected genes were compared between patients with and without complete chromosome 3 loss using Mann–Whitney U tests.

| Gene | Selected folds | Mean log2 expression difference (loss − no complete loss) | p-value |
| --- | ---: | ---: | ---: |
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

HTRA3 and ST8SIA2 were selected in every fold. Nine of the ten genes had higher mean transformed expression in the chromosome 3-loss group, while LIMS2 had lower expression. The tests are exploratory, post-selection and not adjusted for multiple comparisons. The results suggest that the predictive gene patterns may partly reflect the chromosome 3 distinction rather than provide independent prognostic information.

### 10.3 Prediction Within the Chromosome 3-Loss Group

A separate analysis evaluated ridge Cox using gene expression only among patients with complete chromosome 3 loss. This removes the ability to distinguish the two chromosome 3 groups.

| Metric | Result |
| --- | ---: |
| Patients | 36 |
| Progression events | 22 |
| Original mean C-index | 0.56 |
| Fold SD | 0.19 |
| Mean shuffled score | 0.48 |
| Highest shuffled score | 0.75 |

The observed score was close to chance and lower than the highest shuffled score. The small subgroup and high fold variability limit conclusions, but the analysis does not provide sufficient evidence of reliable prediction within the chromosome 3-loss group.

---

## 11. Additional Predictive Value

### 11.1 Matched Model Comparison

A separate experiment was designed to directly test the research question. Three penalized Cox models were evaluated using the same 72 patients and 27 progression events with identical five-fold splits repeated ten times.

Unlike the previous four gene models, this experiment selects the 1,000 highest-variance genes within each training fold, standardizes them, and reduces them to three principal components without outcome-based gene ranking. The notebook scales the component scores using training statistics. It also scales chromosome 3 by 100 in models that include it, reducing the effective penalty on that predictor relative to the PCs.

| Model | Predictors | Mean C-index | Fold SD | AUC at 36 months |
| --- | --- | ---: | ---: | ---: |
| Chromosome 3 only | Chromosome 3 status | 0.76 | 0.09 | 0.70 |
| Gene expression only | 3 PCs | 0.80 | 0.12 | 0.76 |
| Combined model | Chromosome 3 status + 3 PCs | 0.80 | 0.11 | 0.75 |

The AUC at 36 months compares patients with an observed event by that horizon against patients followed beyond it. Patients censored before or at the horizon without an event are not included as controls. This is a horizon-specific observed-case/control AUC, not an inverse-probability-of-censoring-weighted (IPCW) estimate.

### 11.2 Bootstrap Uncertainty and Conditional Permutation

The primary comparison measures the paired change in mean C-index between the combined model and the chromosome 3-only model.

```text
Incremental C-index = C-index(combined model) − C-index(chromosome 3 only)
```

The notebook uses 500 patient-level bootstrap resamples to reweight existing held-out predictions (not refit all models). The conditional permutation test shuffles gene expression profiles within each chromosome 3 group, retaining the relationship between gene expression and group membership while disrupting within-group associations with outcomes. The test uses 100 permutations and three CV repetitions per permutation, including its corresponding observed comparison.

| Statistic | Result |
| --- | ---: |
| Mean C-index improvement (rounded) | +0.04 |
| Bootstrap 95% interval | −0.01 to +0.09 |
| Conditional permutation p-value | 0.13 |

The interval includes zero and the permutation p-value exceeds 0.05. Therefore, the main analysis does not establish that adding gene expression to chromosome 3 status improves PFS prediction.

### 11.3 Sensitivity Analyses

The notebook also examines the impact of excluding 200 genes most associated with chromosome 3 status (selected within each training fold) and repeats the analysis using overall survival and metastasis as alternative outcomes.

![Incremental predictive value and sensitivity analyses](results/figures/incremental-predictive-value.png)

| Analysis | Chromosome 3-only C-index | Combined C-index | Approximate incremental C-index |
| --- | ---: | ---: | ---: |
| Primary PFS | 0.76 | 0.80 | +0.04 |
| PFS without 200 chromosome 3-linked genes | 0.76 | 0.79 | +0.03 |
| Overall survival | 0.79 | 0.84 | +0.04 |
| Metastasis | 0.78 | 0.85 | +0.07 |

Changes are calculated from unrounded model scores; subtraction of rounded columns may differ slightly. The PFS sensitivity analysis excluding 200 genes produced a bootstrap interval of approximately −0.01 to 0.08 and permutation p = 0.19. The alternative outcomes are exploratory analyses and should not be interpreted as independent external validation or as proof of an improvement for the primary outcome.

### 11.4 Proportional Hazards Diagnostic

The notebook checks proportional hazards using a rank-transformed time test on the final combined Cox model fitted to the full matched cohort. The p-values for chromosome 3, PC1, PC2 and PC3 are approximately 0.836, 0.653, 0.878 and 0.211, respectively. None rejects the proportional hazards assumption at 0.05, although the small cohort limits the diagnostic's power. This is a model diagnostic, not an evaluation on independent patients.

---

## 12. Key Findings and Conclusion

| Research question | Finding |
| --- | --- |
| Is chromosome 3 loss associated with progression? | Yes; observed progression rates were 61% with loss and 14% without complete loss, with a significant log-rank difference. |
| Do gene expression models rank progression risk? | Yes in this cohort; mean held-out C-index values ranged from 0.82 to 0.84. |
| Do the selected genes overlap with chromosome 3 information? | The selected genes show strong expression differences by chromosome 3 group, suggesting substantial overlap. |
| Can gene expression reliably predict risk within the loss group? | Not established; the subgroup model achieved 0.56 ± 0.19. |
| Does adding gene expression improve prediction beyond chromosome 3 alone? | The matched comparison improved mean C-index by 0.04, but the improvement was not statistically significant (p = 0.13). |

The study supports chromosome 3 loss as a strong marker of disease progression. Gene expression shows useful predictive information, but the available data do not provide sufficient evidence that it improves PFS prediction beyond chromosome 3 loss alone. Larger independent cohorts are needed to investigate this question further.

---

## 13. Limitations

- **Small sample size:** Only 72 patients and 27 progression events were available for the main comparison.
- **High-dimensional predictors:** Thousands of gene features relative to the number of patients increase the risk of overfitting.
- **Potential selection bias:** Excluding four patients with unknown cause of death may affect observed relationships.
- **Missing data and short follow-up:** Complete-case analyses change sample sizes; censored patients may progress after their last follow-up.
- **Small subgroup counts:** Some tumor-size, stage and mutation groups are very small.
- **Internal validation only:** Repeated CV uses a single TCGA cohort; no independent external validation was performed.
- **Exploratory statistical tests:** Marker and gene comparisons are not multiplicity-adjusted. The bootstrap uses existing out-of-fold predictions and does not capture every source of model-training uncertainty.
- **Risk ranking, not clinical deployment:** The analysis evaluates discrimination, not calibrated individual risk predictions or clinical utility.

---

## 14. Technologies and Skills

| Tool / Library | Application |
| --- | --- |
| Python | End-to-end data analysis and modeling |
| pandas / NumPy | File ingestion, joins, feature engineering and numerical operations |
| SciPy | Statistical tests and rank calculations |
| Matplotlib | Research visualizations and tables |
| scikit-learn | PCA and repeated stratified cross-validation |
| lifelines | Kaplan–Meier analysis, log-rank tests, Cox regression and concordance |
| scikit-survival | Random survival forest |
| Jupyter Notebook | Reproducible research workflow |
| Git / GitHub | Project documentation and version control |

The project demonstrates multi-source data integration, high-dimensional feature processing, censored-outcome modeling, model comparison, leakage-aware feature selection, permutation testing, bootstrap uncertainty estimation and communication of research limitations.

---

## 15. Repository Structure and Execution

```text
Uveal-Melanoma-Survival-Analysis/
├── README.md
├── uveal_melanoma_analysis.ipynb
├── requirements.txt
├── .gitattributes
├── .gitignore
├── data/
│   └── README.md
└── results/
    └── figures/
        └── PNG figures used throughout this README
```

### Setup

Use Python 3.10 (the original notebook records Python 3.10.11) or a compatible environment. Clone the repository and work from its root directory:

```bash
git clone https://github.com/DeepakGude/Uveal-Melanoma-Survival-Analysis.git
cd Uveal-Melanoma-Survival-Analysis
python -m venv .venv
```

Activate the environment on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

On macOS or Linux:

```bash
source .venv/bin/activate
```

Install dependencies and launch JupyterLab:

```bash
python -m pip install -r requirements.txt
jupyter lab
```

Follow the [data instructions](data/README.md) to obtain the study files and place them under `data/raw/`. Open `uveal_melanoma_analysis.ipynb` from the repository root and run the cells sequentially. The permutation tests may take substantial time. Intermediate tables are written to `data/processed/` and new plots to `results/generated/`; these are excluded from Git.

### Reproducibility and Sharing Notes

The notebook is adapted from the original capstone with portable paths, input checks and output directories, and a corrected model dictionary cell order. Its stored outputs were cleared because some contained sample identifiers. The figures in this README were saved from the original notebook; the analysis was not rerun to generate them. The notebook has been checked for Python syntax and structure, but not rerun end-to-end in the packaged environment. Exact dependency versions are not locked.

The original report and presentation are not included. Obtain appropriate author and institutional permission before publishing research materials; check the source dataset terms before redistributing patient-level data. No software license has been selected.

---

## 16. Research Credits and References

**Capstone report authors:** Deepak Gude, Sumona Mondal and Naveen Ramachandra Reddy — Clarkson University.

### Data Source and Research Literature

- Onken, M. D., Worley, L. A., Ehlers, J. P., & Harbour, J. W. (2004). Gene expression profiling in uveal melanoma reveals two molecular classes and predicts metastatic death. *Cancer Research, 64*(20), 7205–7209.
- Damato, B., Dopierala, J. A., & Coupland, S. E. (2010). Genotypic profiling of 452 choroidal melanomas with multiplex ligation-dependent probe amplification. *Clinical Cancer Research, 16*(24), 6083–6092.
- Robertson, A. G., Shih, J., Yau, C., et al. (2017). Integrative analysis identifies four molecular and clinical subsets in uveal melanoma. *Cancer Cell, 32*(2), 204–220.e15.
- cBioPortal for Cancer Genomics. [Uveal Melanoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018).

### Statistical and Modeling Methods

- Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association, 53*(282), 457–481.
- Cox, D. R. (1972). Regression models and life-tables. *Journal of the Royal Statistical Society: Series B, 34*(2), 187–220.
- Simon, N., Friedman, J., Hastie, T., & Tibshirani, R. (2011). Regularization paths for Cox's proportional hazards model via coordinate descent. *Journal of Statistical Software, 39*(5), 1–13.
- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: A review and recent developments. *Philosophical Transactions of the Royal Society A, 374*, 20150202.
- Ishwaran, H., Kogalur, U. B., Blackstone, E. H., & Lauer, M. S. (2008). Random survival forests. *Annals of Applied Statistics, 2*(3), 841–860.
- Harrell, F. E., Jr., Lee, K. L., & Mark, D. B. (1996). Multivariable prognostic models: Issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Statistics in Medicine, 15*(4), 361–387.
- Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*. Chapman & Hall.
- Heagerty, P. J., Lumley, T., & Pepe, M. S. (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics, 56*(2), 337–344.
