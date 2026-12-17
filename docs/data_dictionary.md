# Data dictionary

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


## Derived analysis fields

| Field | Definition |
|---|---|
| `tumor_size_group` | Label derived from clinical T classification |
| `stage_group` | Stage label parsed from recorded clinical stage |
| `tumor_size` | Numeric clinical T class used in Cox baselines |
| `age_decades` | Age divided by 10 |
| `pc1`–`pc3` | PCA scores learned within each training fold in the matched comparison |

Binary event flags are 1 for an observed event and 0 for censoring. Missing outcome times are excluded only from models requiring that endpoint. A pre-diagnosis metastasis is not an incident event after diagnosis and is excluded only from that secondary endpoint. See [data setup](../data/README.md) and [methodology](methodology.md).
