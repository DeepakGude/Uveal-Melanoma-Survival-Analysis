# Data access and local setup

The study uses Uveal Melanoma (TCGA, PanCancer Atlas), study ID `uvm_tcga_pan_can_atlas_2018`, available through [cBioPortal](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018). Review the source study’s data-use terms before accessing or redistributing any patient-level data. No patient-level input or processed files are distributed in the public repository.

## Required input files

Download/extract the study archive and obtain the sample-level clinical data TSV export from the study. Arrange the six files as follows (additional study files are not required):

```text
data/
└── raw/
    ├── uvm_tcga_pan_can_atlas_2018_clinical_data.tsv
    └── uvm_tcga_pan_can_atlas_2018/
        ├── data_timeline_status.txt
        ├── data_armlevel_cna.txt
        ├── data_mutations.txt
        ├── data_clinical_patient.txt
        └── data_mrna_seq_v2_rsem.txt
```

For the exact reproduction, compare files with [input fingerprints](../results/aggregate/input_fingerprints.json). The six input files matched the recorded SHA-256 hashes and byte counts in the verified analysis. A different clinical export or updated study archive may change results.

The notebook writes intermediate patient-level data and figures into `results/generated/reproducibility/`. Keep this directory, `data/raw/`, `data/processed/`, and other patient-level files local. Do not commit executed notebook outputs that contain patient identifiers or individual-level records. The public aggregate results are in `results/aggregate/`.
