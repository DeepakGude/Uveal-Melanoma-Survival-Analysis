# Data setup

Source: [cBioPortal — Uveal Melanoma (TCGA, PanCancer Atlas)](https://www.cbioportal.org/study/summary?id=uvm_tcga_pan_can_atlas_2018), study ID `uvm_tcga_pan_can_atlas_2018`.

Use the clinical TSV export and the study data archive from the original capstone. If you already have these files, copy them from your original folder. Otherwise retrieve the study data and clinical export from cBioPortal, subject to its terms; export filenames or column names may differ from those in the original project. The exact files expected by the notebook are:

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

The clinical TSV is the sample-level clinical table used in the original capstone. Do not substitute the archive's patient file for this export: its schema is different. The notebook reads the files directly and generates `data/processed/base_table.csv` and `data/processed/gene_expression.csv`. Both raw and processed data are excluded from Git. Do not add individual-level data or generated plots containing sample identifiers without appropriate review and permissions. The `.seg` file shown in the original folder is not used by the notebook.
