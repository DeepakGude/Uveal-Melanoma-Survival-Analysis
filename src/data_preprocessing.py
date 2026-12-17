"""Clinical/genomic data integration and endpoint validation."""
import numpy as np
import pandas as pd


def prepare_cohort(df, STUDY):
    """Build the 26-variable cohort and aligned expression matrix.

    The supplied clinical frame must have its all-empty columns removed.
    Apply the study cohort eligibility criteria.
    """
    cols = {
        "Patient ID": "patient_id", "Sample ID": "sample_id",
        "Progress Free Survival (Months)": "pfs_months", "Progression Free Status": "pfs_status",
        "Overall Survival (Months)": "os_months", "Overall Survival Status": "os_status",
        "Aneuploidy Score": "aneuploidy_score", "Fraction Genome Altered": "fraction_genome_altered",
        "Mutation Count": "mutation_count", "TMB (nonsynonymous)": "tmb",
    }
    base = df[list(cols)].rename(columns=cols)


    for k in ("pfs", "os"):
        assert base[f"{k}_status"].str[0].isin(["0", "1"]).all()
        base[f"{k}_event"] = base[f"{k}_status"].str.startswith("1").astype(int)

    timeline = pd.read_table(STUDY / "data_timeline_status.txt", comment="#")
    status = timeline["STATUS"]

    diagnosis = timeline[status == "Initial Diagnosis"].set_index("PATIENT_ID")
    metastasis_day = timeline[status == "Distant Metastasis"].groupby("PATIENT_ID")["START_DATE"].min()
    last_day = timeline[status.isin(["Last Follow Up", "DECEASED"])].groupby("PATIENT_ID")["START_DATE"].max()

    pid = base["patient_id"]
    base["age"] = pid.map(diagnosis["AGE_AT_INITIAL_PATHOLOGIC_DIAGNOSIS"])
    base["tumor_size_class"] = pid.map(diagnosis["CLINICAL_T"])
    base["stage"] = pid.map(diagnosis["CLINICAL_STAGE"])
    base["metastasis_event"] = pid.isin(metastasis_day.index).astype(int)
    base["metastasis_months"] = pid.map(metastasis_day).fillna(pid.map(last_day)) / 30.44

    arm = pd.read_table(STUDY / "data_armlevel_cna.txt", index_col=0).drop(columns=["NAME", "DESCRIPTION"]).T

    def flag(state, *arms):
        s = arm[list(arms)]
        return (s == state).all(axis=1).astype(float).where(s.notna().all(axis=1))

    base["chr3_loss"] = base["sample_id"].map(flag("Loss", "3p_status", "3q_status"))
    base["chr8q_gain"] = base["sample_id"].map(flag("Gain", "8q_status"))
    base["chr6p_gain"] = base["sample_id"].map(flag("Gain", "6p_status"))

    mutation_data = pd.read_table(STUDY / "data_mutations.txt", comment="#", low_memory=False)

    for gene in ["BAP1", "SF3B1", "EIF1AX", "GNAQ", "GNA11"]:
        mutated = mutation_data.loc[mutation_data["Hugo_Symbol"] == gene, "Tumor_Sample_Barcode"]
        base[f"{gene.lower()}_mutated"] = base["sample_id"].isin(mutated).astype(int)

    patient_file = pd.read_table(STUDY / "data_clinical_patient.txt", comment="#", index_col="PATIENT_ID")
    base["sex"] = base["patient_id"].map(patient_file["SEX"])

    expr = pd.read_table(STUDY / "data_mrna_seq_v2_rsem.txt").dropna(subset=["Hugo_Symbol"]).drop(columns="Entrez_Gene_Id")
    gene_expression = np.log2(expr.groupby("Hugo_Symbol").mean() + 1).T.loc[base["sample_id"]]

    mask = (base["pfs_event"] == 0) & (base["metastasis_event"] == 0) & (base["os_event"] == 1)
    excluded = base.loc[mask, "patient_id"].tolist()

    base = base[~mask].reset_index(drop=True)
    gene_expression = gene_expression.loc[base["sample_id"]]
    return base, gene_expression, excluded

def validate_cohort(base, gene_expression):
    """Validate aligned rows and return the incident-metastasis cohort."""
    assert base["patient_id"].notna().all() and base["patient_id"].is_unique, "Patient IDs must be nonmissing and unique."
    assert base["sample_id"].notna().all() and base["sample_id"].is_unique, "Sample IDs must be nonmissing and unique."
    assert gene_expression.index.is_unique and gene_expression.columns.is_unique
    assert list(gene_expression.index) == list(base["sample_id"]), "Expression and clinical sample ordering differs."
    assert np.isfinite(gene_expression.to_numpy()).all(), "Expression contains missing or infinite values. Review the inputs."
    for event_col in ["pfs_event", "os_event", "metastasis_event"]:
        assert base[event_col].isin([0, 1]).all(), f"Invalid event indicator: {event_col}"
    # Exclude pre-diagnosis metastasis from the
    # secondary time-to-metastasis analysis only.
    pre_diagnosis = base["metastasis_months"] < 0

    metastasis_analysis_base = base.loc[~pre_diagnosis].copy()

    print("Patients with pre-diagnosis metastasis:",
          pre_diagnosis.sum())
    print("Patients retained in original dataset:", len(base))
    print("Patients eligible for metastasis analysis:",
          len(metastasis_analysis_base))

    for time_col in ["pfs_months", "os_months", "metastasis_months"]:
        data = metastasis_analysis_base if time_col == "metastasis_months" else base
        observed = data[time_col].dropna().to_numpy(dtype=float)

        assert np.isfinite(observed).all() and (observed >= 0).all(), \
            f"Invalid time values: {time_col}"

    return metastasis_analysis_base

def filter_expression(gene_expression):
    """Apply the outcome-independent expression filters."""
    # Remove sex-linked genes
    sex_genes = ["XIST", "TSIX", "RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "USP9Y", "UTY", "ZFY", "TXLNGY", "TMSB4Y", "PRKY", "NLGN4Y"]

    gene_expression_filtered = gene_expression.drop(columns=sex_genes, errors="ignore")
    # Remove genes that are zero in every patient
    gene_expression_filtered = gene_expression_filtered.loc[:, (gene_expression_filtered != 0).any()]

    return gene_expression_filtered
