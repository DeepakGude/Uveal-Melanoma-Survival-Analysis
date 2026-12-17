# Aggregate research results

These tables and metadata were verified in a complete local notebook execution on December 16, 2026 using Python 3.10.11 on Windows. The 17 exported artifacts matched the reference run byte-for-byte. They contain aggregate statistics, model metrics, gene-level summaries, package versions and input file fingerprints, not patient identifiers or individual-level predictions.

The primary PFS analysis reports an incremental C-index of +0.0369 and conditional permutation p = 0.1287. The secondary diagnosis-origin metastasis analysis excludes a record with an event preceding diagnosis. See [methodology](../../docs/methodology.md) for the eligibility criteria and limitations.

`requirements_observed.txt` records direct installed dependencies, not a full transitive lock. The `COMPLETE.txt` marker confirms that the notebook reached its final export cell, not external validity. Fresh runs write artifacts under `results/generated/reproducibility/`, which is ignored by Git. Do not copy patient-level data or executed notebook outputs into the public repository.
