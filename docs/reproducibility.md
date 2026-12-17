# Research reproducibility

The notebook and reusable Python modules provide an end-to-end analysis of six clinical and genomic input files. The published aggregate results were verified in a complete local execution using Python 3.10.11 on Windows on December 16, 2026.

## Reference results

| Metric | Verified result |
|---|---:|
| Prepared patients | 76 |
| Gene expression features before modeling filters | 20,511 |
| Primary cohort / events | 72 / 27 |
| Chromosome 3-only mean C-index | 0.76 |
| Gene-only models (range) | 0.82–0.84 |
| Combined PCA model C-index | 0.80 |
| Incremental C-index | +0.0369 |
| 95% bootstrap interval | −0.0072 to +0.0872 |
| Conditional permutation p-value | 0.1287 |

All 17 exported files matched the reference run byte-for-byte, including model metrics, cohort counts, six input fingerprints, and environment metadata. All 10 automated tests passed in the same local Python environment. This establishes reproducibility of the exported findings for the recorded inputs and settings, not external clinical validation.

## Endpoint eligibility

One patient has distant metastasis recorded four days before initial diagnosis. The diagnosis-origin time-to-metastasis analysis excludes this record only; other analyses use their own eligibility criteria. The eligible complete-case metastasis cohort contains 72 patients and 14 events. Its combined C-index is 0.87, incremental C-index +0.0858, and nominal permutation p = 0.0099. This is an exploratory secondary result, sensitive to cohort eligibility, and does not change the primary PFS conclusion.

## Execution and verification

1. Follow the [data setup instructions](../data/README.md) and compare all six inputs against [SHA-256 fingerprints](../results/aggregate/input_fingerprints.json).
2. Create a Python 3.10.11 environment and install the direct dependency versions in [requirements.txt](../requirements.txt).
3. From the project root, run `python -m unittest discover -s tests -v`.
4. Open [the notebook](../uveal_melanoma_analysis.ipynb) in the selected environment and run all cells.
5. Compare the generated aggregate tables with [the reference exports](../results/aggregate/). A completion marker confirms the final export was reached. Small numerical differences may occur on different platforms or dependency versions.

The notebook uses fixed random seeds for its stochastic analyses. The [environment record](../results/aggregate/environment.json) identifies the direct dependencies; it is not a full transitive lock. The notebook writes local data, figures and aggregate exports to `results/generated/reproducibility/`. Raw inputs, processed patient records and executed notebook outputs are excluded from public sharing.

## Interpretation limits

The bootstrap reweights existing held-out predictions rather than refitting the models. The horizon AUC is not IPCW-adjusted. Secondary tests are exploratory and not multiplicity-adjusted. No independent cohort has been used for external validation. See [methodology and limitations](methodology.md#13-limitations).
