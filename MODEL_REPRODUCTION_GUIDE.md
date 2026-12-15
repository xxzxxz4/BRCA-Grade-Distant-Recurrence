# Historical model workflow context

The original analysis workflow uses cohort-specific cleaned patient inputs, historical preparation scripts and fingerprinted dependencies. The released historical code is intended for method inspection and, where the prerequisites are available, controlled reproduction by authorized analysts. It is not an end-to-end standalone analysis package.

- The original clinical and molecular workflows depend on source tables and historical protected intermediates. The SCAN-B clinical upgrade expects the separate historical A1, C0 and data-reconciliation inputs. The archived C1 input preparation and some lock runners are retained outside this release because they include internal QC and protected-input receipts. No patient-level inputs or gene-set member tables are provided.
- Core clinical and molecular fit scripts retain their original code and may rely on the historical workspace layout. Do not alter their cohort checks when reproducing the approved analysis.
- Clinical model software uses the historically recorded R 4.6.2, survival 3.8-12 and Python dependencies. See [statistical Python dependencies](requirements-statistical.txt) and the [separate acquisition guide](DATA_ACQUISITION_GUIDE.md).
- Full patient-level v2.0.0 reproduction has not been independently tested. Replaying frozen figure aggregates does not exercise those models.

The earlier public clinical workflow and its documentation remain in the [v1.0.0 GitHub release](https://github.com/xxzxxz4/BRCA-Grade-Distant-Recurrence/releases/tag/v1.0.0) and [historical archive](https://doi.org/10.5281/zenodo.25067954).
