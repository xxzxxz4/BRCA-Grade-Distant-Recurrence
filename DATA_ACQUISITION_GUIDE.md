# Data acquisition and figure input access

Patient-level source inputs must be obtained from the original provider and used in an authorized local environment. The archived analyses use the clinical supplements for Rueda et al. and Staaf et al., fixed SCAN-B records listed below, and, for METABRIC expression, cBioPortal DataHub commit `86690e1ed9752b1dcd50b5657f5f05eafa4b6b78`. Use the historic cohort and assay crosswalks only through the authorized data custodian. Those crosswalks are outside this software release.

- [METABRIC clinical paper and supplements](https://doi.org/10.1038/s41586-019-1007-8)
- [Pinned METABRIC expression source](https://github.com/cBioPortal/datahub/tree/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/brca_metabric)
- [SCAN-B 2026 data, Mendeley v1](https://doi.org/10.17632/w8tsvd5zrf.1)
- [SCAN-B 2022 paper and clinical supplement](https://doi.org/10.1038/s41523-022-00465-3)
- [SCAN-B 2022 expression, Mendeley v3](https://doi.org/10.17632/yzxtxn4nmd.3)

For figure replay, the original providers do not serve the exact frozen study-derived tables. Request the files in the [figure input index](FIGURE_INPUTS.tsv) from the corresponding author or authorized custodian, subject to file-specific permission. No public download link has been verified for the requested study files. After authorized acquisition, place the exact bytes at the specified relative paths, and run the plotter with `--check-inputs` to validate the inputs. Refer to the [third-party terms](THIRD_PARTY_LICENSES.md) for attribution and source restrictions.
