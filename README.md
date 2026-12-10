# BRCA-Grade-Distant-Recurrence

**Version 1.0.0. Local packaging and verification complete.**

The original analysis code is licensed under the MIT License. Third-party datasets and gene sets remain subject to their respective terms of use.

This package recreates the two-cohort clinical statistics, the four-program exploratory transcriptomic results, and the publication figures. It uses a fresh working directory and leaves the source inputs untouched. All inputs and patient-level outputs should be handled separately under the applicable data terms. The package contains code, documentation, input fingerprints and aggregate verification benchmarks.

## Environment

The tested environment uses Python 3.15.2 with openpyxl 3.1.5, R 4.6.2 with survival 3.8-12, and R Cairo with Arial for plots. Make the Rscript executable available on PATH or pass --rscript with its full path. The independent calculations use Python's standard library and openpyxl for the official SCAN-B workbook. Use the pinned environment for exact resampling comparisons. For comparable visual outputs on another platform, install a licensed Arial font before plotting.

## Obtain and fingerprint inputs

Use schema/input_manifest.tsv for the six exact filenames, their versioned sources and SHA256 fingerprints. Download them on an authorized system and place the named files directly in a private input directory. Stage_path is the internal destination and does not change the required flat input layout.

1. Retrieve the two named Rueda text supplements from the versioned NLM locations in the manifest. Supplementary Table 5 supplies clinical records and Supplementary Table 6 supplies the molecular sample identities. The clinical-only run needs Table 5.
2. Retrieve the Staaf SCAN-B 2022 workbook from the linked NLM copy of Supplementary Data Table 1. The reader uses worksheet SCANB.9206. The publication DOI is 10.1038/s41523-022-00465-3. Verify the source hash. The publisher's copy or a future OA revision can differ in raw bytes.
3. Retrieve the public cBioPortal brca_metabric_mrna sample ID list from the manifest API link. Save the JSON array using the manifest filename. The content check normalizes list order and JSON whitespace.
4. Obtain the Hallmark human Entrez GMT 2025.1.Hs under the applicable terms. Extract the four specified sets with the command below. Keep the original provider file and derivative extracts private unless their terms and proposed distribution have been checked.
5. The full analysis needs gene expression for the exact RNA-matched group. Use an authenticated authorized local copy of the hashed matrix if you have one, or prepare the same bounded public cBioPortal request. The fetch flag makes HTTP requests for the matching samples and fixed Hallmark gene union. The coordinator validates the decompressed table. API changes can prevent an exact match. Keep the output and sample list private.

    python prepare_hallmark.py h.all.v2025.1.Hs.entrez.gmt PRIVATE_INPUTS/MSIGDB_HALLMARK_2025_1_ENTREZ_SELECTED.gmt
    python prepare_expression.py --inputs PRIVATE_INPUTS --scratch REQUEST_OUTPUT
    python prepare_expression.py --inputs PRIVATE_INPUTS --scratch REQUEST_WITH_API --fetch

The dry run builds the METABRIC analysis set and prepares the same 561 linked sample requests without sending them. If using the API route, copy the generated METABRIC_SELECTED_ENTREZ_LOG2.tsv.gz to PRIVATE_INPUTS before launching the full analysis. The run.py check normalizes line endings for the selected GMT and hashes exact ordered matrix cells after decompression.

## Check the inputs without running any models

    python verify_inputs.py --mode clinical --inputs PRIVATE_INPUTS
    python verify_inputs.py --mode full --inputs PRIVATE_INPUTS

The input checker uses the exact published-record fingerprints and the documented canonical formats. A clinical-only check needs the METABRIC clinical supplement and SCAN-B clinical workbook. A full check needs all six staged inputs.

## Run the analysis from this directory

    python run.py --mode clinical --inputs PRIVATE_INPUTS --out CLINICAL_WORKSPACE
    python run.py --mode full --independent --inputs PRIVATE_INPUTS --out FULL_WORKSPACE

Both output directory names must be new and outside the inputs directory. Run order:

1. Confirm each source fingerprint, derive METABRIC and SCAN-B patient records and split risk sets, and estimate the main cause-specific Cox fits and sensitivities. Build both cohort bridge fits with a common clinical adjustment set.
2. Reconstruct the cohort-specific competing-risk windows and bootstrap estimates. The clinical mode also estimates the six prespecified descriptive absolute risk differences.
3. Full mode derives the four locked scores, refits the molecular models and compares nested grade associations in the same patients. The independent switch runs separately implemented Efron and Aalen–Johansen and molecular score/interval checks, writing their detailed logs privately.
4. Compare the statistics with schema/expected_results.tsv. Full mode rebuilds Tables 1–3, checks the baseline table, and produces the eight publication figures in results/gate_g/figures. The results/gate_g/logs directory contains numerical comparison and command logs.

Consult schema/analysis_data_dictionary.tsv for field definitions and schema/baseline_sources.tsv for upstream results provenance. The plotting code reads the report stage plus its relative sibling outputs. It exports EPS, PDF, SVG, PNG, TIFF and RDS. Use vector artwork or rerun the script for editing. An RDS stores the replayable base R display list and can be loaded with readRDS and replayed with replayPlot after opening an R graphics device. The plotting files include only group-level summaries.

## Release boundaries and attribution

Patient-level records, sample identifiers, molecular matrices, Hallmark gene-set files, operational logs, credentials and analyses with individual data remain local. Obtain the six input files directly from the documented providers. The test fixtures under schema contain aggregate project results and input hashes. Use and redistribution of these materials remain subject to applicable data-use and licensing conditions. Examples of safe and private paths appear above. Keep the run output and acquired input directories outside this repository.

The companion study credits Rueda et al. (10.1038/s41586-019-1007-8), Staaf et al. (10.1038/s41523-022-00465-3), the cBioPortal METABRIC resource, and MSigDB Hallmark (10.1016/j.cels.2015.12.004). See schema/baseline_sources.tsv for sources and the data dictionary for the cohort-specific time anchors. The MIT License applies only to the original analysis software. Third-party data and gene sets remain subject to the terms of their providers. Repository links and the version DOI will be recorded after the actual release.
