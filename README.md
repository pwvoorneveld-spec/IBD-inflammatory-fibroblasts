# IBD inflammatory fibroblasts

Reproducibility materials for the author-approved inflammatory fibroblast manuscript (v7). The study examines how baseline fibroblast-associated transcriptional programmes relate to clinical outcomes in randomized ulcerative colitis trials of ustekinumab, golimumab and infliximab. Supporting analyses address disease severity, longitudinal expression and single-cell characterization.

The manuscript uses **iFib-10**, **iFib-25**, **iFib-32** and **genFib**. The first three denote the established inflammatory fibroblast signatures. genFib denotes the atlas-derived generic fibroblast transcriptional programme. IL11, Arijs-5 and Li-5 retain their names. The [nomenclature mapping](manuscript_restructure/publication_assets_v5/nomenclature_mapping.json) links these labels to the original analytical identifiers used in code and frozen outputs.

## Start here

| Resource | Purpose |
|---|---|
| [Data sources and expected inputs](DATA_SOURCES.md) | Accessions, filenames and acquisition instructions |
| [Reproducibility guide](REPRODUCIBILITY.md) | Execution order, input requirements and build commands |
| [Manuscript asset map](MANUSCRIPT_ASSET_MAP.csv) | Provenance for Figures 1–7, Supplementary Figures S1–S10 and Tables T1–T14 |
| [UNIFI endpoint verification](manuscript_restructure/UNIFI_endpoint_verification.md) | Deposited outcome definitions and count reconciliation |
| [Readiness report](REPOSITORY_READINESS_REPORT.md) | Static checks and remaining release decisions |

The scripts directory holds acquisition, preprocessing and required historical helpers. The phase directories under manuscript_restructure hold analytical code and selected frozen aggregate tables. The figures and supplementary_tables directories contain recovered assembly and table-building code. Methods and audit records are under manuscript_restructure/methods_audit and manuscript_restructure/technical_audit.

## Reproducibility status

**This repository has undergone static validation and has not been independently reproduced end to end.** Review [known limitations](KNOWN_LIMITATIONS.md) before running code. A full run requires authorized inputs and historical dependencies. The release tree contains no bundled individual-level data or patient-linked expression profiles. The full review workbook, final figure binaries and manuscript remain in the project archive. Figure-layout notes and export proofs in this repository describe the archived v5 assets. They do not claim to verify the author's final v7 typography.

Version v1.0.0 identifies this reproducibility snapshot. The [file manifest](Repository_file_manifest.csv) records its payload checksums. See [CITATION.cff](CITATION.cff) for the manuscript citation.

## Licence

The repository’s original analytical code is licensed under the [MIT License](LICENSE). Third-party datasets, materials and derived content subject to third-party terms retain their own licences and access conditions. Confirm the copyright-holder attribution with the institution before public distribution.
