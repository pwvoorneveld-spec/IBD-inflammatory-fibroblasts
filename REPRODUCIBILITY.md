# Reproducibility guide

This is the execution order for a future authorized reproduction. Use a disposable working copy. Several original scripts write beside their own source files. Keep acquired or generated individual-level files out of version control.

1. **Acquire and prepare inputs.** Check [data sources](DATA_SOURCES.md) for accessions and expected files. The core microarray steps, run from the working-copy root, are:

   ```sh
   bash scripts/00_download.sh
   python scripts/01_load.py raw data
   ```

   Review each download's source and checksum before loading. Acquire the additional atlas, longitudinal and single-cell inputs separately as described in the data guide. Historical utilities supply inputs to some checks. The verified phase scripts govern the manuscript populations and score definitions.

2. **Verify the definitions and baseline inputs.** Steps 2, 2B and 2C record the signature definitions, probe coverage, eligibility and atlas context. Step 6A supplies verified comparator membership to downstream steps, while Step 6B fixes the comparison inventory and order. The manuscript labels are iFib-10, iFib-25, iFib-32 and genFib. Keep source IDs unchanged when executing the analyses. Some inputs needed to rebuild Step 6A itself are unavailable in this tree.

3. **Follow the analysis dependencies.** Use the [asset map](MANUSCRIPT_ASSET_MAP.csv) for exact sources and [static dependency inventory](STATIC_DEPENDENCY_CHECK.csv) for input call sites.

   | Workflow | Manuscript outputs |
   |---|---|
   | Outcome-count reconciliation, Step 2 and Step 2C | Figures 1–2 and T1–T2 |
   | Baseline severity, Step 3 | Figure 3, S2–S3 and T3 |
   | Randomized outcomes and absolute benefit, Steps 4–5D | Figures 4–5, S4–S7 and T4–T6 |
   | Molecular comparators and OSM, Steps 6A–7B, with historical treated-only context | Figure 6, S8 and T7–T10 |
   | Prior exposure and longitudinal changes, Steps 8A–9C | Figure 7, S9 and T11–T12 |
   | Individual-gene associations and Oxford characterization, Steps 10 and 11A.2 | T13 and T14, plus S10 for Oxford |

4. **Build recoverable displays from frozen tables.** The Figure 5–7 builders use IBD_FIGURE_INPUT_DIR for the original phase-relative input layout and IBD_FIGURE_OUTPUT_DIR for outputs. The default output is build/figures. The retained code describes the pre-nomenclature assembly. Figure 6 needs the authorized scatterplot inputs and results/singlearm_validation.csv adjacent to the step root. Figure 7 and S9 need an authorized trajectory input. Full workbook production requires held worksheets. The T1/T2 Excel formatter also needs an authorized Node and Artifact Tool installation via CODEX_SPREADSHEET_DEPENDENCIES. The approved [display mapping](manuscript_restructure/publication_assets_v5/nomenclature_mapping.json) is separate from the analytical code.

5. **Validate in a controlled environment.** Review [environment observations](ENVIRONMENT.md) before choosing dependencies. Reproduce in a clean working copy and compare with frozen numerical artifacts. The existing regression suite is at manuscript_restructure/technical_audit/test_audit_suite.py. Use the archived PDF report for the v5 font and export check. The author refined the v7 typography manually. Those final layout steps are outside the verified build.

The local v1.0.0 snapshot passed static validation. No statistical workflow, regression suite or end-to-end reproduction was run during release finalization. See [known limitations](KNOWN_LIMITATIONS.md) for inputs and assembly steps that remain unavailable.
