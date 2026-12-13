# Verified Methods record

This source audit covers the seven main figures, supplementary Figures S1–S10 and Tables T1–T14. It includes the Oxford/TAURUS pretreatment single-cell characterization in S10. Spatial work and Oxford longitudinal material outside current manuscript scope are excluded. This is an evidence record for manuscript preparation.

**Evidence hierarchy.** Executable methods and their archived inputs take precedence for what was implemented. Numerical outputs and population ledgers establish what was reported. Scientific checkpoints provide supporting verification. Drafts and earlier proposals supply context only. Source publications and deposit metadata describe source cohorts, assays and consent where documented. Each audit entry identifies whether execution, output, or source description was verified. Conflicts are recorded in [Methods discrepancies](Methods_discrepancies.md).

Reviewed the [updated table source inventory](../figures/Updated_table_source_inventory.csv), [figure legend mapping](../figures/Supplementary_figure_legends.md), [final numerical verification](../supplementary_tables_final/numerical_verification_report.md), [research framework](../01_research_framework.md) and archived [Methods draft](../Materials%20and%20methods.docx). Source locators and limits are indexed in the [Methods source ledger](Methods_source_ledger.csv). No analytical script was executed.

## 1. Study design and dataset selection

### Search scope (M01.01)

Documented December 10, 2026 metadata screen of GEO DataSets/FTP using UC and therapy-name queries, local inventories, EMA EPAR indication checks, registrations and selected abstracts. Included anti-TNF, vedolizumab, ustekinumab, selective IL-23, JAK and S1P therapies. No indication of duplicate screening, comprehensive multi-database search, PRISMA flow or a prospective protocol.

**Evidence:** Documented procedure. **Limit:** Exact original discovery chronology and complete query/hit history not recovered. do not call this systematic.

[final_checkpoint_report.md](../phase1_step2d/final_checkpoint_report.md) (Search scope and limitations). Supporting records: [cohort_eligibility_inventory.md](../phase1_step2d/cohort_eligibility_inventory.md).

### Eligibility and candidate record (M01.02)

Principal eligibility required public pretreatment UC mucosal expression linked at patient level to randomized active/placebo allocation and induction outcome. Keep trial/endpoint separate. Definitive selection was UNIFI, PURSUIT and ACT1. No selection by signature performance. Candidate register lists unresolved and excluded entries individually.

**Evidence:** Verified records. **Limit:** The manuscript draft's pre-rescue rule is a design intention. universal patient-level rescue timing is not verified.

[final_cohort_eligibility.csv](../phase1_step2d/final_cohort_eligibility.csv) (Categories A–D). Supporting records: [cohort_selection_recommendation.md](../phase1_step2d/cohort_selection_recommendation.md).

### Randomized baseline (M01.03)

UNIFI GSE206285 (NCT02407236) n=550, 364 ustekinumab/186 placebo. PURSUIT GSE92415 (NCT00487539) n=87, 59 golimumab/28 placebo. ACT1 GSE23597 (NCT00036439) n=44, 31 pooled infliximab/13 placebo. These are biopsied transcriptomic subsets, not trial enrollment totals.

**Evidence:** Verified implementation and rows. **Limit:** Biopsied subset representativeness is not established by randomization of the parent trial.

[01_load.py](../../scripts/01_load.py) (Lines 51–93). Supporting records: [existing_cohort_outcome_counts.csv](../phase1_step2d/existing_cohort_outcome_counts.csv).

### Induction endpoints (M01.04)

UNIFI week-8 healing n=542, 56/358 active and 27/184 placebo, week-8 remission n=550, 49/364 and 14/186. PURSUIT W6 response 32/59 and 11/28. ACT1 W8 response 24/31 and 5/13. ACT1 W30 is a separate follow-up endpoint. Source Yes/Y is favourable (1), No/N is 0.

**Evidence:** Verified implementation and rows. **Limit:** Exact deposited UNIFI healing definition unrecovered. remission also uses the deposited label. Do not equate healing with a particular protocol composite.

[01_load.py](../../scripts/01_load.py) (Lines 51–87). Supporting records: [analytical_population.csv](../phase2_step5d/analytical_population.csv).

### Covariate inventory (M01.05)

UNIFI Mayo and disease duration 550/550, CRP 544, calprotectin 512, both neutrophil grades 493 each. PURSUIT Mayo 87/87, age appears in source metadata but was not retained. ACT1 Mayo absent. Loader zeros for prior anti-TNF in PURSUIT/ACT1 are defaults, not recorded patient histories.

**Evidence:** Verified implementation and rows. **Limit:** No independent reconstruction of histological grading or patient-level rescue timing.

[01_load.py](../../scripts/01_load.py) (Lines 58–89). Supporting records: [cohort_metadata_availability.csv](../phase1_step2d/cohort_metadata_availability.csv).

### Overlap and scope evolution (M01.06)

GSE12251 excluded from independent treatment comparisons because of ACT1 participant overlap, Step 2B records 22 shared participant labels across its 23 baseline biopsies. GSE16879 and GSE73661 IFX are separate reports with unresolved Leuven overlap. GSE245890 eligibility later changed only for descriptive paired changes, without individual response labels. Oxford is used for cross-sectional S10, Barcelona is omitted from current submission.

**Evidence:** Verified and documented scope change. **Limit:** No claim that the two Leuven samples are independent replication.

[04_singlearm.py](../../scripts/04_singlearm.py) (GSE12251 exclusions and pooled anti-TNF filter). Supporting records: [cohort_overlap_audit.csv](../phase1_step2b/cohort_overlap_audit.csv), [checkpoint_report.md](../phase4_step9c/checkpoint_report.md), [supplementary_table_checkpoint.md](../supplementary_tables_final/supplementary_table_checkpoint.md).

### Candidate disposition register

This is the documented non-spatial candidate list from the final and earlier eligibility records. Eligibility at screening does not imply use in the final manuscript. The targeted searches did not cover all possible repositories or sponsor holdings.

| Dataset or candidate | Final manuscript disposition and reason |
|---|---|
| GSE206285 UNIFI, GSE92415 PURSUIT, GSE23597 ACT1 | Included principal randomized UC induction cohorts. PURSUIT and ACT1 also contribute paired longitudinal data. |
| GSE212849 PROgECT | Historical treated-only golimumab, baseline and W6 healing. |
| GSE16879 and GSE73661 IFX | Separate treated-only longitudinal series. GSE16879 also in historical single-arm outcome display. GSE73661 IFX excluded from historical display because of unresolved patient overlap. |
| GSE73661 VDZ | Historical treated-only outcome display and separate visit-specific longitudinal analyses. |
| GSE245890 | Excluded from baseline outcome analysis for missing patient-linked response. Included later for W24 descriptive paired bulk changes. |
| GSE282122 Oxford | Independent cellular characterization in S10. Archived longitudinal Oxford analyses stay outside submitted T14. |
| GSE214695 Garrido-Trigo | Pooled single-cell reference for signature derivation/characterization, without trial-outcome evaluation. |
| GSE253006 Barcelona | Considered limited treated-only because of responder labels, then omitted from current manuscript given uncertain endpoint timing and comparability. |
| GSE282580 | Vedolizumab AmpliSeq with repeat site/visits, insufficient individual endpoint linkage and no placebo. |
| GSE327665 | Ustekinumab single-cell labels without verifiable baseline timing and unique-patient mapping. |
| GSE12251 | ACT1 overlap, so not an independent trial cohort. |
| CERTIFI | Crohn’s disease outside UC scope. |
| GSE72819 | Etrolizumab not eligible under dated EMA-approved UC therapy rule. |
| GSE261205 and GSE51785 | Insufficient identifiable baseline UC, assigned treatment and outcome linkage, or independent cohort designation. |
| GSE244981 and GSE221482 | Organoid and mouse series, respectively, outside eligible patient cohort scope. |
| Selective IL-23, S1P, other JAK cohorts, possible sponsor follow-up | No qualifying public cohort identified for the relevant comparisons, subject to recorded search limitations. UNIFI post-baseline biopsies would require further source access. |

Other out-of-scope modality records remain in the eligibility archive. [Final cohort register](../phase1_step2d/final_cohort_eligibility.csv) · [Earlier metadata inventory](../phase1_step2d/cohort_eligibility_inventory.md)

## 2. Transcriptomic preprocessing

### Array loader (M02.01)

Read deposited GEO series matrices and parse sample characteristics, rather than normalizing CEL files anew. GPL13158 for UNIFI/PURSUIT, GPL570 for ACT1/PROgECT/Leuven GSE16879, GPL6244 for GSE73661. Parse annotation ID and Gene symbol, drop missing symbols and symbols containing ///, exact probe join, then choose highest mean probe for each gene in the supplied selection universe. Apply log2(max(x,16)) when the matrix maximum exceeds 50. Else retain deposited scale.

**Evidence:** Verified implementation. **Limit:** Tie-breaking is inherited from sort/drop_duplicates. no explicit secondary probe priority. No de novo normalization or generic batch correction demonstrated.

[01_load.py](../../scripts/01_load.py) (read_series, annot, collapse; lines 5–47). Supporting records: [probe_annotation_mapping.csv](../phase1_step2/probe_annotation_mapping.csv), [technical_processing_audit.csv](../phase4_step9b/technical_processing_audit.csv), [technical_processing_audit.csv](../phase4_step9c/technical_processing_audit.csv).

### UNIFI deposited processing (M02.02)

GSE206285_series_matrix.txt.gz metadata reports ArrayStudio 10 RMA, join GSE206285_additional_sample_metadata.tsv.gz by GEO accession. Loader assigns healthy controls separately and collapses the deposited matrix before endpoint scoring. The locked disease scores exclude healthy controls.

**Evidence:** Verified implementation and input. **Limit:** Deposit does not provide an independent assay-batch adjustment procedure in this workflow.

[01_load.py](../../scripts/01_load.py) (Lines 51–64, 89–93). Supporting records: [GSE206285_series_matrix.txt.gz](../../raw/GSE206285_series_matrix.txt.gz), [checkpoint_report.md](../phase2_step4b/checkpoint_report.md).

### PURSUIT deposited processing (M02.03)

GSE92415_series_matrix.txt.gz reports ArrayStudio 9 RMA. Collapse e_all before retaining W0 drug/placebo plus healthy entries in the saved baseline matrix. Final UC scoring removes healthy entries. W6 is used only in paired follow-up scope.

**Evidence:** Verified implementation and input. **Limit:** Do not imply probe selection was limited to eligible randomized baseline samples.

[01_load.py](../../scripts/01_load.py) (Lines 66–76). Supporting records: [GSE92415_series_matrix.txt.gz](../../raw/GSE92415_series_matrix.txt.gz), [technical_processing_audit.csv](../phase4_step9b/technical_processing_audit.csv).

### ACT1 baseline provenance (M02.04)

GSE23597_series_matrix.txt.gz reports GCOS 1.4 global scaling to trimmed mean 500. The checked-in loader retains W0, keeps first sample per subject and applies collapse to W0 expression. Step 9B instead explicitly reconstructs the probe mapping from all 113 deposited arrays and verifies locked baseline concordance. P13 uses GSM578740. Log2 floor at 16 gives log2 intensity 4 for floor values.

**Evidence:** Conflict in provenance, output concordance archived. **Limit:** Which exact original loader revision wrote the locked ACT1 matrix is unresolved. Report 9B's actual reconstruction and zero recorded discrepancy without claiming original loader used 113 arrays.

[01_load.py](../../scripts/01_load.py) (Lines 78–87). Supporting records: [GSE23597_series_matrix.txt.gz](../../raw/GSE23597_series_matrix.txt.gz), [build_step9b.py](../phase4_step9b/build_step9b.py), [baseline_concordance.csv](../phase4_step9b/baseline_concordance.csv).

### Historical treated-only inputs (M02.05)

GSE212849_series_matrix.txt.gz (GPL570, deposited ArrayStudio 10 RMA), GSE16879_series_matrix.txt.gz (GPL570, deposited GCOS target average 150 followed by log floor/transform), GSE73661_series_matrix.txt.gz (GPL6244, deposited aroma.affymetrix RMA log2). Historical single-arm workflow collapses each deposited matrix before selecting fitted samples, with 73661 collapsed once across both therapies.

**Evidence:** Verified implementation and inputs. **Limit:** Historical probe selection is different from the baseline-selected probe map in Step 9C.

[04_singlearm.py](../../scripts/04_singlearm.py) (Lines 8–42). Supporting records: [GSE212849_series_matrix.txt.gz](../../raw/GSE212849_series_matrix.txt.gz), [GSE16879_series_matrix.txt.gz](../../raw/GSE16879_series_matrix.txt.gz), [GSE73661_series_matrix.txt.gz](../../raw/GSE73661_series_matrix.txt.gz).

### Step 9C platforms and inputs (M02.06)

Read GSE16879/GSE73661 deposited arrays and apply common gene collapse with probe choice based only on each eligible cohort baseline, fixed across visits. GSE245890 GPL24676 NovaSeq normalized count workbook receives log2(count+1) after exact-symbol handling, no array floor/probe map or full-series low-count filter. Workbook reader can sum exact duplicated symbols, reported none. No visit batch correction.

**Evidence:** Verified implementation and outputs. **Limit:** DESeq2 is deposited processing context, not a workflow rerun by this project.

[build_step9c.py](../phase4_step9c/build_step9c.py) (Input and processing blocks, approx. 136–207). Supporting records: [statistical_methods.md](../phase4_step9c/statistical_methods.md), [technical_processing_audit.csv](../phase4_step9c/technical_processing_audit.csv), [GSE245890_Normalized_counts.xlsx](../../raw/GSE245890/GSE245890_Normalized_counts.xlsx).

### Single-cell inputs (M02.07)

Atlas reference pipeline expects GSE214695 cell annotations and per-sample matrix/features/barcodes files, current programme analyses use its saved reference. Oxford Step 11A.2 reads locally deposited TAURUS_all and fibperi_final H5AD count matrices and supp_table1.xlsx, original annotation fields are preserved and compatible TAURUS cached counts/detections reused after auditing, where available.

**Evidence:** Verified implementation and outputs. **Limit:** No original all-cohort reference build environment or complete execution log recovered.

[07a_build_reference.py](../../scripts/07a_build_reference.py) (Lines 43–77). Supporting records: [build_step11a2.py](../phase6_step11a/build_step11a2.py), [h5ad_feature_coverage.csv](../phase6_step11a/h5ad_feature_coverage.csv), [taurus_archive_reuse_audit.csv](../phase6_step11a/taurus_archive_reuse_audit.csv).

## 3. Signature definitions

### S1 (M03.01)

Fixed 10-gene INFLAMMATORY_FIBROBLAST v1 mechanism list, alias S1. Project documentation says literature-informed. Per-gene inclusion rule or verified decision chronology unavailable, file timestamps cannot establish outcome independence.

**Evidence:** Verified membership; provenance incomplete. **Limit:** Do not claim independent or prospectively prespecified derivation.

[gene_sets.json](../../scripts/gene_sets.json) (INFLAMMATORY_FIBROBLAST). Supporting records: [literature_signature_inventory.md](../phase1_step2b/literature_signature_inventory.md).

### Fixed S2 selection (M03.02)

For each annotated atlas group, candidate genes have pooled mean CPM strictly greater than 10. Rank descending by log2(CPM+1) in target group minus maximum log2(CPM+1) across all other groups, save top 50 and use the exact first 25 IAF entries. This is target-versus-next-highest, not average-other or a fold-change cutoff. AC093772.1 is defined but unavailable in all three locked matrices, average the other 24 without replacement.

**Evidence:** Verified rule and saved definition. **Limit:** Atlas construction did not use trial outcomes. same-atlas characterization is not independent validation.

[07a_build_reference.py](../../scripts/07a_build_reference.py) (Lines 54–76). Supporting records: [build_signature_validation.py](../phase1_step2/build_signature_validation.py), [verified_signature_gene_lists.csv](../phase1_step2b/verified_signature_gene_lists.csv), [platform_coverage.csv](../phase1_step2/platform_coverage.csv).

### Historical dynamic S2 (M03.03)

Technical comparator uses first 25 measured genes from the ranked top-50 list and picks up SOX11 in place of unavailable AC093772.1. Historical divergence is documented and does not change fixed S2.

**Evidence:** Verified historical sensitivity. **Limit:** Use fixed S2 in final models.

[build_signature_validation.py](../phase1_step2/build_signature_validation.py) (score_matrix and platform coverage). Supporting records: [platform_coverage.csv](../phase1_step2/platform_coverage.csv).

### S3 construction (M03.04)

For each trial take measured candidates from the IAF top-50 atlas list, standardize within randomized baseline patients, then calculate Pearson item-rest correlation between each candidate and the mean of all other measured candidates. Retain genes with r ≥0.5 in each of UNIFI, PURSUIT and ACT1, 32 genes. No outcome labels used. Expression from the analyzed trial cohorts contributed.

**Evidence:** Verified implementation and membership. **Limit:** Do not call independently derived or independent replication.

[build_signature_validation.py](../phase1_step2/build_signature_validation.py) (Lines 750–768 and 873–888). Supporting records: [s3_item_rest_correlations.csv](../phase1_step2/s3_item_rest_correlations.csv), [verified_signature_gene_lists.csv](../phase1_step2b/verified_signature_gene_lists.csv).

### IL11, Arijs and Li (M03.05)

IL11 is a single-gene readout. Arijs-5 uses the top five known genes in combined-cohort response differential expression (Gut 2009, DOI 10.1136/gut.2009.178665, original PAM classifier). Li-5 uses five Figure 5F genes from the intersection of IL11-positive fibroblast DEGs, stromal M13 and bulk nonresponse genes (JCI Insight DOI 10.1172/jci.insight.198895). Arijs and Li selection used outcome information, current scores are equal-weight adaptations.

**Evidence:** Verified local source provenance. **Limit:** Original classifiers were not reproduced. cohort overlap limits external independence.

[literature_signature_inventory.csv](../phase1_step2b/literature_signature_inventory.csv) (IL11, Arijs-5, Li-5 source rows). Supporting records: [literature_signature_inventory.md](../phase1_step2b/literature_signature_inventory.md), [verified_signature_gene_lists.csv](../phase1_step2b/verified_signature_gene_lists.csv).

### Generic fibroblasts and Friedrich modules (M03.06)

Generic fibroblasts are the first 25 markers for the broad fibroblast group under the same atlas ranking, with no membership overlap with the six principal definitions. Friedrich M4 and M5 are published WGCNA memberships of 45 and 66 genes, recovered from MOESM3 module_gene_info. Source eigengenes were tested against response downstream, the project uses mean-z adaptations.

**Evidence:** Verified provenance and lists. **Limit:** Generic programme is not total fibroblast abundance. modules are mixed stromal/myeloid context.

[literature_signature_inventory.csv](../phase1_step2b/literature_signature_inventory.csv) (Fibroblast_identity_25, Friedrich_M4 and Friedrich_M5). Supporting records: [verified_signature_gene_lists.csv](../phase1_step2b/verified_signature_gene_lists.csv), [07a_build_reference.py](../../scripts/07a_build_reference.py).

### Thomas lists (M03.07)

From Baseline_UC in Thomas MOESM9 Supplementary Table 7, retain state-specific DE rows with absolute coefficient >0.25 and BH-adjusted p<0.05. Seven lists, 50 genes across states. Historical response-associated source selection, project scoring is unsigned and equal-weight.

**Evidence:** Verified local extraction rules. **Limit:** Contrast direction not verified. Do not describe as validated state-activity signatures.

[literature_signature_inventory.csv](../phase1_step2b/literature_signature_inventory.csv) (Thomas_UC source rows). Supporting records: [literature_signature_inventory.md](../phase1_step2b/literature_signature_inventory.md), [verified_signature_gene_lists.csv](../phase1_step2b/verified_signature_gene_lists.csv).

### Expanded definitions (M03.08)

Step 6A resolves verified gene lists and provenance, and Step 6B freezes 22 ordered definitions. T1/T2 provide full membership and binary coverage including historical sensitivities. The locally filtered Hallmark and curated cytokine/STAT programmes are project adaptations, not the untouched hallmark lists. Use the actual signed weights only for recorded signed historical measures, not for the 22 unsigned comparison programmes.

**Evidence:** Verified definitions and archive. **Limit:** Outcome contribution is recorded per definition. unresolved local provenance remains unresolved.

[build_step6a_inventory.py](../phase3_step6a/build_step6a_inventory.py) (Inventory construction, hallmark exclusions and aliases). Supporting records: [verified_gene_membership.csv](../phase3_step6a/verified_gene_membership.csv), [approved_signature_inventory.csv](../phase3_step6b/approved_signature_inventory.csv), [table_source_manifest.csv](../supplementary_tables_final/table_source_manifest.csv).

### Inflammation, epithelium and OSM (M03.09)

Historical 20-gene INFLAMMATION loses MMP1, MMP3, CHI3L1 to form INFL_NOFIB (17 defined, SAA1 missing in each trial, 16 measured). The six principal fibroblast sets share no genes with INFL_NOFIB. Epithelial differentiation is the fixed 10-gene v1 programme. OSM and OSMR are exact single genes, OSM_AXIS is OSM, OSMR, IL6, IL11, IL13RA2 and LIF. Its overlap with S2 is IL11 and IL13RA2.

**Evidence:** Verified definitions, counts and overlap. **Limit:** Whole-biopsy epithelial score is a composition-associated programme, not isolated epithelial differentiation or abundance.

[gene_sets.json](../../scripts/gene_sets.json) (INFLAMMATION, EPITHELIAL_DIFFERENTIATION, OSM_AXIS). Supporting records: [build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py), [platform_coverage.csv](../phase3_step6a/platform_coverage.csv), [shared_gene_sensitivity.csv](../phase3_step7a/shared_gene_sensitivity.csv).

## 4. Signature scoring and cellular characterization

### Baseline gene and programme scaling (M04.01)

Select randomized drug/placebo UC baseline samples before computing gene means and sample SDs (ddof 1), per gene, remove mean and divide by SD, with zero SD represented as missing. Ordinary programme score is the unweighted mean of measured usable gene z-scores, with no imputation or substitute genes, outcome models standardize that score a second time over the full eligible baseline cohort before endpoint exclusions. Correlation is invariant to positive affine final rescaling. Historical and longitudinal deviations are described separately.

**Evidence:** Verified common procedure. **Limit:** Do not imply pooling z-score references across platforms, visits, treatment arms or outcome groups.

[build_step5d.py](../phase2_step5d/build_step5d.py) (load_cohort, lines 117–145). Supporting records: [build_step4_unadjusted.py](../phase2_step4/build_step4_unadjusted.py), [platform_coverage.csv](../phase3_step6a/platform_coverage.csv).

### Overlap and reduced concordance (M04.02)

Shared count is size of intersection and Jaccard is intersection/union. Cohort Spearman is calculated on matched baseline score pairs. For reduced concordance remove shared membership from both definitions, keep cohort-specific gene z-scores, then recalculate mean-z scores. Do not compute a reduced correlation if either set has no measured unique component. Step 2C heatmap display clusters 1 − rho by average linkage in UNIFI, reusing that order across cohorts.

**Evidence:** Verified and audit-corrected. **Limit:** Exclude healthy controls from the reference even for shared-gene-removed scores. interpret correlations descriptively.

[build_signature_validation.py](../phase1_step2/build_signature_validation.py) (build_signature_tables and correlation_rows). Supporting records: [build_step2c_figure.py](../phase1_step2c/build_step2c_figure.py), [panelE_shared_gene_sensitivity.csv](../phase1_step2c/Figure2_source_tables/panelE_shared_gene_sensitivity.csv), [audit_resolution_report.md](../technical_audit/audit_resolution_report.md).

### Pooled atlas characterization (M04.03)

Convert each linked GSE214695 cell to CPM, pool sums across samples within each of 19 mapped groups and divide by the number of cells, sum exact duplicate symbols, keep symbols positive in any group. Apply log2(CPM+1) and gene-wise sample-SD z-scoring across the 19 group averages, then average the available signature gene z-scores. One pooled estimate per group, not a donor-level estimate.

**Evidence:** Verified implementation and rows. **Limit:** Cell counts are neither patient counts nor inference units. S2 and identity programme evaluated on their source atlas.

[07a_build_reference.py](../../scripts/07a_build_reference.py) (Lines 18–77). Supporting records: [build_signature_validation.py](../phase1_step2/build_signature_validation.py), [panelC_celltype_characterisation.csv](../phase1_step2c/Figure2_source_tables/panelC_celltype_characterisation.csv).

### Oxford eligible donor units (M04.04)

Author-labelled UC, inflamed colon or rectum, pretreatment, link author supplement, local metadata and H5AD on sample ID and donor/site/status. 39 biopsies, 21 donors, 108 linked UC biopsies in broader inventory. No exclusion for missing remission label in localization. Use original bucket for broad, final_analysis for fine fibroblast/perivascular, major for ligand/receptor.

**Evidence:** Verified implementation and rows. **Limit:** S10 includes pretreatment characterization only, not archived longitudinal fraction analyses.

[build_step11a2.py](../phase6_step11a/build_step11a2.py) (metadata, selected_obs, expression). Supporting records: [oxford_eligible_expression_samples.csv](../phase6_step11a/oxford_eligible_expression_samples.csv), [step11a2_checkpoint_report.md](../phase6_step11a/step11a2_checkpoint_report.md).

### Oxford normalization and reference (M04.05)

Validate CSR values as finite nonnegative integer UMI, map var symbols exactly, aggregate repeated eligible biopsies by donor and label, and compute log2(CPM+1) using the full library. Use 145 eligible broad donor units for per-gene mean and sample SD on the log scale, applying the identical reference to broad and fine states. Average genes with equal weights, 25 of 25 for each programme. Require ≥50 cells in broad/major units, ≥20 fine and ≥3 eligible donors for display. Medians and IQRs across donor units.

**Evidence:** Verified implementation and rows. **Limit:** Comparative mean gene-z score scales are programme-specific, not tissue cell fractions.

[build_step11a2.py](../phase6_step11a/build_step11a2.py) (higher_counts, aggregate, set_eligibility, expression, partition_summary). Supporting records: [gene_scoring_reference.csv](../phase6_step11a/gene_scoring_reference.csv), [donor_state_eligibility.csv](../phase6_step11a/donor_state_eligibility.csv), [statistical_methods.md](../phase6_step11a/statistical_methods.md).

### Oxford OSM and OSMR (M04.06)

Aggregate transcript numerators and full libraries by donor × major for log2(CPM+1), detection fraction is cells with at least one captured UMI divided by total cells in that donor-population, contribution divides the population count by the donor-wide gene count across major populations. Undefined contribution for zero donor total. 3,453 matched biopsy/state/major cache units reused with documented spot checks.

**Evidence:** Verified implementation and rows. **Limit:** OSMR major labels cover fibroblast populations. no finer-state OSMR export equivalent to the S2 final_analysis panel. RNA signal is not pathway activation.

[build_step11a2.py](../phase6_step11a/build_step11a2.py) (verify_and_reuse and expression). Supporting records: [oxford_osm_osmr_distribution.csv](../phase6_step11a/oxford_osm_osmr_distribution.csv), [taurus_archive_reuse_audit.csv](../phase6_step11a/taurus_archive_reuse_audit.csv).

## 5. Disease severity analyses

### Severity variables (M05.01)

Recorded total Mayo in UNIFI and PURSUIT, UNIFI log10(CRP), log10(calprotectin), numeric deposited epithelial and lamina propria neutrophil grades, revised inflammation, historical inflammation and epithelial differentiation molecular scores. ACT1 no recorded clinical, biochemical or histological severity measures. Use pretreatment randomized arms together and pairwise observed values.

**Evidence:** Verified implementation and rows. **Limit:** Lamina propria grading rubric unverified. not a validated histological activity index.

[build_step3_analysis.py](../phase1_step3/build_step3_analysis.py) (Severity labels, load_cohort and roster construction). Supporting records: [severity_metadata_inventory.csv](../phase1_step3/severity_metadata_inventory.csv), [severity_missingness.csv](../phase1_step3/severity_missingness.csv).

### Severity correlations and smoothers (M05.02)

SciPy spearmanr, pairwise complete numeric data, n≥4 and both nonconstant. 95% Bonett–Wright style Fisher-z: clip rho at ±0.999999999, SE(z)=sqrt((1+rho²/2)/(n−3)), tanh of atanh(rho) ± z95×SE. Nominal SciPy Spearman p, BH by cohort × measurement family, and separately by cohort × target score for reduced overlaps. Step 3 LOWESS uses statsmodels frac=0.6, return_sorted=True, other arguments left at defaults.

**Evidence:** Verified analytical code. **Limit:** Exact editorial S2 assembly script and frozen smoother coordinates unrecovered. Do not infer robust-iteration defaults as a version-verified execution fact.

[build_step3_analysis.py](../phase1_step3/build_step3_analysis.py) (rho_summary, BH blocks 501–506 and 591–596; LOWESS blocks 949–967 and 1246–1304). Supporting records: [signature_severity_correlations.csv](../phase1_step3/signature_severity_correlations.csv), [nonoverlap_severity_correlations.csv](../phase1_step3/nonoverlap_severity_correlations.csv).

### Nested severity models (M05.03)

OLS with intercept, continuous predictors z-scored on a common complete-case population and histology entered as indicators with lowest observed grade reference. S2, S1, Li-5 and generic comparator. UNIFI V0 intercept → Mayo → both histology grades → log biomarkers → revised inflammation → epithelial score. PURSUIT intercept → Mayo → inflammation → epithelium. ACT1 intercept → inflammation → epithelium. Least squares via np.linalg.lstsq(rcond=None), p=rank(X)−1, adjusted R²=1−(1−R²)(n−1)/(n−p−1).

**Evidence:** Verified implementation and estimates. **Limit:** Complete-case n=452/87/44. changes in adjusted R² are descriptive and not causal.

[build_step3_analysis.py](../phase1_step3/build_step3_analysis.py) (design_matrix, model_chain, adjusted_r2, nested loop). Supporting records: [severity_nested_models.csv](../phase1_step3/severity_nested_models.csv).

### Severity bootstrap and legacy sensitivity (M05.04)

800 patient-level replacement samples via numpy.default_rng(20261210), with same bootstrap indices across terms and scores within a cohort. Resample fixed complete-case design rows and outcomes, replicate adjusted R² and paired differences to prior model, 2.5/97.5% nanquantiles. Historical 20-gene overlap is assessed separately by removing shared genes from both scores before rank correlation.

**Evidence:** Verified implementation. **Limit:** Do not say the covariates were restandardized within every bootstrap sample. Distinct from Step 5D coefficient draws.

[build_step3_analysis.py](../phase1_step3/build_step3_analysis.py) (SEED/BOOTSTRAPS constants, lines 733–792 and shared-gene block). Supporting records: [nonoverlap_severity_correlations.csv](../phase1_step3/nonoverlap_severity_correlations.csv), [severity_nested_models.csv](../phase1_step3/severity_nested_models.csv).

## 6. Treatment outcome models

### Outcomes and model formula (M06.01)

Favourable target outcome y=1, active A=1 and placebo A=0. M0 linear predictor intercept + S + A + S×A. M1 adds Mayo, M2 Mayo×A, M3 revised molecular inflammation, M4 inflammation×A. No exposure covariate in these primary models. Single-arm Step 4 and Step 5A remission fits instead use an intercept and baseline-scaled S within each arm.

**Evidence:** Verified implementation. **Limit:** ACT1 lacks Mayo, contributes M0 only. Earlier legacy adjusted models are not these tiers.

[build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py) (fit, lines 77–100). Supporting records: [build_step4_unadjusted.py](../phase2_step4/build_step4_unadjusted.py), [build_step5a_interactions.py](../phase2_step5a/build_step5a_interactions.py), [M0_M4_complete_results.csv](../phase2_step5c/M0_M4_complete_results.csv).

### Model samples and scales (M06.02)

Final Step 5C uses same endpoint-and-Mayo complete cases at all five tiers: 542 healing, 550 remission, 87 PURSUIT. ACT1 M0 n=44 in Step 5A. All available Mayo values present in these baseline cohorts, so changes across tiers are not caused by changing n. Score and inflammation use full eligible baseline sample SD scale. Step 5B used raw Mayo, Step 5C standardized Mayo over baseline, equivalent reparameterization validated (max discrepancy ≤3.22e−15 for Step 5B vs Step 5C comparisons).

**Evidence:** Verified masks and audit. **Limit:** Step 5D methods prose says Mayo standardized within analytical combination. executable load_cohort uses baseline-wide moments.

[build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py) (load_cohort, pop_rows, model loop). Supporting records: [analytical_population.csv](../phase2_step5c/analytical_population.csv), [build_step5b_adjustment.py](../phase2_step5b/build_step5b_adjustment.py), [validation_summary.csv](../technical_audit/validation_summary.csv).

### Estimation and check scope (M06.03)

Ordinary ML statsmodels Logit, default Newton, maximum 200 iterations. Step 4/5A record convergence and separation/fit flags as implemented, final Step 5C suppresses fit warnings in its loop, saves convergence and catches errors. Independent audit verified converged 240-model Step 5C estimates, not evidence that a common dedicated separation screen ran in all early steps.

**Evidence:** Verified with stage-specific qualifications. **Limit:** Do not retroactively describe later rank/linear-programming checks as part of Step 5C fit loop.

[build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py) (fit lines 77–105). Supporting records: [build_step4_unadjusted.py](../phase2_step4/build_step4_unadjusted.py), [build_step5a_interactions.py](../phase2_step5a/build_step5a_interactions.py), [validation_summary.csv](../technical_audit/validation_summary.csv).

### Linear contrasts and uncertainty (M06.04)

Placebo log OR βS, active βS+βSA, interaction βSA (ratio of active to placebo ORs). Exponentiate log estimate and Wald limits, with active variance var(βS)+var(βSA)+2cov(βS,βSA). Step 4/5A arm models use intercept and score. Nominal two-sided normal Wald tests where archived, estimate and interval availability follows source fields.

**Evidence:** Verified implementation. **Limit:** Step 5C table reports interaction p/q, not arm-specific p/q for every adjusted tier.

[build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py) (fit coefficient and covariance output). Supporting records: [build_step5a_interactions.py](../phase2_step5a/build_step5a_interactions.py), [M0_M4_complete_results.csv](../phase2_step5c/M0_M4_complete_results.csv).

### Targeted 17/20-gene sensitivity (M06.05)

UNIFI healing/remission and S2/S1. A inflammation + arm + interaction, B adds Mayo and Mayo×arm, C fibroblast M2, D combines B plus fibroblast and fibroblast×arm. Corrected historical 20-gene score restricts expression to randomized baseline before gene z-scoring and final score rescaling. Keep separate from historical standalone Firth result.

**Evidence:** Verified audit correction. **Limit:** Earlier historical 20-gene output had healthy controls in reference. corrected A–D results are authoritative.

[build_supplementary.py](../phase2_step5c_supplementary/build_supplementary.py) (Lines 9–18 and A–D loop). Supporting records: [targeted_models_ABCD.csv](../phase2_step5c_supplementary/targeted_models_ABCD.csv), [audit_resolution_report.md](../technical_audit/audit_resolution_report.md).

## 7. Standardized outcome probabilities

### Prediction support and estimand (M07.01)

S2/S1/Li-5, M0/M2/M4 where available, ACT1 M0 only. Thirty fits. Per endpoint/signature/model, grid of 40 equally spaced values between analytical-population 5th and 95th percentiles plus observed 25th, 50th, 75th percentiles. Set score to grid value and arm to active or placebo for every patient, retain their observed Mayo/inflammation and update interactions. Average individual inverse logits, then active minus placebo for risk difference.

**Evidence:** Verified rebuild. **Limit:** Model-based marginal contrasts conditional on observed covariates. no causal subgroup effect or support beyond the recorded grid.

[build_step5d.py](../phase2_step5d/build_step5d.py) (design_matrix, standardized_probability, lines 369–413). Supporting records: [analytical_population.csv](../phase2_step5d/analytical_population.csv), [percentile_summary.csv](../phase2_step5d/percentile_summary.csv), [joint_covariate_support.csv](../phase2_step5d/joint_covariate_support.csv).

### Prediction uncertainty and checks (M07.02)

Draw 4,000 MVN coefficient vectors from estimated beta and covariance per fitted design using numpy.default_rng(20261210), same draws at every score and in both arms. Calculate pointwise 2.5/97.5 percentiles for both probabilities and for paired differences. Stored checks include 117 coefficient comparisons, 180 patient-loop checks and seven internal consistency checks.

**Evidence:** Verified implementation and outputs. **Limit:** No patient resampling, no simultaneous bands and no empirical covariate-distribution uncertainty. Earlier averaging on wrong scale is superseded.

[build_step5d.py](../phase2_step5d/build_step5d.py) (Constants 49–53, prediction loop 369–410 and validation blocks). Supporting records: [coefficient_concordance.csv](../phase2_step5d/coefficient_concordance.csv), [validation_checks.csv](../phase2_step5d/validation_checks.csv), [checkpoint_report.md](../phase2_step5d/checkpoint_report.md).

## 8. Comparative programmes and OSM

### Comparative programme models (M08.01)

Fixed biological order of 22 programmes, ML M0–M4 and same endpoint populations as Step 5D. ACT1 M0 only. INFL_NOFIB stops at M2 because the score would otherwise appear twice. 346 fits. Linear-programming separation screen, captured warnings and independent IRLS comparisons for coefficients and covariance.

**Evidence:** Verified implementation and output. **Limit:** Different multiplicity denominator from 16-signature main adjustment analysis.

[build_step6b.py](../phase3_step6b/build_step6b.py) (load_inventory, fit and calculate). Supporting records: [approved_signature_inventory.csv](../phase3_step6b/approved_signature_inventory.csv), [comparative_outcome_models.csv](../phase3_step6b/comparative_outcome_models.csv), [analytical_population.csv](../phase3_step6b/analytical_population.csv).

### OSM relationships (M08.02)

Use full randomized baseline cohorts of 550, 87 and 44 with verified gene-wise and final-score scaling. Recover Step 6A Spearman values. Shared-gene sensitivity removes IL11 and IL13RA2 from the composite and each IAF partner. OSM_AXIS then has four measured genes, S2 22, S1 eight and Li-5 three. Partial Spearman correlates residuals of the full-score ranks separately regressed on revised inflammation ranks, with intercept, by cohort.

**Evidence:** Verified distinct descriptive comparisons. **Limit:** No combined reduced-score partial correlation, interval, or biological-independence inference.

[build_step7a.py](../phase3_step7a/build_step7a.py) (load_scores, partial_rho and sensitivity loop). Supporting records: [existing_score_correlations.csv](../phase3_step7a/existing_score_correlations.csv), [shared_gene_sensitivity.csv](../phase3_step7a/shared_gene_sensitivity.csv), [inflammation_partial_correlations.csv](../phase3_step7a/inflammation_partial_correlations.csv).

### Joint models and matched references (M08.03)

J0 includes intercept, S2, one OSM measure, arm and both feature×arm terms. J2 adds Mayo and Mayo×arm. J4 additionally adds INFL_NOFIB and INFL_NOFIB×arm. No S2×OSM. Match M0/J0, M2/J2 and M4/J4 on endpoint, adjustment and population, copy 40 single-model references from Step 6B, fit 30 ordinary ML joint models. ACT1 J0 only.

**Evidence:** Verified matching and specification. **Limit:** No J1/J3. preserve both molecular terms and never compare non-corresponding tiers.

[build_step7b.py](../phase3_step7b/build_step7b.py) (reference_estimates, load_baselines, joint_design, calculate). Supporting records: [separate_model_reference.csv](../phase3_step7b/separate_model_reference.csv), [joint_vs_separate_estimates.csv](../phase3_step7b/joint_vs_separate_estimates.csv).

### Joint uncertainty and diagnostics (M08.04)

Contrast vectors yield placebo feature coefficient, active coefficient plus interaction, and interaction coefficient, apply full covariance and Wald 95% intervals. Record raw and standardized design condition numbers, VIF, within-arm score correlations, same-contrast coefficient correlations, information condition number, separation and convergence. Flags VIF≥5, standardized condition number≥15, absolute coefficient correlation≥0.8, imprecision includes CI upper/lower≥10 or joint/separate log-CI width≥1.5.

**Evidence:** Verified code and outputs. **Limit:** No automatic estimator substitution or mediation interpretation.

[build_step7b.py](../phase3_step7b/build_step7b.py) (design_diagnostics, fit_joint, contrast_vectors, estimate_rows). Supporting records: [statistical_methods.md](../phase3_step7b/statistical_methods.md), [joint_model_diagnostics.csv](../phase3_step7b/joint_model_diagnostics.csv).

## 9. Previous anti-TNF exposure

### Prior exposure and baseline summaries (M09.01)

UNIFI deposited Anti_TNF_history Y/N, 281 exposed and 269 unexposed across arms. Score baseline all UC before subgroup splitting. Group medians/IQR and exposed minus unexposed median difference for nine scores and Mayo, clinical availability includes CRP, calprotectin, duration and two neutrophil grades. No interval for median differences. PURSUIT/ACT1 no observed individual history, and protocol restriction is described separately.

**Evidence:** Verified implementation and rows. **Limit:** No documented individual failure, agent, timing or reason for prior treatment.

[build_step8a.py](../phase4_step8a/build_step8a.py) (Metadata and baseline summary generation). Supporting records: [metadata_inventory.csv](../phase4_step8a/metadata_inventory.csv), [baseline_metadata_availability.csv](../phase4_step8a/baseline_metadata_availability.csv), [baseline_median_differences.csv](../phase4_step8a/baseline_median_differences.csv).

### Stratified outcome estimands (M09.02)

UNIFI two deposited endpoints, exposed/unexposed M0 only, S2/OSM/OSMR/OSM_AXIS on full-cohort score scale. Ordinary ML, placebo reference, no three-way interaction. Within-arm score-boundary separation checks, independent verification, Wald OR and CI. Wilson intervals for observed proportions, Newcombe hybrid-score intervals for independent active–placebo risk differences. Flag arm with <10 events/non-events or CI upper/lower≥10.

**Evidence:** Verified final exposure analysis. **Limit:** Two exposed placebo remission events. No direct effect-modification test by exposure. older scripts/06_prior_tnf.py Firth/three-way results are historical.

[build_step8b.py](../phase4_step8b/build_step8b.py) (wilson, observed_outcomes, separation, fit_m0, associations). Supporting records: [stratified_m0_estimates.csv](../phase4_step8b/stratified_m0_estimates.csv), [model_diagnostics.csv](../phase4_step8b/model_diagnostics.csv), [checkpoint_report.md](../phase4_step8b/checkpoint_report.md).

## 10. Longitudinal analyses

### Sample pairing and visit coding (M10.01)

Step 9A matches locally verified patient IDs and sample IDs within each dataset. Step 9B maps the locked baseline sample per patient to one eligible follow-up ID and verifies visit, arm/dose and endpoint against the ledger. PURSUIT W0→W6 with wk6response, ACT1 W0→W8 and W0→W30 with corresponding visit-specific response. Pool ACT1 infliximab doses for summaries and retain original 5/10 mg/kg labels.

**Evidence:** Verified pairing and response coding. **Limit:** Individual rescue/crossover timing is not verified for all longitudinal samples.

[build_step9b.py](../phase4_step9b/build_step9b.py) (normalize_metadata and load_cohort). Supporting records: [paired_sample_inventory.csv](../phase4_step9a/paired_sample_inventory.csv), [paired_patient_changes.csv](../phase4_step9b/paired_patient_changes.csv).

### Frozen longitudinal normalization (M10.02)

Freeze gene means/sample SD and measured nonconstant membership over the entire eligible baseline reference, average gene z-scores, and freeze final mean and sample SD on those baseline values. Apply same transforms to follow-up, no standardization by visit, arm or response. Step 9B baseline references 87 PURSUIT and 44 ACT1, 9C freezes each treated cohort separately and uses eligible baseline probe choice for arrays.

**Evidence:** Verified code and references. **Limit:** Individual processing batches not deposited. compatibility checks do not exclude batch or sampling-segment effects.

[build_step9b.py](../phase4_step9b/build_step9b.py) (fit_reference and recreate_probe_map). Supporting records: [frozen_gene_reference.csv](../phase4_step9b/frozen_gene_reference.csv), [frozen_signature_reference.csv](../phase4_step9b/frozen_signature_reference.csv), [frozen_signature_reference.csv](../phase4_step9c/frozen_signature_reference.csv).

### Randomized paired populations (M10.03)

PURSUIT W6 n=65 (42 active/23 placebo), ACT1 W8 n=33 (25/8), W30 n=29 (19/10). ACT1 complete W0/W8/W30 n=22 (16/6), same patients for early, later and baseline-to-W30 summaries. Count once per patient within each population. UNIFI lacks locally released longitudinal expression in this workflow.

**Evidence:** Verified defined analytic sets. **Limit:** Do not use all available visit samples or mix visit-specific pairs with 22 complete patients.

[build_step9b.py](../phase4_step9b/build_step9b.py) (load_cohort, paired-change and complete-visit loops). Supporting records: [paired_change_summary.csv](../phase4_step9b/paired_change_summary.csv), [checkpoint_report.md](../phase4_step9b/checkpoint_report.md).

### Change, intervals and contrasts (M10.04)

Change = end score minus same patient's start score. Group mean and descriptive Student-t 95% limits use sample SD and n, singleton intervals unavailable. Endpoint response groups use the follow-up label within randomized arm. Twenty-four between-arm Welch contrasts = mean active change minus mean placebo change across 3 visit-specific populations × 8 scores, with Welch SE and Satterthwaite df, no p-values. Three-visit display may show visit means or baseline-relative changes according to asset.

**Evidence:** Verified separate estimands. **Limit:** Sparse placebo responder strata. available-pair contrasts do not account for longitudinal missingness. Figure 7D shows baseline-relative means without intervals. source visit-score panels show pointwise intervals.

[complete_step9b_deliverables.py](../phase4_step9b/complete_step9b_deliverables.py) (Reviewed summary and Welch interval blocks). Supporting records: [contrast_methods_and_figure_legends.md](../phase4_step9b/contrast_methods_and_figure_legends.md), [treatment_arm_change_contrasts.csv](../phase4_step9b/treatment_arm_change_contrasts.csv), [build_Figure_7.py](../figures/build_Figure_7.py).

### Treated-only pairs and visits (M10.05)

GSE16879 UC pairs by before/after title stem, 24 at W4–6, archived author response label. GSE73661 pairs by study individual number, 23 IFX W4–6 and VDZ W6 n=27, W12 n=13, W52 n=19. For GSE73661 classify favourable at biopsy visit by endoscopic Mayo≤1, not title response. 41 distinct VDZ paired patients, 18 appear at multiple visits, keep sequence codes including vdz_plac. GSE245890 pairs by P-number/W suffix, W24 with 12 analyzed pairs, 27 baseline reference profiles and no linked outcome strata.

**Evidence:** Verified implementation, counts and populations. **Limit:** Treated-only descriptive comparisons do not support therapy attribution. Leuven overlap unknown. Do not equate GSE73661 historical title-defined endpoints with visit-specific endoscopic outcomes.

[build_step9c.py](../phase4_step9c/build_step9c.py) (cohort_metadata, pair linkage and summary functions). Supporting records: [paired_change_summary.csv](../phase4_step9c/paired_change_summary.csv), [pair_dispositions.csv](../phase4_step9c/pair_dispositions.csv), [checkpoint_report.md](../phase4_step9c/checkpoint_report.md).

### Tofacitinib linkage sensitivity (M10.06)

GSE245890 ledger has 13 metadata pairs, P39 no W24 expression column, no imputation. Average the two P38-labelled W24 columns on normalized-count scale before log2(x+1). At closure omit P38 and use the exact same frozen reference for existing n=11 change summaries across all eight programmes.

**Evidence:** Verified executed main handling and archived sensitivity. **Limit:** P38 technical replicate identity not confirmed. numerical stability does not validate the linkage.

[build_step9c.py](../phase4_step9c/build_step9c.py) (Workbook reader and lines 150–182). Supporting records: [tofacitinib_p38_exclusion_sensitivity.csv](../phase4_step9c/tofacitinib_p38_exclusion_sensitivity.csv), [checkpoint_report.md](../phase4_step9c/checkpoint_report.md).

## 11. Historical and exploratory analyses

### Historical treated-only populations and endpoints (M11.01)

PROgECT GSE212849 n=84 (21 favourable) deposited W6 mucosal healing, Leuven UC GSE16879 n=24 (8) deposited infliximab response in before-IFX samples, GSE73661 VDZ n=41 (14) first nonmissing R/NR follow-up according to string-sorted visit labels. Ledger shows 17 W6, 13 W12 and 11 W52 labels. GSE73661 IFX n=23 (8) in raw archive but excluded from historical display because of unresolved Leuven overlap. GSE12251 excluded from independent assessment because of ACT1 overlap.

**Evidence:** Verified source rules and saved population. **Limit:** Older draft's week 6–12 shorthand is incomplete and string sorting is not chronological. No treatment-effect comparison.

[04_singlearm.py](../../scripts/04_singlearm.py) (Lines 14–36 and pooled result block). Supporting records: [singlearm_validation.csv](../../results/singlearm_validation.csv), [panel_C_patient_ledger.csv](../Figure6_source_package/historical_treated_only/panel_C_patient_ledger.csv).

### Historical treated-only models (M11.02)

Within each historical cohort, drop unknown response, standardize gene expression in the eligible fitted cohort, average available gene z-scores then standardize scores within that cohort. Firth logit of favourable response on intercept, predictor and historical 20-gene INFLAMMATION, omitting duplicate inflammation covariate for its own predictor. Custom adjusted-score routine uses pseudoinverse information, leverage correction H(0.5−p), up to 100 iterations and step tolerance 1e−8, final inverse information covariance, OR and exp(beta±1.96SE), two-sided normal Wald p. Original historical panel C combines two anti-TNF log ORs by inverse variance, the current manuscript retains cohort-specific estimates.

**Evidence:** Verified implementation and rows. **Limit:** Do not conflate old within-cohort Firth with M0 or make cross-drug mechanism comparisons. Original routine does not save a separate convergence flag.

[04_singlearm.py](../../scripts/04_singlearm.py) (Score and model loop). Supporting records: [03_models.py](../../scripts/03_models.py), [fig2_mechanism_scores.py](../../scripts/figures/fig2_mechanism_scores.py), [singlearm_validation.csv](../../results/singlearm_validation.csv).

### Individual gene universe and fits (M11.03)

Frozen union S1/S2/S3/Li-5/OSM/OSMR, 46 exact genes, 45 estimable in all cohorts. AC093772.1 absent, 16 model slots unestimated. Standardize each available variable gene on full baseline UC (ddof 1) before endpoint filtering. Apply M0–M4 and ACT1 M0 only, 720 converged fits and 736 model records, three contrasts each, yielding 2,208 contrast rows including unavailable estimates. Rank and linear-programming separation checks and independent IRLS verification.

**Evidence:** Verified implementation and complete scope. **Limit:** Exploratory characterisation, not genome-wide, no outcome-based selection of candidates.

[build_step10.py](../phase5_step10/build_step10.py) (freeze_gene_universe, score_inputs, diagnose_separation, fit, calculate). Supporting records: [gene_outcome_estimates.csv](../phase5_step10/gene_outcome_estimates.csv), [model_diagnostics.csv](../phase5_step10/model_diagnostics.csv), [checkpoint_report.md](../phase5_step10/checkpoint_report.md).

### Gene uncertainty and multiplicity (M11.04)

Wald arm and interaction contrasts with full covariance. BH across estimable nominal p-values separately for combination × model × contrast. Report availability and precision flags, not substituted estimators. Confirmed 96 OSM/OSMR contrasts against Step 6B including nominal interaction p-values.

**Evidence:** Verified code and output. **Limit:** No effect-modification inference from significance differences between within-arm slopes.

[build_step10.py](../phase5_step10/build_step10.py) (contrasts, calculate BH loop, verify_osm). Supporting records: [osm_osmr_step6b_concordance.csv](../phase5_step10/osm_osmr_step6b_concordance.csv), [gene_outcome_estimates.csv](../phase5_step10/gene_outcome_estimates.csv).

## 12. General statistical and computational information

### Ordinary ML significance families (M12.01)

Step 4 arm p-values BH by cohort×arm within its endpoint, Step 5A remission BH by arm and M0 interactions by cohort-endpoint across 16. Steps 5B/5C BH for interactions within cohort-endpoint×model across available signatures. Step 6B uses the same grouping across its 22 available definitions. Severity and individual-gene families above apply only to their own analyses. Nominal p below .05 and BH q below .05 are distinct descriptive reporting cutoffs where used. No universal cross-manuscript family.

**Evidence:** Verified stage-specific families. **Limit:** Some tables have no p/q. do not infer missing values or claim a single predeclared multiplicity family.

[build_step5a_interactions.py](../phase2_step5a/build_step5a_interactions.py) (Remission and M0 BH blocks). Supporting records: [build_step4_unadjusted.py](../phase2_step4/build_step4_unadjusted.py), [build_step5b_adjustment.py](../phase2_step5b/build_step5b_adjustment.py), [build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py), [build_step6b.py](../phase3_step6b/build_step6b.py).

### Recorded environment (M12.02)

Step 4/5A/5D run logs report Python 3.15.2 on macOS-14.3 arm64. NumPy 2.5.5, pandas 3.1.1, statsmodels 0.15.0 and Matplotlib 3.11.2 recorded in these logs, SciPy 1.18.1 in Steps 4/5A. Step 4B logs Python, NumPy, pandas and statsmodels versions. Step 3 notes project .venv and later scripts record tools as imports, do not assign those versions globally.

**Evidence:** Verified archived run logs. **Limit:** Unpinned requirements do not identify all execution environments or BLAS/library versions. Verify provenance of atypical version/date strings against the original environment if required.

[run_log.txt](../phase2_step4/run_log.txt) (Recorded packages and platform). Supporting records: [run_log.txt](../phase2_step4b/run_log.txt), [run_log.txt](../phase2_step5a/run_log.txt), [run_log.txt](../phase2_step5d/run_log.txt), [run_log.txt](../phase1_step3/run_log.txt), [requirements.txt](../../requirements.txt).

### Numerical audit and reproduction (M12.03)

Existing audit recorded 21 checks and 13 pytest regressions passed, score and endpoint reconciliation, independent IRLS and covariance comparison, exact population alignment and key artifact checks. Step 5D probability-loop verification, Step 6B/7B/10 independent fits, Step 8B verification, Step 9B baseline and Welch checks, Step 9C frozen-score reconstruction, and Step 11A.2 label/count checks are stage-specific. The current Methods audit consulted the recorded evidence without re-executing it.

**Evidence:** Verified archived evidence. **Limit:** Do not imply a fresh validation run was performed for this documentation audit.

[audit_resolution_report.md](../technical_audit/audit_resolution_report.md) (Tasks 1–4 and verified reports). Supporting records: [validation_summary.csv](../technical_audit/validation_summary.csv), [checkpoint_report.md](../phase3_step7b/checkpoint_report.md), [remaining_deliverables_run_log.txt](../phase4_step9b/remaining_deliverables_run_log.txt), [checkpoint_report.md](../phase4_step9c/checkpoint_report.md), [numerical_verification_report.md](../supplementary_tables_final/numerical_verification_report.md).

### Display-only random settings (M12.04)

Step 4 distribution-panel jitter uses numpy.default_rng(4), normal SD 0.055. Step 8A uses numpy.default_rng(20261211) for point jitter. These are display settings only, distinct from Step 3 patient resampling and Step 5D coefficient draws.

**Evidence:** Verified analytical display code. **Limit:** Exact editorial S4 assembly plot settings were not located.

[build_step4_unadjusted.py](../phase2_step4/build_step4_unadjusted.py) (Distribution plot block around line 365). Supporting records: [build_step8a.py](../phase4_step8a/build_step8a.py).

## 13. Ethics and data availability

### Data access and identity (M13.01)

Local analysis reads publicly deposited processed arrays, normalized count workbook and selected H5AD matrices. Dataset register provides GEO series/accession and local source routing. Registry identifiers document parent-trial context. Public sample accessions and coded subject IDs were used, no newly recruited participants or identifiable clinical linkage was documented in these scripts.

**Evidence:** Verified project source routing. **Limit:** Confirm redistribution permissions, exact release/download details and repository accession/code publishing policy before submission.

[final_cohort_eligibility.csv](../phase1_step2d/final_cohort_eligibility.csv) (Accession and source fields). Supporting records: [final_checkpoint_report.md](../phase1_step2d/final_checkpoint_report.md), [statistical_methods.md](../phase4_step9c/statistical_methods.md), [statistical_methods.md](../phase6_step11a/statistical_methods.md).

### Ethics evidence boundary (M13.02)

The archived Thomas paper documents Oxford IBD recruitment under 09/H1204/30 and 16/YH/0247, Yorkshire and The Humber–Sheffield REC (Patient cohorts and ethics and reporting summary), consent/welfare qualifications apply to follow-up sampling. The manuscript v2 claim that original studies obtained approvals and consent is a draft claim for the other datasets, not proof of a study-wide exemption.

**Evidence:** Oxford source verified; other ethics details pending. **Limit:** Verify consent, institutional obligations, de-identification wording and original study citations cohort by cohort. No exemption established.

[s41590-024-01994-8.pdf](../../../refs/s41590-024-01994-8.pdf) (PDF pp. 15 and 39; Patient cohorts and ethics / Ethics oversight). Supporting records: [manuscript_v2.md](../../manuscript/manuscript_v2.md), [Supplementary_figure_legends.md](../figures/Supplementary_figure_legends.md).

