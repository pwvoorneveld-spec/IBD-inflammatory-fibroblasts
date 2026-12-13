# Phase 1, Step 2: inflammatory-fibroblast signature validation

Status: analyses and descriptive figure complete; awaiting manual review. No treatment-outcome models, longitudinal analyses, or new spatial analyses were run.

## 1. Historical provenance

### S1 construction and chronology

The earliest located exact 10-gene list is in `scripts/gene_sets.json`, under `INFLAMMATORY_FIBROBLAST`:

`IL11, IL13RA2, TNFRSF11B, PDPN, FAP, IL24, CXCL6, IL1R1, MMP3, TNFAIP6`

The file comment calls the mechanism sets "pre-specified", "literature-informed", and fixed on 2026-11-22; it also says overlaps between sets are intentional. It does not cite a paper or give a gene-by-gene inclusion rule. The simplest inference is that S1 was manually assembled as a project mechanism set, but no dated author note was found that proves how the list was chosen. The project literature review identifies Smillie et al. (2019) as the conceptual source for inflammation-associated fibroblasts, and later literature includes overlapping genes, but neither establishes provenance for the exact S1 list.

| Evidence | Local timestamp / documented content | What it supports and does not establish |
|---|---|---|
| `scripts/gene_sets.json` | 2026-11-22 18:18:43; exact list and "literature-informed" note | Earliest located exact list and stated fixed date; no per-gene source or selection rule |
| `scripts/03_models.py` | 2026-11-22 18:19:15 | The gene-set file timestamp precedes this script timestamp by about 32 seconds; timestamps alone do not prove when analysis or selection decisions occurred |
| `results/interaction_models_all.csv` | 2026-11-22 19:03:14 | Located outcome-model output later on the same day |
| `results/inflammatory_fibroblast_genes_unifi.csv` | 2026-11-22 20:05:18 | Located UNIFI gene-level outcome output later on the same day |
| `scripts/25_three_scores.py`; `results/three_scores_v1/note.md` | 2026-12-01 | First located explicit S1/S2/S3 comparison and designation: S1 primary; S2 and S3 concordance checks |
| `scripts/14_todo_checks.py`; `data/reference/iaf_core_markers.json` | 2026-11-22 20:50:36 and 20:50:35 | S3 was selected using baseline expression item-rest correlations; the selection rule does not use outcome labels, although this file postdates earlier outcome outputs |

These are local filesystem modification timestamps, not a version-control history. No usable project Git history, dated selection memo, or earlier archived instruction containing the exact list was available. The project files therefore support, but cannot conclusively prove, that S1 was fixed before the located outcome analyses. No evidence was found that a specific S1 gene was selected or excluded because of a treatment-outcome result; informal or undocumented influence cannot be ruled out.

The requested slide 31 does not exist in the original 16-slide presentation `presentations/IAF_JAK_status_2026-12.pptx`. Slide 31 of `presentations/IAF_JAK_status_2026-12_v2.pptx` is patient characteristics; the three-score concordance material is on slide 23. Thus there is no slide-31 correlation matrix/source table to recover. The later slide is presentation evidence, not the original source for the S1 construction.

### Original S1/S2/S3 labels

| Label | Original project designation | Construction |
|---|---|---|
| S1 | Primary in the 2026-12-01 three-score comparison; FDR was applied to S1 in that analysis | The 10-gene mechanism set in `scripts/gene_sets.json` |
| S2 | Concordance check in the three-score comparison | Inflammatory-fibroblast markers from external atlas GSE214695; the original scoring code took the first 25 markers available on the platform |
| S3 | Concordance check in the three-score comparison | 32-gene core selected by item-rest correlation among baseline trial expression data |

The exact S1 gene list predates the S1 label in the located records: before the three-score comparison it is named `INFLAMMATORY_FIBROBLAST`, not S1.

## 2. Signature definitions and sources

| Signature | Exact gene list | Construction and source | Did trial outcomes contribute to selection? |
|---|---|---|---|
| S1 | IL11; IL13RA2; TNFRSF11B; PDPN; FAP; IL24; CXCL6; IL1R1; MMP3; TNFAIP6 | Project's literature-informed mechanism set, fixed 2026-11-22; no paper or gene-level rationale is attached to the set | No outcome-based construction is documented; historical influence cannot be ruled out |
| S2 | MMP3; IL11; MMP1; MMP13; PTPRN; TNFRSF11B; WNT2; IL24; IL13RA2; FMO1; CXCL6; CHI3L1; THBS2; GAS1; COL10A1; SBSN; DAB1; STEAP1; FDCSP; ACKR4; AOX1; AC093772.1; CEMIP; COL7A1; CRABP2 | First 25 ranked inflammatory-fibroblast markers from the GSE214695 reference, whose markers are ranked by log fold-change over the next-highest cell group, among genes expressed above 10 CPM; Garrido-Trigo et al. (2023) | No trial outcomes; source is external single-cell atlas |
| S3 | MMP3; IL11; MMP1; MMP13; TNFRSF11B; WNT2; IL24; IL13RA2; CXCL6; CHI3L1; THBS2; GAS1; SBSN; DAB1; STEAP1; AOX1; CEMIP; COL7A1; COL8A1; POPDC3; WNT5A; CHI3L2; WISP1; SHC3; UCN2; MASP1; STEAP2; PTGES; TNC; COL12A1; TWIST1; CYP26B1 | GSE214695 inflammatory-fibroblast candidate markers with item-rest r >= 0.5 in baseline UC samples in each of UNIFI, PURSUIT, and ACT1; source code `scripts/14_todo_checks.py` | No outcome labels in the selection criterion; trial baseline expression did contribute |
| IL11 | IL11 | Single-gene marker; no multi-gene construction | Not a project-derived multigene selection; chosen as a literature marker |
| Arijs-5 | TNFRSF11B; STC1; PTGS2; IL13RA2; IL11 | Five-gene set attributed in project files to Arijs et al. (2009), based on infliximab non-responder-associated genes | Yes, the published source is outcome-associated |
| Li-5 | IL11; PI15; IL13RA2; TWIST1; TNFRSF11B | Five-gene anti-TNF response signature attributed to Li W et al., JCI Insight (2026), doi:10.1172/jci.insight.198895 | Yes, the published source is outcome-derived |

No source paper is traceable gene-by-gene for S1. The project literature files identify Smillie et al. (2019) as the conceptual source for the IAF idea and note that its description includes IL11, IL13RA2, and TNFRSF11B; this is retrospective biological context, not evidence that Smillie was the documented source for those S1 entries. Arijs et al. and Li W et al. are sources for the two published comparator sets, not evidence of S1's original construction.

The full machine-readable gene-by-signature membership matrix and ordered gene lists are in `gene_membership_matrix.csv` and `signature_gene_lists.csv`.

### Pairwise gene overlap

Jaccard is shared genes divided by the union of the two signatures. Full shared-gene lists are in `pairwise_gene_overlap.csv`.

| Signature pair | Shared genes | Jaccard |
|---|---:|---:|
| S1 / S2 | 6 | 0.207 |
| S1 / S3 | 6 | 0.167 |
| S1 / IL11 | 1 | 0.100 |
| S1 / Arijs-5 | 3 | 0.250 |
| S1 / Li-5 | 3 | 0.250 |
| S2 / S3 | 18 | 0.462 |
| S2 / IL11 | 1 | 0.040 |
| S2 / Arijs-5 | 3 | 0.111 |
| S2 / Li-5 | 3 | 0.111 |
| S3 / IL11 | 1 | 0.031 |
| S3 / Arijs-5 | 3 | 0.088 |
| S3 / Li-5 | 4 | 0.121 |
| IL11 / Arijs-5 | 1 | 0.200 |
| IL11 / Li-5 | 1 | 0.200 |
| Arijs-5 / Li-5 | 3 | 0.429 |

## 3. Technical validation

### Platform coverage and the 24/25 versus 25/25 discrepancy

| Platform | Cohorts represented | S1 | Fixed S2 | S3 | IL11 | Arijs-5 | Li-5 |
|---|---|---:|---:|---:|---:|---:|---:|
| GPL13158 | UNIFI, PURSUIT | 10/10 | 24/25 | 32/32 | 1/1 | 5/5 | 5/5 |
| GPL570 | ACT1, PROgECT, GSE16879 | 10/10 | 24/25 | 32/32 | 1/1 | 5/5 | 5/5 |
| GPL6244 | GSE73661 | 10/10 | 24/25 | 32/32 | 1/1 | 5/5 | 5/5 |

The missing fixed S2 marker is **AC093772.1** on all three platforms. It has no exact gene-symbol annotation and no ambiguous probe annotation in the inspected platform maps. The earlier 25/25 result used a different rule: select the first 25 available genes from the ranked top-50 atlas list, which substitutes **SOX11** for AC093772.1. The legacy score matches saved `data/cell_scores.csv`; the fixed 24-gene score is highly correlated but not identical. The discrepancy is therefore resolved as a definition difference, not a platform-specific mapping discrepancy. Keep the exact fixed 25-marker definition explicit and state that 24 markers contribute to the microarray score.

| Cohort | N | Fixed S2 vs saved legacy S2: Spearman rho | Maximum absolute score difference |
|---|---:|---:|---:|
| UNIFI | 550 | 0.9987 | 0.3851 |
| PURSUIT | 87 | 0.9990 | 0.1936 |
| ACT1 | 44 | 0.9982 | 0.1103 |

Source tables: `platform_coverage.csv`, `missing_gene_reasons.csv`, `probe_annotation_mapping.csv`, and `score_reproducibility.csv`.

### Probe mapping, preprocessing, and score calculation

- `scripts/01_load.py` maps platform probes to exact, unambiguous gene symbols; annotations containing multiple symbols (`///`) are excluded. Where a gene has multiple unambiguous probes, the probe with the highest mean expression is kept.
- When a series-matrix maximum exceeds 50, the loader floors expression values at 16 and applies log2; otherwise it retains the supplied series-matrix scale. No separate normalization was introduced for this validation; upstream GEO preprocessing is inherited.
- For each cohort, genes were standardized using the baseline UC samples: both randomized arms for RCTs, or baseline samples with response availability for single-arm cohorts. Outcome values were not used in score calculation or standardization.
- A signature score is the mean of available per-gene z-scores. Missing gene values are not imputed; the mean skips unavailable genes, and zero-variance genes yield missing z-scores. The saved run log specifies a final within-cohort unit-SD scaling for model-scale scores; this positive rescaling does not change rank correlations.
- The fixed S2 25-gene list therefore has 24 mapped genes on all three platforms. Other signature genes in the tested cohorts were all mapped.

Saved S1 scores and legacy S2 scores were reproduced: maximum absolute differences from the saved scores are 0 for S1 and at most 4.4e-16 for legacy S2 across the three RCTs. Reconstructing the S3 rule from baseline expression exactly recovered all 32 genes in `data/reference/iaf_core_markers.json`. See `score_reproducibility.csv` and `run_log.txt`.

## 4. Transcriptional concordance

Pairwise Spearman correlations were calculated separately within each cohort. No expression data were pooled across platforms.

| Cohort | Accession / platform | Baseline UC N | All pairwise signature-score rho | Rho after removing shared genes from both scores |
|---|---|---:|---:|---:|
| UNIFI | GSE206285 / GPL13158 | 550 | 0.858-0.986 | 0.686-0.939 |
| PURSUIT | GSE92415 / GPL13158 | 87 | 0.828-0.990 | 0.813-0.934 |
| ACT1 | GSE23597 / GPL570 | 44 | 0.811-0.983 | 0.701-0.897 |
| PROgECT | GSE212849 / GPL570 | 84 | 0.834-0.984 | 0.725-0.918 |
| Leuven infliximab UC | GSE16879 / GPL570 | 24 | 0.861-0.997 | 0.819-0.956 |
| Leuven vedolizumab | GSE73661 / GPL6244 | 41 | 0.844-0.981 | 0.766-0.954 |
| Leuven infliximab | GSE73661 / GPL6244 | 23 | 0.819-0.990 | 0.745-0.957 |

The non-overlapping gene components remain strongly correlated where both signatures have a non-empty component after removing shared genes. Shared genes alone therefore do not explain concordance; the remaining genes also track a common transcriptional axis. For comparisons where one signature is IL11 alone, its unique component after removing IL11 is empty, so a non-overlap correlation is undefined.

Source data: `score_correlations_long.csv`, `overlap_and_score_concordance.csv`, and `cohort_sample_sizes.csv`. Correlation heatmaps for UNIFI, PURSUIT, and ACT1 are in panels C of the supplementary figure.

## 5. Biological specificity

The external reference is GSE214695 (Garrido-Trigo et al., *Nature Communications*, 2023): 18 colon biopsy samples (6 healthy, 6 UC, 6 Crohn's disease), grouped into 19 annotated cell populations. The saved reference contains pooled mean CPM by cell group, not donor-by-cell-group summaries. The descriptive scores below are mean per-gene z-scores across cell-group mean expression; they are not tissue cell-abundance estimates.

| Signature | IAF | Other fibroblast | Other stroma | Myeloid mean | Lymphoid mean | Epithelial mean | Endothelium |
|---|---:|---:|---:|---:|---:|---:|---:|
| S1 | 3.004 | 1.005 | 0.660 | -0.035 | -0.424 | -0.426 | 0.307 |
| S2 | 3.645 | 0.728 | 0.363 | -0.241 | -0.379 | -0.247 | -0.072 |
| S3 | 3.364 | 0.955 | 0.781 | -0.280 | -0.377 | -0.297 | -0.080 |
| IL11 | 4.006 | 0.712 | -0.040 | -0.308 | -0.309 | -0.292 | -0.343 |
| Arijs-5 | 2.984 | 0.848 | 0.176 | -0.068 | -0.535 | -0.253 | 0.637 |
| Li-5 | 3.314 | 0.803 | 0.920 | -0.383 | -0.380 | -0.198 | 0.005 |

All six scores peak in the inflammatory-fibroblast group in this pooled reference. The table compares IAF with other fibroblasts, myofibroblast/pericyte other stroma, myeloid, lymphoid, epithelial, and endothelial populations. This supports preferential transcription in the annotated IAF population, but it does not establish that the signatures are exclusive to IAFs, distinguish stable identity from activation, or estimate IAF abundance in tissue. Pooled cell means do not support donor-level inference; donor-resolved pseudobulk or per-donor summaries would be needed to address between-donor variability.

By construction, S2 is the most directly anchored to atlas-defined IAF markers; S3 is an expression-coherence subset of those markers; S1 is a mechanism-based project set; Arijs-5 and Li-5 are published treatment-response-derived sets; and IL11 is a single-gene marker, not a cell-type signature. All show preferential IAF-group expression in this summary. The available pooled reference cannot determine whether any one is a stable IAF identity program versus an activation state, or whether shared inflammatory tissue activity contributes to the signal. Their high score correlations, including after removing shared genes, are consistent with related transcriptional activity rather than six distinct biological states.

Source tables: `signature_celltype_scores.csv`, `signature_celltype_summary.csv`, and `signature_gene_atlas_expression.csv`. The reference construction and group definitions are documented in `scripts/07a_build_reference.py` and `data/reference/sc_ref_groups.csv`.

## 6. Supplementary figure and source files

Created `supplementary_signature_validation.pdf` and `supplementary_signature_validation.svg` in this directory, plus the source tables listed above.

| Panel | Content |
|---|---|
| A | Gene composition and membership across S1, S2, S3, IL11, Arijs-5, and Li-5 |
| B | Pairwise shared-gene counts and Jaccard similarity |
| C | Cohort-specific Spearman correlation matrices for UNIFI, PURSUIT, and ACT1, with cohort N |
| D | Descriptive cell-group transcriptional enrichment in the external atlas |

Signature order is consistent in every panel. The PDF and SVG use vector paths and text with no embedded raster image objects. The figure contains no treatment-response associations.

## 7. Remaining concerns and recommendation

1. **S1 provenance is incomplete.** Preserve its original primary designation in the analysis history, but do not claim a per-gene published derivation or a fully verified prospective selection process.
2. **S2's exact definition must be locked for manuscript reporting.** Use the fixed top-25 atlas list and transparently report 24/25 mapped on microarray platforms; do not silently substitute SOX11.
3. **S3 is expression-derived from the same three RCTs.** Its rule is outcome-label-blind, but it is not an independent external validation set.
4. **The six definitions are highly correlated.** They should be treated as related measurements of an axis, not six independent replications. The remaining correlation after removing shared genes reinforces this point.
5. **Atlas specificity is descriptive and pooled.** No donor-level inference or tissue-abundance claim is justified from the available reference summary.
6. **The fixed S2 score has platform-dependent measurement limits.** AC093772.1 is not represented by the mapped probes; the legacy and fixed scores should not be described as the same score.

**Recommendation:** Use S2 as the leading biological definition for the restructured manuscript, with S1 retained as the historically designated primary score and an essential robustness comparison. S2 has the clearest external, outcome-independent construction and the strongest descriptive separation of the IAF group from other fibroblasts in the available atlas summary. This is a retrospective recommendation, not prospective prespecification; it must not be justified by treatment-outcome performance. The manuscript should preserve the original S1-primary analysis history and clearly state why the principal definition is being reframed.

## References identified in project files

- Arijs I, De Hertogh G, Lemaire K, et al. Mucosal gene expression of antimicrobial peptides in inflammatory bowel disease before and after first infliximab treatment. *PLoS One*. 2009;4:e7984.
- Garrido-Trigo A, Corraliza AM, Veny M, et al. Macrophage and neutrophil heterogeneity at single-cell spatial resolution in human inflammatory bowel disease. *Nat Commun*. 2023;14:4506.
- Li W, et al. IL11+ fibroblasts are implicated in non-response to anti-TNF-alpha via fibrosis in inflammatory bowel disease. *JCI Insight*. 2026;11(13):e198895. doi:10.1172/jci.insight.198895.
- Smillie CS, et al. Cellular and molecular remodeling of the human colon during ulcerative colitis. *Cell*. 2019;178:714-730.e22.
