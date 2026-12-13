# Step 6A molecular signature inventory and concordance

**Status.** Descriptive analysis complete and ready for manual scientific review. Steps 1–5D and the independent technical audit are scientifically approved and closed.

## Historical definitions recovered

The [inventory](molecular_signature_inventory.csv) records 99 entries. Exact gene lists were recovered and scored for 92. Seven entries remain documented with unavailable membership. Each scored entry has an exact name or historical alias, ordered genes, rationale, provenance, original scoring method, evidence of outcome contribution, and coverage in each trial. The [long-format membership table](verified_gene_membership.csv) records gene order and the weight sign used in Step 6A.

- The original 16 v1 mechanism sets come from `scripts/gene_sets.json`. All 16 were found in `results/interaction_models_all.csv` and reproduced against the saved patient scores from `scripts/02_scores.py`. S1 is the original `INFLAMMATORY_FIBROBLAST` set. The v1 file describes these definitions as literature-informed and fixed before outcome analysis. The local record does not establish the gene-level selection rule or independently establish outcome-blind construction. `scripts/04_singlearm.py` and `scripts/06_prior_tnf.py` reused the historical definitions.
- **OSM** is the ligand transcript, **OSMR** is the receptor transcript, and **OSM_AXIS** is the mean-z score for OSM, OSMR, IL6, IL11, IL13RA2 and LIF. The project benchmark documents the OSM ligand score and literature context. The historical JAK/STAT scripts document the OSMR transcript and related receptor signatures. TREM1 is also a historical single-gene comparator. This step scored these fixed comparators without screening individual genes.
- The atlas programme inventory includes the inflammatory monocyte/macrophage comparator in script 28 and other cell-type scores from script 07. Atlas scores represent bulk marker expression. Step 6A uses a fixed first-25 marker list for each cell type, consistent with the previously locked S2 and fibroblast identity definitions. Historical script 07 chose the first 25 **measured** markers and also saved a top-10 sensitivity version. The validation table gives the exact historical membership for both versions, plus the fixed-versus-measured-first differences.
- The benchmark includes the original Arijs-5, Li-5, IL11, IL13RA2 and etrolizumab comparators, along with two historical TOP3 panels with documented outcome-driven selection. Arijs-5 and Li-5 were selected with response data in their source studies, which include samples or accessions related to project cohorts. The mean-z scores in this inventory are project adaptations of the exact feature lists. Friedrich M4 and M5 use published WGCNA memberships with a project mean-z adaptation. The Thomas lists retain the Step 2B state-specific, response-associated DE definitions. Their source selection is recorded in the inventory.
- The JAK/STAT follow-up inventory recovers compact gp130, STAT3, STAT1/IFN, STAT4 and STAT5/6 programmes, historical Hallmark variants, and related TNF/NF-kB, AP-1 and other comparators. Five Hallmark GMT records were copied verbatim from the local project BMI source used by the historical JAK scripts. No release label was inferred. The source GMT SHA-256 is `ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772`. The inventory preserves the historical signed OSMR–IL11RA contrast. Oxford pathway memberships were recovered at the definition stage before historical pseudobulk availability filters, with the original method listed in the inventory.
- The Step 2B inventory identifies the Smillie bulk IAF signature and the Wang resistance and sensitivity lists as unrecovered. The benchmark flags the Telesco golimumab signature, Chen NMF endotypes, Argmann bMIS and Pavlidis IL-22 definitions as unavailable. These seven entries have no score or coverage estimate. The separately defined historical Oxford epithelial IL-22 sensitivity list is represented by its own name. Historical cohort-fitted PCs, cell fractions and the signed feature and individual-gene search models in `results/drug_specific_search_v1/fixed_signatures.csv` fall outside the fixed biological programme comparison. Their original model terms remain available in that file.

## Population and scoring

| Cohort | Accession | Platform | Drug | Placebo | Total |
|---|---|---|---:|---:|---:|
| UNIFI | GSE206285 | GPL13158 | 364 | 186 | 550 |
| PURSUIT | GSE92415 | GPL13158 | 59 | 28 | 87 |
| ACT1 | GSE23597 | GPL570 | 31 | 13 | 44 |

Within each cohort, the expression matrix was restricted to the locked baseline randomized UC biopsy IDs before any standardization. The reference population included both arms, including biopsies with missing clinical endpoints. Healthy controls were excluded. Each gene was centered and scaled using the sample SD. Scores average the available nonconstant gene z-scores and are then standardized across the same population. The signed receptor contrast retains its original direction. The final standardization leaves Spearman ranks unchanged.

[Platform coverage](platform_coverage.csv) distinguishes genes mapped in the processed expression matrix from nonconstant genes that contributed to the score. S2 uses 24 of 25 markers in all three trials. AC093772.1 is absent. Revised inflammation uses 16 of 17 genes in all three trials. SAA1 is absent. The generic fibroblast comparator uses 22, 22 and 23 of 25 genes in UNIFI, PURSUIT and ACT1, respectively. All scored programmes produced a finite score for every included biopsy. The lowest coverage was 7 of 25 genes for the ACT1 atlas plasma-cell score.

## Descriptive concordance

The [correlation table](signature_correlations.csv) contains the full cohort-specific 92 × 92 Spearman matrices and the shared plotting order. Average-linkage clustering used UNIFI distances of 1 − ρ and optimal leaf ordering. The same row and column order and colour range are used in each panel. The dendrogram represents UNIFI in every panel. The [overlap table](signature_gene_overlap.csv) records shared symbols, intersection size and Jaccard similarity for S2, S1, Li-5, generic fibroblast identity and revised 17-gene inflammation, both for the defined lists and for the genes actually scored in each trial.

The following comparisons illustrate interpretability and redundancy for Step 6B. All coefficients are descriptive.

| Comparison | UNIFI ρ | PURSUIT ρ | ACT1 ρ |
|---|---:|---:|---:|
| OSM and OSMR | 0.575 | 0.636 | 0.620 |
| OSM axis and OSM | 0.801 | 0.838 | 0.878 |
| OSM axis and OSMR | 0.800 | 0.878 | 0.829 |
| Original and revised molecular inflammation | 0.978 | 0.976 | 0.971 |
| v1 and atlas neutrophil scores | 0.895 | 0.953 | 0.967 |
| Friedrich M4 and M5 | 0.858 | 0.881 | 0.898 |
| v1 JAK_STAT and filtered Hallmark STAT3 | 0.759 | 0.664 | 0.626 |

The OSM axis shares **IL11 and IL13RA2** with S2, S1 and Li-5. The standalone OSM and OSMR transcripts share no genes with those three fibroblast signatures. Revised inflammation shares no genes with S2, S1 or Li-5. The two recovered filtered IL6/JAK/STAT3 Hallmark definitions have identical measured scores in these cohorts, as do the fixed generic fibroblast comparator and the historical FIB_BULK definition.

## Proposed Step 6B inventory for manual review

Keep S2 as the principal manuscript feature. Treat related definitions below as sensitivities or benchmarks within their respective families. The proposal uses biological relevance, source traceability, measured coverage and descriptive redundancy. Historical outcome estimates did not inform it.

| Role | Proposed entry | Basis |
|---|---|---|
| Principal fibroblast feature | **S2** | External atlas definition with 24/25 measured in each trial. |
| Fibroblast references | S1, Li-5, Fibroblast_identity_25 | Historical continuity, a response-derived published feature panel and a generic lineage comparator, respectively. Li-5 is a sensitivity with documented source overlap. |
| OSM family | OSM_AXIS, with OSM and OSMR as component sensitivities | All are fully measured. The composite has shared IAF genes, and the ligand and receptor provide separately interpretable measures. |
| Innate and cellular comparators | TREM1, IL1_AXIS, NEUTROPHIL, INFLAMMATORY_MONOCYTE_MACROPHAGE | Myeloid activation, cytokine signalling and two cell-associated definitions. The first three have full coverage. The atlas monocyte/macrophage score has 22/25 measured. The v1 neutrophil set provides complete coverage and avoids repeating the closely correlated atlas set. |
| Cytokine and signalling comparators | TNF_RESPONSE, IL23_TH17, H_STAT3_noIFN, STAT1_CUR | Four distinct, fully measured programmes with traceable definitions. Keep broad v1 JAK_STAT as a sensitivity for historical continuity. One filtered IL6/JAK/STAT3 Hallmark version suffices. |
| Mucosal state references | EPITHELIAL_DIFFERENTIATION, INFL_NOFIB | Epithelial state and broad inflammation with 10/10 and 16/17 measured, respectively. Keep the 20-gene inflammation score in historical sensitivity records. |
| Optional published mixed programme | Friedrich_M4 | Exact published membership and 41/45, 41/45 and 40/45 measured. Carry at most one Friedrich module in a compact comparison because the two are closely correlated. |

Archive the outcome-optimized TOP3 panels, the published response-selected state lists and the closely related atlas and signalling variants in the descriptive inventory. Arijs-5 remains a historical reference with ACT1 source overlap. The etrolizumab pair belongs with its drug-specific benchmark. Review the compact inventory and any optional sensitivities before authorizing Step 6B.

## Verification and figure files

[Score concordance](signature_score_concordance.csv) records 765 matched comparisons at absolute tolerance 1e-10. The largest observed difference was 1.58e-15. References include the saved v1 scores, the original atlas top-25 and top-10 scores, Step 2B rank correlations, Step 3 full-score correlations and saved unadjusted Pearson correlations from the historical JAK work. Fifty fixed-versus-measured-first atlas comparisons have different gene membership and are marked separately. The Step 6A S2 score agrees with the locked fixed-marker results. Its comparison with the older replacement-marker score is definition-dependent.

The [combined review SVG](Figure_molecular_concordance.svg) and [combined PDF](Figure_molecular_concordance.pdf) show all three cohorts. Each cohort also has a separately editable SVG and vector PDF named `molecular_signature_concordance_<cohort>`. Text is retained as text, heatmap cells and dendrograms are vectors, and panel letters are reserved for Illustrator. Each panel draws its values from the corresponding cohort rows in `signature_correlations.csv`.

The reproducible script reads historical files without executing historical analyses. See [run log](run_log.txt) for the automated test and figure checks. No outcome models, new signatures, hypothesis tests or biological conclusions were produced.
