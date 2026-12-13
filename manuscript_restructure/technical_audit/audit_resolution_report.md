# Technical Audit Resolution Report (Steps 1–5D)

Date: 2026-12-10  
Status: **All 21 audit checks Passed; 13/13 automated pytest regression tests Passed.** Stopped for manual review before Step 6.

## 1. Summary of Corrections

1. **Task 1 — Shared-gene correlation analysis (Steps 2, 2B, 2C)**:
   - Restricted `score_matrix()` in [build_signature_validation.py](../phase1_step2/build_signature_validation.py#L750-L754) to `expression.loc[:, baseline_ids]` (`drug` and `placebo` randomized baseline UC patients only: UNIFI $n=550$, PURSUIT $n=87$, ACT1 $n=44$), removing the 18 UNIFI and 21 PURSUIT healthy controls from `zscores` passed to `correlation_rows()`.
   - Regenerated Steps 2, 2B, and 2C (`Figure2.pdf/.svg`, `panelE_shared_gene_sensitivity.csv`).
   - **Verified unaffected outputs**: `Figure2` Panels A, B, C, and D (`panelA_signature_overview.csv`, `panelB_gene_overlap.csv`, `panelC_celltype_characterisation.csv`, `panelD_correlation_matrix_{UNIFI,PURSUIT,ACT1}.csv`, `panelD_signature_order.csv`), all signature gene lists/manifests/coverage/atlas tables in Step 2B, and all full-signature `spearman_rho` values (`0.0` difference across all 960 rows of `extended_score_correlations.csv`) remained numerically unchanged. Only the 20 UNIFI/PURSUIT rows for shared-gene-removed `spearman_unique_components` changed (ACT1 was unchanged).

2. **Task 2 — Historical 20-gene inflammation sensitivity analysis (Step 5C supplementary)**:
   - Restricted `expr` to `meta.index` in [build_supplementary.py](../phase2_step5c_supplementary/build_supplementary.py#L11-L18) before per-gene z-scoring and cohort-level standardization of `infl20`.
   - Regenerated `phase2_step5c_supplementary/score_correlations.csv` and `targeted_models_ABCD.csv`.
   - **Verified unaffected outputs**: All `infl17` rows in `targeted_models_ABCD.csv` and `score_correlations.csv` (`max diff = 0.00e+00`) and all primary Step 5C `M0–M4` results in `phase2_step5c/M0_M4_complete_results.csv` remained unchanged.

3. **Task 3 — Documentation**:
   - Corrected the Step 5C model count (`240 models`) in [analysis_report.md](../phase2_step5c/analysis_report.md) and the report string in [build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py#L166).
   - Updated [01_research_framework.md](../01_research_framework.md) to document Phase 2 ordinary maximum-likelihood logistic regression alongside the historical Firth-penalized analyses, and added technical notes on the ACT1 `log2(16)=4.0` intensity floor (27 zero-SD rows; 0 signature/comparator genes affected) and the equivalent Step 5B (`mayo`) vs Step 5C/5D (`mayo_std`) parameterizations (`max diff <= 3.22e-15`).
   - Updated rounded unique-component correlation ranges in `phase1_step2/signature_validation_report.md`, `phase1_step2b/literature_signature_inventory.md`, `phase1_step2c/{Figure2_legend.md,final_signature_hierarchy.md,checkpoint_report.md}`, and `03_research_progress.md`.

4. **Task 4 — Final validation**:
   - Converted the two `xfail` regression checks in [test_audit_suite.py](test_audit_suite.py#L273-L315) into strict passing regression tests.
   - Re-ran [run_technical_audit.py](run_technical_audit.py): **21/21 checks Passed** in [validation_summary.csv](validation_summary.csv).
   - Re-ran `pytest project1a/manuscript_restructure/technical_audit/test_audit_suite.py -v`: **13 passed in 2.11s**.

---

## 2. Numerical Results Reported

### Task 1 — Corrected Unique-Component Correlation Ranges & Largest Changes

**Corrected computable ranges across the 15 principal pairs (10 computable pairs per cohort):**

| Cohort | Baseline UC $n$ | Full-score $\rho$ range (unchanged) | Shared-gene-removed $\rho$ range (corrected) |
|---|---:|---|---|
| UNIFI | 550 | `0.8681` to `0.9861` | **`0.6863` to `0.9391`** (prior: `0.6791–0.9443`) |
| PURSUIT | 87 | `0.8947` to `0.9904` | **`0.8133` to `0.9335`** (prior: `0.6435–0.9551`) |
| ACT1 | 44 | `0.8114` to `0.9827` | **`0.7013` to `0.8967`** (unchanged) |

*(Note: across all 6 Step 2 signatures including pairs with `Fibroblast_identity_25` in `signature_validation_report.md` and `literature_signature_inventory.md`, full $\rho$ spans `0.858–0.986` in UNIFI and `0.828–0.990` in PURSUIT, and unique-component $\rho$ spans `0.686–0.939` in UNIFI and `0.813–0.934` in PURSUIT.)*

**Largest numerical changes in `panelE_shared_gene_sensitivity.csv`:**

| Cohort | Pair | Full $\rho$ | Old unique $\rho$ | Corrected unique $\rho$ | $\Delta$ |
|---|---|---:|---:|---:|---:|
| PURSUIT | `S3` vs `Li-5` | `0.9425` | `0.6435` | `0.8133` | `+0.1698` |
| PURSUIT | `S2` vs `Arijs-5` | `0.8947` | `0.8759` | `0.8200` | `-0.0559` |
| PURSUIT | `S3` vs `Arijs-5` | `0.9044` | `0.8909` | `0.8458` | `-0.0451` |
| PURSUIT | `S1` vs `Arijs-5` | `0.9499` | `0.9180` | `0.8818` | `-0.0362` |
| PURSUIT | `Arijs-5` vs `Li-5` | `0.9675` | `0.8727` | `0.8399` | `-0.0327` |
| UNIFI | `S3` vs `Li-5` | `0.9518` | `0.7721` | `0.7999` | `+0.0277` |

In UNIFI, `S2` with `S3` (18 shared genes removed) moves from `0.9861` (`0.99`) to `0.6863` (`0.69`; prior `0.6791`).

---

### Task 2 — Corrected Historical 20-Gene Inflammation (`infl20`) Estimates

**Corrected `score_correlations.csv` (`infl20` rows):**
- UNIFI: `S2` vs `infl20` $\rho = 0.6532$ (prior `0.6516`); `S1` vs `infl20` $\rho = 0.7133$ (prior `0.7114`).
- PURSUIT: `S2` vs `infl20` $\rho = 0.7521$ (prior `0.7871`); `S1` vs `infl20` $\rho = 0.7399$ (prior `0.7806`).
- All `infl17` correlations unchanged (`0.5186` and `0.5866` in UNIFI; `0.6497` and `0.6397` in PURSUIT).

**Corrected `targeted_models_ABCD.csv` (`infl20`) interaction odds ratios (95% CI) for both UNIFI endpoints:**

| Endpoint | Model | Fibroblast comparator | `infl20` interaction OR (95% CI) [old -> corrected] | Joint signature interaction OR (95% CI) |
|---|---|---|---|---|
| UNIFI mucosal healing ($n=542$) | A (standalone `infl20`) | — | `1.3490` -> **`1.3013`** (`0.8253–2.0521`) | — |
| UNIFI mucosal healing ($n=542$) | B (`infl20` + Mayo + Mayo:arm) | — | `1.4661` -> **`1.3990`** (`0.8647–2.2634`) | — |
| UNIFI mucosal healing ($n=542$) | D (joint `S2` + `infl20` + Mayo) | `S2` | `2.1294` -> **`1.9420`** (`1.0256–3.6772`) | `0.4908` (`0.1779–1.3537`) |
| UNIFI mucosal healing ($n=542$) | D (joint `S1` + `infl20` + Mayo) | `S1` | `2.2345` -> **`2.0261`** (`1.0254–4.0034`) | `0.5207` (`0.2081–1.3027`) |
| UNIFI clinical remission ($n=550$) | A (standalone `infl20`) | — | `0.9036` -> **`0.9149`** (`0.5377–1.5569`) | — |
| UNIFI clinical remission ($n=550$) | B (`infl20` + Mayo + Mayo:arm) | — | `0.8996` -> **`0.9110`** (`0.5034–1.6487`) | — |
| UNIFI clinical remission ($n=550$) | D (joint `S2` + `infl20` + Mayo) | `S2` | `0.9514` -> **`0.9569`** (`0.4083–2.2428`) | `0.8716` (`0.2284–3.3262`) |
| UNIFI clinical remission ($n=550$) | D (joint `S1` + `infl20` + Mayo) | `S1` | `1.1310` -> **`1.1137`** (`0.4847–2.5590`) | `0.6771` (`0.2431–1.8860`) |

---

## 3. Complete Inventory of Modified Files

- **Code fixes**:
  - `project1a/manuscript_restructure/phase1_step2/build_signature_validation.py`
  - `project1a/manuscript_restructure/phase2_step5c_supplementary/build_supplementary.py`
  - `project1a/manuscript_restructure/phase2_step5c/build_step5c_inflammation.py` (report string only; no model/CSV rerun)
- **Regenerated numerical tables & figures**:
  - `project1a/manuscript_restructure/phase1_step2/{overlap_and_score_concordance.csv,score_correlations_long.csv,run_log.txt,supplementary_signature_validation.pdf,supplementary_signature_validation.svg}` (and Step 2 CSVs)
  - `project1a/manuscript_restructure/phase1_step2b/{extended_score_correlations.csv,run_log.txt}` (and regenerated Step 2B tables verified identical on unaffected files)
  - `project1a/manuscript_restructure/phase1_step2c/{Figure2.pdf,Figure2.svg,Figure2_source_tables/panelE_shared_gene_sensitivity.csv}`
  - `project1a/manuscript_restructure/phase2_step5c_supplementary/{score_correlations.csv,targeted_models_ABCD.csv,gene_overlap.csv,historical_inflammation_interaction.csv}`
- **Documentation updates**:
  - `project1a/manuscript_restructure/phase2_step5c/analysis_report.md`
  - `project1a/manuscript_restructure/01_research_framework.md`
  - `project1a/manuscript_restructure/03_research_progress.md`
  - `project1a/manuscript_restructure/phase1_step2/signature_validation_report.md`
  - `project1a/manuscript_restructure/phase1_step2b/literature_signature_inventory.md`
  - `project1a/manuscript_restructure/phase1_step2c/{Figure2_legend.md,final_signature_hierarchy.md,checkpoint_report.md}`
- **Audit & validation suite**:
  - `project1a/manuscript_restructure/technical_audit/{test_audit_suite.py,validation_summary.csv,audit_resolution_report.md}`
