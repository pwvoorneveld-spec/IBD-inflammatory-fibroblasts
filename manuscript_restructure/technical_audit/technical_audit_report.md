# Independent Technical Audit Report (Steps 1–5D)

Date: 2026-12-10  
Scope: Read-only numerical and methodological audit of `project1a/manuscript_restructure/` (Steps 1 through 5D). No upstream script, dataset, result, or figure was modified, and Step 6 was not started.

## Executive Summary

Across the core primary analysis pipeline (**Steps 1, 2D, 3, 4, 4B, 5A, 5B, 5C `M0–M4`, and 5D**), data integrity, cohort independence, signature construction, regression formulas, Wald confidence intervals, interaction variance calculations, Benjamini-Hochberg (BH) adjustment families, and marginal standardization all **pass** independent verification (relative error $\le 3.84 \times 10^{-10}$ for regression ORs/CIs via an independent Newton-Raphson IRLS solver, $\le 1.11 \times 10^{-16}$ for manual BH $q$-values, and $5.55 \times 10^{-17}$ for Step 5D marginal standardization).

However, the audit identified **two Critical (localized) numerical defects** caused by failing to exclude healthy control samples during intermediate z-scoring—one in **Step 2/2B/2C shared-gene-removed `spearman_unique_components`** and one in **Step 5C supplementary `infl20` sensitivity models and correlations**—plus **four Minor documentation/traceability items**. Neither Critical defect affects the primary `M0–M4` (`infl17`) or Step 5D results, but both should be corrected before those secondary tables/panels are carried into manuscript figures or supplements.

| Severity | Count | Summary |
|---|---:|---|
| **Critical** | 2 | (1) Step 2 `build_signature_validation.py` passes healthy controls inside `zscores` to `correlation_rows()`, contaminating `spearman_unique_components` in UNIFI/PURSUIT and propagating into Step 2B and Step 2C Figure 2 Panel E. (2) Step 5C supplementary `build_supplementary.py` omits `expr.loc[:, meta.index]` when computing `infl20`, contaminating `infl20` standardization with healthy controls and invalidating `infl20` ORs in `targeted_models_ABCD.csv` and `score_correlations.csv`. |
| **Major** | 0 | None found. |
| **Minor** | 4 | (1) `phase2_step5c/analysis_report.md` placeholder says `"160-ish models"` instead of `240`. (2) `01_research_framework.md` proposed Firth logistic regression whereas Phase 2 adopted ordinary ML (documented in Step 4/4B/5A). (3) `01_load.py` intensity floor (`log2(16)=4.0`) creates 27 zero-SD rows in ACT1 (0 signature/comparator genes affected). (4) Step 5B uses raw Mayo while Step 5C/5D use standardized Mayo (mathematically invariant for all signature/interaction ORs and CIs). |
| **Passed** | 18 | Priority 1 (all 8 checks), Priority 2 (both checks), Priority 3 core Steps 2 (full $\rho$), 3, 4, 5A, 5B, 5C (`M0–M4` & `infl17` supp), and Priority 4 (Step 5D). |

Detailed per-check metrics are saved in [validation_summary.csv](validation_summary.csv).

---

## Findings Requiring Action (Critical & Minor)

### Critical 1 — Healthy-control leak in Step 2/2B/2C `spearman_unique_components` (UNIFI & PURSUIT)

- **Exact files & code locations**:
  - [build_signature_validation.py](../phase1_step2/build_signature_validation.py#L750-L774) (`main`, passing `expression.loc[:, all_ids]` to `score_matrix` and unsubsetted `zscores` to `correlation_rows`) and [build_signature_validation.py](../phase1_step2/build_signature_validation.py#L376-L386) (`correlation_rows`, scoring `left_unique` and `right_unique` across all columns of `zscores`).
  - Propagated by [build_step2b_inventory.py](../phase1_step2b/build_step2b_inventory.py#L577-L625) (`reuse_step2_correlations`) into `phase1_step2b/extended_score_correlations.csv`, and read by [build_step2c_figure.py](../phase1_step2c/build_step2c_figure.py#L197-L213) into `Figure2_source_tables/panelE_shared_gene_sensitivity.csv` and `Figure2.pdf/.svg`.
- **Cause**: `all_ids` includes 18 healthy controls in UNIFI (568 vs 550 randomized) and 21 healthy controls in PURSUIT (108 vs 87 randomized). Full signature scores (`spearman_rho`) were correctly restricted to `baseline_ids` (`rct_score_tables[trial] = raw_scores.loc[baseline_ids, signature_order]`), so `spearman_rho` is exact (`0.000e+00` diff). However, `correlation_rows()` computed `left_unique_score` and `right_unique_score` over all columns of `zscores` (568 in UNIFI, 108 in PURSUIT) while reporting `n_pairwise` (and later `n_complete_unique_scores` in Step 2B) as `550` and `87`. Step 2B initially computed clean randomized-only unique correlations (`550` and `87`), then overwrote the 15 pairs among `{S1, S2, S3, IL11, Arijs-5, Li-5}` with the contaminated Step 2 values.
- **Consequence**: Invalidates the exact numerical `spearman_unique_components` / `spearman_rho_unique_components` values in UNIFI and PURSUIT across Step 2, Step 2B, and Step 2C Figure 2 Panel E (ACT1, which has no healthy controls, matches to `0.00e+00`, and all non-Step-2 pairs in Step 2B are unaffected):
  - PURSUIT `S1` vs `S2`: reported `0.937218`, true randomized-only `0.913848` (error `+0.023370`).
  - PURSUIT `S2` vs `Li-5`: reported `0.896787`, true randomized-only `0.872749` (error `+0.024038`).
  - PURSUIT `S2` vs `S3`: reported `0.854573`, true randomized-only `0.832307` (error `+0.022266`).
  - UNIFI `S1` vs `S2`: reported `0.910823`, true randomized-only `0.907191` (error `+0.003632`).
  - UNIFI `S2` vs `S3`: reported `0.679072`, true randomized-only `0.686262` (error `-0.007190`).
- **Recommended correction**: In `build_signature_validation.py` line 773, pass `zscores.loc[:, baseline_ids]` instead of `zscores` to `correlation_rows()`, and re-run Steps 2, 2B, and 2C (or remove the Step 2 overwrite in `build_step2b_inventory.py` lines 577–625 and regenerate Step 2C Panel E / Figure 2).

### Critical 2 — Healthy-control leak in Step 5C supplementary `infl20` score

- **Exact file & code location**:
  - [build_supplementary.py](../phase2_step5c_supplementary/build_supplementary.py#L11-L18).
- **Cause**: When constructing the historical 20-gene inflammation score (`infl20`), the script reads `expr = pd.read_csv(ROOT/f"data/{trial}_expr.csv.gz", index_col=0)` without restricting columns to `meta.index` (unlike `build_step5c_inflammation.py` line 43 and `build_step3_analysis.py` line 157). Consequently, per-gene z-scoring and the cohort-level `(raw - raw.mean()) / raw.std(ddof=1)` standardization include the 18 UNIFI healthy controls (568 total) and 21 PURSUIT healthy controls (108 total), after which line 18 writes `# already standardized`.
- **Consequence**: Among the randomized UC patients, `infl20` has `mean = 0.0887, sd = 0.8775` in UNIFI and `mean = 0.4048, sd = 0.5839` in PURSUIT instead of `(0, 1)`. This invalidates every `infl20` model estimate in `phase2_step5c_supplementary/targeted_models_ABCD.csv` and every `infl20` correlation in `phase2_step5c_supplementary/score_correlations.csv`:
  - `UNIFI_mucosal_healing` `infl20` Model A: `infl_or_placebo` = `0.495812` vs true `0.539846`; `infl_or_drug` = `0.668863` vs true `0.702527`; `infl_interaction_or` = `1.349024` vs true `1.301347`.
  - `UNIFI_mucosal_healing` `S2 + infl20` Model D: `infl_or_drug` = `1.538499` vs true `1.459397`; `infl_or_placebo` = `0.722507` vs true `0.751493`; `sig_or_placebo` shifts slightly (`0.525476` vs `0.526190`).
  - `score_correlations.csv`: PURSUIT `S2` vs `infl20` Spearman $\rho = 0.787107$ vs true `0.752078` (`+0.035030`); PURSUIT `S1` vs `infl20` $\rho = 0.780582$ vs true `0.739921` (`+0.040661`).
  - Note: All `infl17` rows in `targeted_models_ABCD.csv` and `score_correlations.csv`, and all primary Step 5C `M0–M4` results (`phase2_step5c/M0_M4_complete_results.csv`), are completely unaffected (`max diff = 4.44e-16`).
- **Recommended correction**: Add `expr = expr.loc[:, meta.index]` immediately after loading `expr` in `build_supplementary.py` line 13 and regenerate `phase2_step5c_supplementary/`.

### Minor Findings (Documentation & Traceability)

1. **Step 5C auto-generated report placeholder**: [build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py#L164-L166) writes `"160-ish models; all converged."` to [analysis_report.md](../phase2_step5c/analysis_report.md#L1-L2) and minimal 2-line placeholders to `statistical_methods.md` and `figure_legends.md`, whereas `M0_M4_complete_results.csv` and `checkpoint_report.md` contain **240** models (`3 combinations x 16 signatures x 5 models`). *Recommended correction*: Update those three markdown files in `phase2_step5c/` to reflect the exact 240-model design and full methods/legends.
2. **Estimator transition (Firth vs ordinary ML)**: [01_research_framework.md](../01_research_framework.md#L28) initially proposed Firth-penalized logistic regression, while Phase 2 (Steps 4, 5A, 5B, 5C, 5D) uses ordinary ML (`statsmodels.api.Logit`), verified to converge without separation across all models and reconciled against historical Firth in Step 4B and Step 5A (`historical_M0_comparison.csv`). *Recommended correction*: Add a short note in `01_research_framework.md` recording the Phase 2 decision to use ordinary ML.
3. **ACT1 `01_load.py` intensity floor & zero-SD genes**: [01_load.py](../../scripts/01_load.py#L42) clips non-log intensities at 16 (`log2(16) = 4.0`), yielding 27 zero-SD rows among the 20,848 genes in `ACT1_expr.csv.gz`. Verified that **zero** genes in any of the 16 signatures, `INFLAMMATION_20`, `INFL_NOFIB_17`, or `EPITHELIAL_DIFFERENTIATION_10` have zero SD in UNIFI, PURSUIT, or ACT1.
4. **Mayo covariate scale in Step 5B vs Step 5C**: [build_step5b_adjustment.py](../phase2_step5b/build_step5b_adjustment.py#L118) uses unstandardized `mayo` whereas [build_step5c_inflammation.py](../phase2_step5c/build_step5c_inflammation.py#L57) uses `mayo_std`. Verified mathematically and numerically across all 144 matched `M0/M1/M2` rows that all signature/arm-interaction ORs, CIs, $p$-values, and BH $q$-values are invariant (`max diff <= 3.22e-15`).

---

## Priority-by-Priority Verification Details

### Priority 1 — Data Integrity (8/8 Checks Passed)

Independent parsing of raw GEO series matrices (`GSE206285`, `GSE92415`, `GSE23597`) and `GSE206285_additional_sample_metadata.tsv.gz` verified:
- **Expression–metadata alignment**: Exact column-order match (`list(samples.index) == expr_cols`), 0 `NaN` expression values across all three matrices (`UNIFI` $21{,}117 \times 568$, `PURSUIT` $21{,}117 \times 108$, `ACT1` $20{,}848 \times 44$).
- **Baseline patient selection & deduplication**:
  - `UNIFI` (`GSE206285`): 550 randomized UC baseline patients (364 ustekinumab, 186 placebo) + 18 healthy controls excluded from randomized analyses; 550 unique donor IDs.
  - `PURSUIT` (`GSE92415`): 87 `Week 0` randomized UC patients (59 golimumab, 28 placebo) + 21 healthy controls excluded from randomized analyses; 87 unique subjects.
  - `ACT1` (`GSE23597`): 44 `W0` randomized UC patients (31 infliximab, 13 placebo); raw `W0` has 45 rows because `P13` has two identical-metadata technical replicates (`GSM578740`, `GSM578741`, both `5mg/kg`, `Yes`/`Yes`), deduplicated cleanly (`keep="first"`).
- **Outcome coding, missingness & analytical populations**: Exact match across raw GEO, `data/*_samples.csv`, Step 2D, Step 4 (`analytical_population.csv`), Step 5C (`analytical_population.csv`), and Step 5D (`analytical_population.csv`):
  - `UNIFI` week-8 mucosal healing (`outcome`): 358 observed / 56 events / 6 missing (drug); 184 observed / 27 events / 2 missing (placebo) -> $N = 542$, 83 events.
  - `UNIFI` week-8 clinical remission (`outcome2`): 364 observed / 49 events / 0 missing (drug); 186 observed / 14 events / 0 missing (placebo) -> $N = 550$, 63 events.
  - `PURSUIT` week-6 clinical response (`outcome`): 59 observed / 32 events (drug); 28 observed / 11 events (placebo) -> $N = 87$, 43 events.
  - `ACT1` week-8 clinical response (`outcome`): 31 observed / 24 events (drug); 13 observed / 5 events (placebo) -> $N = 44$, 29 events.
  - Baseline `mayo` is complete ($550/550$ in UNIFI, $87/87$ in PURSUIT) and absent in ACT1.
- **Cohort independence**: 0 shared GSMs and 0 shared patient IDs across UNIFI (`NCT02407236`), PURSUIT (`NCT00487539`), and ACT1 (`NCT00036439`). Reused Step 2B's [cohort_overlap_audit.csv](../phase1_step2b/cohort_overlap_audit.csv) confirming overlaps are confined to treated-only cohorts (`GSE12251` shares 22 P-number IDs with `ACT1`; `GSE14580` shares 24 GSMs with `GSE16879`).

### Priority 2 — Signature Construction (2/2 Core Checks Passed)

- **Exact gene membership**: `S1` (10 genes from `gene_sets.json`), `S2` (first 25 markers of `sc_ref_markers.json["Inflammatory fibroblast"]`), `S3` (32 genes from `iaf_core_markers.json`), `Li-5` (5 genes), and `Arijs-5` (5 genes) match `phase1_step2b/verified_signature_gene_lists.csv` identically.
- **Platform coverage**: Across `UNIFI`, `PURSUIT`, and `ACT1`, `S2` maps `24/25` (`AC093772.1` absent on GPL13158/GPL570), `S1` maps `10/10`, `Li-5` maps `5/5`, `INFL_NOFIB_17` maps `16/17` (`SAA1` absent), and `INFLAMMATION_20` maps `19/20` (`SAA1` absent).
- **20-gene vs 17-gene inflammation definitions**: `INFL_NOFIB_17` removes `CHI3L1`, `MMP1`, and `MMP3` from `INFLAMMATION_20`. Verified `0` gene overlap between `INFL_NOFIB_17` and `S2`, `S1`, or `Li-5` (whereas `INFLAMMATION_20` shares `CHI3L1, MMP1, MMP3` with `S2` and `MMP3` with `S1`).
- **Standardization consistency**: Steps 3, 4, 5A, 5B, 5C, and 5D all standardize per-gene (`ddof=1`) across randomized baseline patients (`drug` + `placebo`) only, compute the unweighted mean $z$-score over present genes, and (in Steps 4–5D) standardize the signature score to cohort-wide mean `0` and SD `1` before splitting arms or restricting to non-missing outcomes. (See Critical 1 and Critical 2 above for the two localized exceptions in Step 2/2B/2C `spearman_unique_components` and Step 5C supplementary `infl20`.)

### Priority 3 — Statistical Implementation

Independent verification used a self-contained Newton-Raphson IRLS logistic solver (no `statsmodels` import), manual Benjamini-Hochberg step-up calculation, and direct Spearman / Bonett-Wright / OLS calculations:
- **Step 2 (`overlap_and_score_concordance.csv`)**: Full-signature `spearman_rho` passes (`max diff = 0.000e+00`); `spearman_unique_components` flagged **Critical** in UNIFI/PURSUIT (passes in ACT1, `0.00e+00`).
- **Step 3 (`signature_severity_correlations.csv`, `nonoverlap_severity_correlations.csv`, `severity_nested_models.csv`)**: **Passed**. Spearman $\rho$, Bonett-Wright CIs, and $p$-values match to `0.00e+00`; BH $q$-values within `(cohort, test_family)` match to `1.11e-16`; UNIFI `S2` vs `INFLAMMATION_20` nonoverlap (`CHI3L1;MMP1;MMP3` removed) matches to `0.00e+00`; UNIFI `S2` `V5` complete-case ($n = 452$) adjusted $R^2 = 0.51393740$ matches `statsmodels` OLS to `2.22e-16`.
- **Step 4 (`unadjusted_arm_associations.csv`)**: **Passed**. 96/96 converged, 0 instability flags; S2, S1, Li-5 ORs/Wald CIs match independent IRLS (`max rel diff = 2.92e-10`); all 96 BH $q$-values within `(cohort, arm)` match to `1.11e-16`.
- **Step 5A (`M0_interaction_results.csv`, `UNIFI_clinical_remission_unadjusted.csv`)**: **Passed**. 64/64 M0 models and 32/32 remission models converged; S2, S1, Li-5 drug/placebo/interaction ORs, SEs ($\sqrt{\mathrm{Var}(\hat\beta_1)+\mathrm{Var}(\hat\beta_3)+2\mathrm{Cov}(\hat\beta_1,\hat\beta_3)}$), and Wald CIs match independent IRLS (`max rel diff = 3.84e-10`); within-combination BH $q$-values match to `1.11e-16`; M0-vs-Step-4 concordance verified (`max rel diff = 8.21e-16`).
- **Step 5B (`M1_M2_adjusted_results.csv`)**: **Passed**. 160/160 converged; exact match (`max abs diff = 3.22e-15`) against Step 5C across all 144 `M0/M1/M2` rows.
- **Step 5C (`M0_M4_complete_results.csv`, `molecular_inflammation_coefficients.csv`)**: **Passed**. 240/240 converged; `M1–M4` ORs/CIs match independent IRLS (`max rel diff = 3.24e-10`); within-`(combination, model)` BH $q$-values match to `1.11e-16`; `molecular_inflammation_coefficients.csv` matches to `5.52e-16`.
- **Step 5C supplementary (`targeted_models_ABCD.csv`, `score_correlations.csv`)**: `infl17` rows **Passed** (`max OR diff = 4.44e-16`, `C == M2` and `D == M4` exact); `infl20` rows flagged **Critical** (see Critical 2 above).

### Priority 4 — Absolute Benefit (Step 5D Review — Passed)

Reviewed the rebuilt Step 5D evidence in `phase2_step5d/` without repeating the 4,000-draw parametric bootstrap sweep:
- `coefficient_concordance.csv`: 117/117 comparisons against Steps 5A and 5C pass (`max rel diff = 0.0e+00`, all `n_matches = True`).
- `validation_checks.csv`: 180/180 independent patient-loop checks across `M0`, `M2`, and `M4` pass (`max abs diff = 2.72e-15`), plus all 7 internal consistency assertions (`187` rows total, all `True`).
- `percentile_summary.csv`: 90/90 rows complete with 0 missing intervals, matching `checkpoint_report.md`.
- Independent spot-check via IRLS on `UNIFI_mucosal_healing` `S2` `M4` at the 50th percentile reproduced `p_drug` and `p_placebo` to `5.55e-17`.

---

## Reusable Automated Validation Suite

Saved in `project1a/manuscript_restructure/technical_audit/`:
- [run_technical_audit.py](run_technical_audit.py) — standalone independent verification script generating [validation_summary.csv](validation_summary.csv) (21 checks).
- [test_audit_suite.py](test_audit_suite.py) — `pytest` regression suite (`11 passed, 2 xfailed` in `1.74s`; the 2 `strict=True` `xfail` tests pin the two Critical bugs so they automatically turn into `XPASS` alerts once fixed).

Run command:
```bash
python3 project1a/manuscript_restructure/technical_audit/run_technical_audit.py
python3 -m pytest project1a/manuscript_restructure/technical_audit/test_audit_suite.py -v
```
