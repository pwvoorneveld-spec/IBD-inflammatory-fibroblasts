# Step 7B statistical methods

## Populations and scores

Estimates use established randomized UC baseline samples and the deposited endpoints used in Step 6B. The endpoint-analysis counts were verified against Step 6B for each arm. The expression scores use the verified Step 6A definitions for S2, OSM, OSMR, OSM_AXIS and revised 17-gene inflammation. Gene-wise z-scores and final score z-scores use the entire randomized baseline cohort before endpoint exclusions. Reconstructed scores were checked sample by sample against Step 7A. Mayo was standardized across the same baseline reference population, where available.

| Endpoint | Active events / n | Placebo events / n | Separate and joint tiers |
|---|---:|---:|---|
| UNIFI mucosal healing, week 8 | 56 / 358 | 27 / 184 | M0/J0, M2/J2, M4/J4 |
| UNIFI clinical remission, week 8 | 49 / 364 | 14 / 186 | M0/J0, M2/J2, M4/J4 |
| PURSUIT clinical response, week 6 | 32 / 59 | 11 / 28 | M0/J0, M2/J2, M4/J4 |
| ACT1 clinical response, week 8 | 24 / 31 | 5 / 13 | M0/J0 |

Separate M0, M2 and M4 estimates were copied from the approved Step 6B table and verified after export. Each ordinary maximum-likelihood logistic joint fit pairs S2 with one OSM measure and uses placebo as the reference arm.

- J0 includes S2, the selected OSM measure, arm, and both feature-by-arm terms.
- J2 adds Mayo and Mayo-by-arm.
- J4 adds revised molecular inflammation and its arm interaction.

Each feature's placebo OR is the exponentiated feature coefficient. Its active-treatment OR is the exponentiated sum of the feature coefficient and its interaction coefficient. The exponentiated interaction coefficient is the ratio of active-treatment to placebo ORs. Estimates are per baseline-cohort score SD. Wald intervals use the full model covariance matrix for each contrast. The comparison table gives joint minus separate log OR, the separate and joint CI widths on both scales, and their width ratio on the log scale. Interval widths on the log scale are used for precision comparisons.

## Diagnostics and verification

For each design, the report records rank, the raw spectral condition number, and the spectral condition number after centering and scaling non-intercept columns to unit Euclidean norm and scaling the intercept to unit norm. VIFs are the diagonal of the inverse non-intercept design correlation matrix. Pearson score correlations are calculated for the analyzed population and in each arm. Coefficient correlations use the fitted covariance matrix of the two log OR contrasts within each arm and for the interaction. The information condition number uses the observed, unscaled information matrix. The term and covariance tables contain the complete fitted vectors and covariance matrices.

A linear programming check screened for complete or quasi-complete separation. Independent IRLS checked every coefficient and covariance matrix. Diagnostics flag VIF ≥ 5, standardized design condition number ≥ 15, and absolute S2–OSM coefficient correlation ≥ 0.8 for review. A contrast is flagged for imprecision when the upper confidence limit is at least ten times the lower limit, or the log-scale CI width is at least 1.5 times the corresponding separate-model width. These are descriptive diagnostic flags. No model or signature was removed based on them, and no new hypothesis tests were run.
