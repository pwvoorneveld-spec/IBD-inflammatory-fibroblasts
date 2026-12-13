# Statistical methods, Phase 2 Step 5D (verified rebuild)

## Scope

Step 5D converts the fitted M0, M2 and M4 models into two reported quantities: the **predicted outcome probability** in each arm across the signature range, and the **absolute treatment benefit**, their difference at the same signature value. It introduces no new model, no new covariate and no hypothesis test. Three signatures are carried: S2 (principal biological definition), S1 (historical project definition) and Li-5 (published non-response comparator).

## Models

The specifications are those of `01_research_framework.md` and Steps 5B and 5C, unchanged:

| Model | Terms |
|---|---|
| M0 | intercept, signature, arm, signature x arm |
| M2 | M0 + Mayo + Mayo x arm |
| M4 | M2 + molecular inflammation + inflammation x arm |

Fitted by ordinary maximum-likelihood logistic regression (`statsmodels.Logit`, Newton, up to 200 iterations). The favourable outcome is coded 1 and placebo is the reference arm. ACT1 has no deposited Mayo score, so only M0 is fitted there; M1 and M3 are not needed for standardization because they are nested inside M2 and M4 and are reported in Steps 5B and 5C. Thirty models are fitted in total (3 signatures x [3 combinations x 3 models + 1 combination x 1 model]).

## Scores and covariates

Unchanged from Steps 4-5C: within each cohort every gene is z-scored across that cohort's baseline samples; a signature score is the unweighted mean of the z-scores of its measured genes; the score is then standardized to mean 0 and SD 1 across the whole baseline population of the cohort, both arms together. Coverage is 24/25 for S2, 10/10 for S1 and 5/5 for Li-5 in all three cohorts. The molecular inflammation score is the 17-gene fibroblast-free set of Step 5C, 16 of 17 genes measured in all three cohorts, standardized the same way. Mayo is standardized within the analytical population of each combination. The analytical populations are the Step 5C complete-case sets: UNIFI mucosal healing n=542 (83 events), UNIFI clinical remission n=550 (63), PURSUIT n=87 (43), ACT1 n=44 (29).

## Marginal standardization (g-computation)

For a signature value g and arm a,

    P(g, a) = (1/N) * sum over patients i of  expit( x_i(g, a)' beta )

where each patient keeps their own observed Mayo and molecular inflammation values, the signature is set to g for everyone and the arm indicator is set to a for everyone. **The link is inverted before averaging, not after**: the average of expit, never expit of the average. The absolute treatment benefit at g is

    B(g) = P(g, drug) - P(g, placebo),

a model-based standardized contrast over the same population, not a randomized subgroup estimate.

Both quantities are reported on a grid of 40 equally spaced values spanning the central 90% of the observed score distribution (5th to 95th percentile) of that analytical population, and at the 25th, 50th and 75th percentiles of the score.

## Confidence intervals

Parametric bootstrap. For each fitted model, 4,000 coefficient vectors are drawn from MVN(beta_hat, cov_hat) with seed 20261210. The **same draws** are used for the drug and the placebo prediction at every grid point, so the benefit interval is paired and accounts for the correlation between the two arm predictions. Reported intervals are 2.5th to 97.5th percentiles of the resulting distributions. Intervals are computed at every grid point **and at every reported percentile**, for the drug probability, the placebo probability and the benefit.

These intervals reflect coefficient uncertainty under the fitted model only. They do not include uncertainty in the empirical covariate distribution over which the standardization averages, and they are not simultaneous bands: coverage is pointwise.

## Verification performed in this step

1. **Coefficient concordance.** Every model refitted here is compared with the recorded Step 5C result (and, for M0, with Step 5A) on the drug-arm, placebo-arm and interaction odds ratios: 117 comparisons, all agreeing to a relative difference of 0, with the analytical population size matching in every case.
2. **Independent patient-loop validation for M0, M2 and M4.** A second implementation writes the linear predictor out term by term and loops over patients explicitly. It is compared with the vectorized computation at the three reported percentiles in both arms for every model: 180 comparisons, largest absolute difference 2.7e-15.
3. **Joint covariate support.** The joint distribution of signature and molecular inflammation, and of signature and Mayo, is characterized before any standardized curve is read, because standardization at an extreme signature value assigns that value to patients whose observed covariates may never co-occur with it.
4. **Internal consistency.** All probabilities in [0, 1]; benefit equal to the difference of the two probabilities everywhere; every point estimate inside its own interval; intervals present at every percentile row; the paired benefit interval no wider than the sum of the two arm intervals; the grid covering the intended range; at least 2,000 draws.

All checks are written to `validation_checks.csv`, `coefficient_concordance.csv` and `joint_covariate_support.csv`, and asserted in the script, which fails rather than publishing if any check fails.

## What is deliberately not done

No new model, covariate, interaction or hypothesis test; no p-values and no multiplicity correction are produced in this step, because nothing new is tested here; no signature or endpoint is selected on these results; no simultaneous bands; no extrapolation beyond the central 90% of the observed score range; no causal or mechanistic claim.
