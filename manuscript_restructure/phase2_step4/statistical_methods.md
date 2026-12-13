# Statistical methods, Phase 2 Step 4

## Population

Three placebo-controlled induction cohorts from the finalized Step 2D selection: UNIFI (GSE206285), PURSUIT (GSE92415) and ACT1 (GSE23597). Analysis is restricted to baseline randomized patients with expression data, one row per patient, in the drug and placebo arms. Endpoints are the deposited induction endpoints and are not redefined here: UNIFI week-8 mucosal healing (the deposited label, the principal endpoint of this step), PURSUIT week-6 clinical response and ACT1 week-8 clinical response. The favourable outcome is coded 1. Patients with a missing endpoint are excluded from that cohort's models and counted in `analytical_population.csv`. Endpoints are never pooled across cohorts.

## Scores

The 16 eligible definitions are those carried through Step 2B and listed in Step 2C. Scoring follows the established project convention without change: within each cohort every gene is z-scored across that cohort's baseline randomized samples, and a signature score is the unweighted mean of the z-scores of its measured genes, with no imputation and no weighting. Gene coverage per cohort is recorded in the output table.

Each score is then standardized to mean 0 and SD 1 **across the entire baseline population of the cohort, both arms together, before the arms are separated**. Arm-specific standardization is not used, so one odds ratio unit has the same meaning in both arms of a cohort. SD units are cohort-specific and are not comparable across cohorts.

## Models

For each cohort, each arm and each signature separately:

```
logit P(favourable outcome = 1) = b0 + b1 x standardized signature score
```

Ordinary maximum-likelihood logistic regression (statsmodels `Logit`, Newton solver, up to 200 iterations). There is no covariate, no interaction term, no arm term, no pooling and no subgroup. 96 models in total (3 cohorts x 2 arms x 16 signatures).

Reported per model: odds ratio per 1 SD, `exp(b1)`; 95% Wald confidence interval, `exp(b1 +/- 1.96 SE)`; nominal p-value; number of patients; number of events; convergence status; and an explicit stability flag.

## Stability and separation

Before fitting, each model is checked for complete separation in the predictor, that is whether the score ranges of the two outcome groups are disjoint. After fitting, an estimate is flagged unstable if the model did not converge, if separation was detected, or if |log OR| > 5 or SE > 5. **No penalized or alternative estimator is substituted anywhere.** A model that fails is reported with its failure, not replaced. In this run all 96 models converged, no separation was detected and no estimate was flagged.

## Multiplicity

Benjamini-Hochberg false discovery rate control is applied across the 16 signatures **within each cohort and arm**, for the principal endpoint of that cohort. There are six such families. Nominal p-values are retained alongside the q-values so any other family definition can be recomputed. The 16 definitions are strongly correlated with one another (Step 2C: 0.81-0.99 among the six principal definitions), so the BH family is not a family of independent tests and the q-values are conservative in a way that is hard to quantify; they are not evidence of independent replication.

## What this step deliberately does not do

No covariate adjustment; no M0-M4 interaction models; no formal comparison between arms; no meta-analysis or pooling; no subgroup or prior anti-TNF stratification; no molecular inflammation adjustment; no new signature; no further hypothesis test. Differences between arms are not tested here, and a difference in significance between two arms is not an arm difference. Nothing in this step can distinguish a prognostic from a predictive signature, and no causal or mechanistic interpretation is available from it.
