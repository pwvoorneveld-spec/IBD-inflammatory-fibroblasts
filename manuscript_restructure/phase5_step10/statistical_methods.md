# Step 10 statistical methods

## Frozen genes and reference populations

Before reading outcome values, the script saved the 46-gene unique union of S1, S2, S3, Li-5, OSM and OSMR from the verified Step 6A definitions. The order follows the original ranked S2 membership, then appends previously unseen genes in S1, S3, Li-5, OSM and OSMR order. All figures use this order. The [frozen inventory](frozen_gene_inventory.csv) records membership in each source definition.

The input matrices use the existing probe-to-gene mappings. Each measured gene was standardized using the mean and sample SD of the entire eligible randomized baseline cohort (UNIFI 550, PURSUIT 87, ACT1 44), before selecting observations with an endpoint. Its association is reported per one baseline-cohort SD. The platform inventory records gene and platform availability and baseline SD. AC093772.1 is absent on all three processed inputs. The other 45 genes were measured and had nonzero variance in all three cohorts. [Gene and platform coverage](gene_platform_coverage.csv)

| Endpoint | Active events / n | Placebo events / n |
|---|---:|---:|
| UNIFI mucosal healing, week 8 | 56 / 358 | 27 / 184 |
| UNIFI clinical remission, week 8 | 49 / 364 | 14 / 186 |
| PURSUIT clinical response, week 6 | 32 / 59 | 11 / 28 |
| ACT1 clinical response, week 8 | 24 / 31 | 5 / 13 |

## Models and estimands

Models use ordinary maximum-likelihood logistic regression with favourable outcome coded as 1 and placebo as the reference. For each gene, M0 includes gene, arm and gene-by-arm. M1 adds standardized baseline Mayo. M2 adds Mayo-by-arm. M3 adds the standard revised 17-gene inflammation score and M4 adds inflammation-by-arm. The same approved endpoint-specific complete-case population is used across model tiers where applicable. ACT1 uses M0 only. M0 and M4 are principal comparisons; M1–M3 are supporting numerical results.

The placebo OR exponentiates the gene coefficient. The active OR exponentiates the sum of the gene and gene-by-arm coefficients. The exponentiated interaction is the active-to-placebo ratio of gene ORs. Two-sided nominal Wald p-values and 95% CIs use the fitted covariance. BH adjustment is performed separately for each contrast type (active, placebo, interaction) within each cohort-endpoint-model family of estimable genes. Each observed family contains 45 genes. Missing genes stay in the inventory and result rows, with estimates and p- and q-values blank.

## Diagnostics and concordance

Full-design rank and linear programs check complete or quasi-complete separation before fitting. Diagnostics retain convergence, iterations, design and observed-information condition numbers, solver warnings and independent IRLS differences for every fitted model. The sparse-data flag identifies a contrast when an arm contributing to it has fewer than 10 events or non-events. A wide interval has an upper-to-lower limit ratio of at least 10. Large coefficients are flagged at absolute log OR > 5. The flags support interpretation and do not remove estimates or trigger an estimator change.

All fitted coefficients and covariance matrices were compared with an independent IRLS implementation. OSM and OSMR were compared with Step 6B across all matching models and endpoint populations. This check covers counts, effect estimates, standard errors, intervals and nominal interaction p-values. The Step 10 q-values refer to the frozen gene families.
