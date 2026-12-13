# Numerical verification

Verified Excel and CSV round trips for 78 worksheets and 262,016 numeric Excel cells. Maximum numeric XML read-back difference was 0 binary float ULP. CSV exports retain original decimal strings. Counts of bounds and count constraints below are numbers of column pairs checked in every eligible row.

| Worksheet | Exported rows | Columns | CI bound pairs | Count constraints | Source blanks | Exact duplicate rows |
|---|---:|---:|---:|---:|---:|---:|
| Contents | 15 | 4 | 0 | 0 | 0 | 0 |
| T1 Definitions | 89 | 17 | 0 | 0 | 0 | 0 |
| T2 Membership | 1248 | 93 | 0 | 0 | 0 | 0 |
| T3 Correlations | 384 | 17 | 1 | 0 | 720 | 0 |
| T3 Shared genes removed | 144 | 16 | 1 | 0 | 126 | 0 |
| T3 Gene overlap | 16 | 15 | 0 | 0 | 26 | 0 |
| T3 Nested severity models | 52 | 18 | 2 | 0 | 100 | 0 |
| T3 Severity measurements | 33 | 19 | 0 | 1 | 174 | 0 |
| T3 Missingness | 30 | 14 | 0 | 0 | 78 | 0 |
| T4 Arm estimates | 96 | 26 | 1 | 2 | 0 | 0 |
| T4 Arm populations | 6 | 14 | 0 | 1 | 0 | 0 |
| T4 Remission arms | 32 | 27 | 1 | 2 | 0 | 0 |
| T4 Definitive M0 | 64 | 45 | 3 | 4 | 52 | 0 |
| T4 Arm concordance | 128 | 13 | 2 | 0 | 0 | 0 |
| T5 Sequential models | 240 | 30 | 3 | 1 | 0 | 0 |
| T5 Exact arm populations | 3 | 10 | 0 | 3 | 0 | 0 |
| T5 Inflammation terms | 18 | 15 | 4 | 0 | 27 | 0 |
| T5 Inflammation sensitivity | 32 | 25 | 6 | 1 | 240 | 0 |
| T5 Score correlations | 8 | 4 | 0 | 0 | 0 | 0 |
| T5 Sensitivity overlap | 4 | 6 | 0 | 0 | 2 | 0 |
| T6 Percentile estimates | 90 | 20 | 3 | 1 | 0 | 0 |
| T6 Prediction populations | 4 | 11 | 0 | 3 | 0 | 0 |
| T6 Covariate support | 9 | 14 | 0 | 0 | 0 | 0 |
| T7 Comparative models | 346 | 36 | 3 | 4 | 346 | 0 |
| T7 Programme order | 22 | 8 | 0 | 0 | 0 | 0 |
| T7 Comparative populations | 4 | 10 | 0 | 3 | 0 | 0 |
| T7 Cross-step concordance | 76 | 6 | 0 | 0 | 0 | 0 |
| T7 Programme coverage | 66 | 11 | 0 | 0 | 111 | 0 |
| T8 Full Spearman | 84 | 5 | 0 | 0 | 0 | 0 |
| T8 Shared genes removed | 9 | 13 | 0 | 0 | 0 | 0 |
| T8 Partial rank correlations | 9 | 9 | 0 | 0 | 0 | 0 |
| T8 Scatter source | 681 | 10 | 0 | 0 | 0 | 0 |
| T8 Signature matrix UNIFI | 16 | 17 | 0 | 0 | 0 | 0 |
| T8 Signature matrix PURSUIT | 16 | 17 | 0 | 0 | 0 | 0 |
| T8 Signature matrix ACT1 | 16 | 17 | 0 | 0 | 0 | 0 |
| T8 Signature overlap checks | 45 | 8 | 0 | 0 | 15 | 0 |
| T9 Joint and separate | 180 | 34 | 2 | 3 | 70 | 0 |
| T9 Separate reference | 40 | 27 | 3 | 3 | 0 | 0 |
| T9 Joint diagnostics | 30 | 34 | 0 | 3 | 30 | 0 |
| T9 Joint coefficients | 234 | 17 | 0 | 3 | 30 | 0 |
| T9 Joint covariance | 1908 | 17 | 0 | 3 | 0 | 0 |
| T10 Historical estimates | 48 | 11 | 1 | 1 | 0 | 0 |
| T10 Historical cohort ledger | 149 | 11 | 0 | 0 | 156 | 0 |
| T11 Exposure metadata | 3 | 21 | 0 | 0 | 0 | 0 |
| T11 Baseline distributions | 20 | 9 | 0 | 1 | 0 | 0 |
| T11 Baseline differences | 10 | 6 | 0 | 0 | 0 | 0 |
| T11 Clinical characteristics | 30 | 9 | 0 | 1 | 33 | 0 |
| T11 Stratified outcome ORs | 48 | 24 | 1 | 3 | 31 | 0 |
| T11 Observed outcomes | 8 | 11 | 1 | 1 | 0 | 0 |
| T11 Outcome risk differences | 4 | 11 | 1 | 2 | 0 | 0 |
| T11 Outcome diagnostics | 16 | 22 | 0 | 3 | 16 | 0 |
| T12 Randomized summaries | 336 | 31 | 1 | 0 | 456 | 0 |
| T12 Randomized individual pairs | 1544 | 15 | 0 | 0 | 0 | 0 |
| T12 Between-arm contrasts | 24 | 17 | 1 | 0 | 0 | 0 |
| T12 S9 plotted trajectories | 254 | 5 | 0 | 0 | 0 | 0 |
| T12 Randomized plotted means | 168 | 11 | 1 | 0 | 264 | 0 |
| T12 Randomized frozen reference | 16 | 8 | 0 | 0 | 0 | 0 |
| T12 Treated-only summaries | 192 | 31 | 1 | 0 | 432 | 0 |
| T12 Treated-only pairs | 944 | 14 | 0 | 0 | 288 | 0 |
| T12 Treated-only pairing | 119 | 7 | 0 | 0 | 0 | 0 |
| T12 Treated-only reference | 32 | 9 | 0 | 0 | 0 | 0 |
| T12 P38 exclusion | 8 | 33 | 1 | 0 | 8 | 0 |
| T13 Exploratory gene estimates | 2208 | 28 | 1 | 3 | 2246 | 0 |
| T13 Frozen gene inventory | 46 | 9 | 0 | 0 | 0 | 0 |
| T13 Gene platform coverage | 138 | 8 | 0 | 0 | 6 | 0 |
| T13 Exploratory diagnostics | 736 | 27 | 0 | 3 | 864 | 0 |
| T13 OSM-OSMR concordance | 96 | 6 | 0 | 0 | 0 | 0 |
| T14 Pooled derivation atlas | 304 | 9 | 0 | 0 | 0 | 0 |
| T14 Oxford donor programmes | 900 | 14 | 0 | 1 | 262 | 0 |
| T14 Oxford programme summaries | 44 | 8 | 0 | 0 | 0 | 0 |
| T14 Oxford donor OSM-OSMR | 862 | 16 | 0 | 0 | 0 | 0 |
| T14 Oxford gene summaries | 120 | 7 | 0 | 0 | 0 | 0 |
| T14 Oxford donor eligibility | 450 | 10 | 0 | 0 | 0 | 0 |
| T14 Oxford scoring reference | 50 | 7 | 0 | 0 | 0 | 0 |
| T14 Oxford feature coverage | 102 | 3 | 0 | 0 | 0 | 0 |
| T14 Oxford sample flow | 2 | 4 | 0 | 0 | 2 | 0 |
| T14 Oxford selected biopsies | 39 | 9 | 0 | 0 | 0 | 0 |
| Model availability | 18 | 5 | 0 | 0 | 0 | 0 |

The [source manifest](table_source_manifest.csv) supplies source and exported row counts, composite keys, selections and source hashes. Composite keys are unique within each data worksheet. All available bound pairs are ordered; event and observation denominators were checked when fields coexist.

## Duplicate records and versions

- Step 4 separate-arm and Step 5A M0 have overlapping estimands. Their confidence and multiplicity fields and the individual Step 5A concordance records are preserved.
- Step 5C M0 and Step 6B overlapping fibroblast definitions intentionally repeat model estimates, with Step 6B concordance recorded. Step 7B separate references repeat Step 6B estimates and are retained beside matched J-series outputs. Step 10 OSM and OSMR agreement has its own concordance sheet.
- Step 5C A/B inflammation-only rows repeat for each fibroblast label and C rows repeat across inflammation versions. The absent predictor is structurally inapplicable.
- Earlier 5B estimates and the historical standalone inflammation provenance row are indexed but do not replace final 5C and audit-corrected A–D models. T6 uses only the verified rebuild. Plot summaries intentionally duplicate selected estimates.
- Oxford donor points and summaries are distinct reporting levels. Only pretreatment characterization enters T14. Spatial analyses and archived Oxford longitudinal results remain outside the workbook.

## Figure traceability and archive destinations

| Figures | Numerical destination |
|---|---|
| Figure 1 | Cohort context in T4/T5 analytical populations |
| Figure 2 and S1 | T1/T2 definitions and membership; T8 cohort matrices and nonoverlap; T14 atlas data |
| Figure 3 and S2/S3 | T3 severity measures, correlations, shared-gene sensitivity and nested models |
| Figure 4 and S4 | T4 arm results, counts and definitive M0 |
| Figure 5 and S5/S6/S7a/S7b | T5 full adjustment and inflammation sensitivity; T6 percentile results and two complete grid files in manifest |
| Figure 6 and S8 | T7 comparative results; T8 scatter, full and partial rank correlations and shared-gene sensitivity; T9 joint estimates; T10 historical cohorts |
| Figure 7 and S9 | T11 prior exposure, T12 paired and figure-source trajectories |
| S10 (former Figure 8) | T14 Oxford cross-sectional expression, detection and donor-state eligibility |

Old S5 maps to T4, S8c–f to T6, S9a–d to T7, S11a–d to T9 and S12 to T10. Old S1A provenance remains in T1/T2 and the UNIFI scatter values removed from old S10a remain in T8. Underlying numerical sources are identified. The consolidation found no separately frozen exact S2 smoother/point file, S3B plot-value export or S4 plotted point file. Related builders, numerical results and baseline data sources remain documented; values were not inferred from graphics.
