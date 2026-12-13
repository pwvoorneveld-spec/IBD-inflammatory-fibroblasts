# Data sources and expected input layout

The repository does not include original third-party datasets, patient or donor tables, individual expression or score profiles, or author review packages. Obtain input data from the original deposit or an approved controlled source. Record accession, release date, filename, checksum and access conditions before running any workflow.

| Source | Role | Expected layout |
|---|---|---|
| [GSE206285](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206285), UNIFI | Baseline randomized UC biopsies and deposited week-8 outcomes | raw/GSE206285_series_matrix.txt.gz and raw/GSE206285_additional_sample_metadata.tsv.gz. Read the included UNIFI endpoint audit for definitions and provenance. |
| [GSE92415](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92415), PURSUIT | Randomized baseline and week-6 bulk | raw/GSE92415_series_matrix.txt.gz |
| [GSE23597](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23597), ACT1 | Randomized baseline and week-8/week-30 bulk | raw/GSE23597_series_matrix.txt.gz. GSE12251 is a legacy overlap source, not a second ACT1 replication. |
| GSE212849, GSE16879, GSE73661 and GSE12251 | Historical treated-only context, longitudinal cohorts or overlap checks | raw/<accession>_series_matrix.txt.gz. The role and pairing rules vary by cohort. See Step 2D and Step 9A. |
| GPL13158, GPL570 and GPL6244 | Microarray probe annotations | raw/<platform>.annot.gz. Follow each cohort-specific mapping and probe selection rule. |
| [GSE245890](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245890) | Supporting treated-only longitudinal bulk RNA-seq | raw/GSE245890/GSE245890_series_matrix.txt.gz and GSE245890_Normalized_counts.xlsx in the same folder. |
| [GSE214695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214695) | Garrido-Trigo reference atlas used for derivation and characterization | An externally chosen input directory containing the published GSM Matrix Market bundles and GSE214695_cell_annotation.csv.gz. scripts/07a_build_reference.py takes the input and output directories. |
| [GSE282122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282122), [TAURUS companion archive](https://zenodo.org/records/14007626) | Oxford single-cell characterization in Supplementary Figure S10 | raw/GSE282122/TAURUS_all.h5ad, fibperi_final.h5ad and the matching supplement workbook. Confirm the original sample metadata and archived cross-checks before attempting reprocessing. |

The core GEO downloader encodes the public series, platform and UNIFI supplementary URLs. When authorized, run it from the root of a disposable copy using Bash and curl, or download the same files from their source pages and place them at the indicated paths. Check the downloader exit status, decompression and file hashes. It does not retrieve the RNA-seq, single-cell or non-GEO inputs in the last three rows.

Core preprocessing expects gzip GEO matrices and annotation files. Its generated outputs are data/<cohort>_expr.csv.gz (gene identifiers by sample columns) and data/<cohort>_samples.csv (sample metadata indexed by sample identifier). Keep generated data private. For trial visits, the documented Step 9A ledger and exact pair-selection inputs may require authorized supply. Do not generate substitutes for withheld data.

Some exact legacy inputs for Steps 2B and 6A derive from third-party publication supplements and a historical pathway collection. Retain the accession or DOI and exact version in an authorized input manifest. Reviewed membership tables are present for inspection, but original publisher workbooks and pathway GMT files are excluded.
