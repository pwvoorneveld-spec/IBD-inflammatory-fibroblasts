# Step 9C statistical methods

## Paired populations

Step 9A sample IDs were reconciled with the local metadata for patient, sampling visit and recorded sequence. Leuven GSE16879 uses the before/after title stem and UC colonic subset. GSE73661 uses study individual number. Tofacitinib uses the patient-and-visit suffix in the sample title and normalized-count workbook. Each eligible visit uses patients with both baseline and follow-up expression. The two infliximab releases are reported separately because shared patients cannot be ruled out.

The GSE245890 ledger contains 13 metadata pairs. The workbook contains two columns labelled P38_W24 and no P39_W24 column. Following the existing handling of the workbook, the two same-labelled columns were averaged on the normalized-count scale. Replicate identity was not independently verified. P39’s baseline contributes to the reference, with no follow-up score imputed or relabelled. The RNA-seq comparison has 12 analyzable pairs. [Pair dispositions](pair_dispositions.csv)

## Processing and fixed references

- **GSE16879, GPL570.** Deposited Affymetrix GCOS global scaling to mean intensity 150. Applied the existing array transformation log₂(max(intensity, 16)) to every included sample.
- **GSE73661, GPL6244.** Used marker expression values on the deposited aroma.affymetrix RMA log₂ scale. Infliximab and vedolizumab have separate baseline references.
- **GSE245890, GPL24676, Illumina NovaSeq 6000.** Used the local gene-symbol normalized-count workbook and applied log₂(normalized count + 1), following the established handling of that workbook. GEO describes DESeq2 processing, but the input used here is the deposited normalized-count table rather than a newly generated variance-stabilized matrix. No probe selection or array intensity floor applies. The reader can sum exact duplicated gene symbols, but none were present. Gene eligibility for a fixed signature requires exact symbol availability and nonzero baseline variance. No additional low-count filter based on the full time series was applied.

For the arrays, the highest-mean unambiguous probe per gene was selected using the entire eligible baseline subset, separately for each cohort, then held fixed across visits. This applies the Step 9B common-scale scoring principles. The new cohorts have no locked legacy gene-expression matrix that requires preserving Step 9B’s historical full-series probe selection. The eight gene lists were copied unchanged from Step 6A. For measured nonconstant genes, all visits use the eligible baseline gene mean and sample SD. The resulting mean gene-z score uses the same baseline final-score mean and SD for all samples. All 24 Leuven UC, 23 GSE73661 IFX, 41 GSE73661 vedolizumab and 27 GSE245890 baseline patients define their respective cohort references. No visit, sequence or outcome group was standardized separately.

Recorded platform and processing descriptions agree across included visits. Individual processing-batch labels are unavailable, so visit-related batch effects cannot be excluded. No batch correction was applied. [Processing audit](technical_processing_audit.csv) · [Frozen gene reference](frozen_gene_reference.csv) · [Frozen score reference](frozen_signature_reference.csv)

## Descriptive summaries

Paired change equals follow-up minus the same patient’s baseline score, in cohort baseline score SDs. For each signature and visit, summarize the paired distributions using counts, means, SDs, medians, quartiles and IQR. Mean changes have descriptive two-sided 95% Student-t intervals. A singleton has no SD or CI. Very small strata are flagged.

The Leuven archive supplies a combined endoscopic and histological response at weeks 4–6. GSE73661 uses the endoscopic Mayo subscore of 0–1 to define favourable status at the biopsy visit. Tofacitinib has no linked individual outcome labels and no outcome strata. Vedolizumab summaries show each visit’s paired population and its exact recorded sequence groups. Some patients contribute at more than one visit. No visits or cohorts were pooled for model fitting or inference. [Patient-level changes](paired_patient_changes.csv) · [Descriptive summaries](paired_change_summary.csv)
