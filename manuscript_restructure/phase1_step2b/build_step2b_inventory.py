"""Reproduce the literature signature inventory and descriptive validation tables."""

from __future__ import annotations

import csv
import json
import os
import re
import sys
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
SOURCE_TABLES = OUT / "source_tables"


def load_step2_helpers() -> dict[str, Any]:
    helper_path = ROOT / "manuscript_restructure/phase1_step2/build_signature_validation.py"
    previous_cwd = Path.cwd()
    previous_argv = sys.argv[:]
    namespace: dict[str, Any] = {
        "__name__": "_phase1_step2_helpers",
        "__file__": str(helper_path),
    }
    try:
        sys.argv = ["build_signature_validation.py", "raw", "data"]
        exec(compile(helper_path.read_text(), str(helper_path), "exec"), namespace)
    finally:
        os.chdir(previous_cwd)
        sys.argv = previous_argv
    return namespace


HELPERS = load_step2_helpers()
read_series = HELPERS["read_series"]
annot = HELPERS["annot"]
collapse = HELPERS["collapse"]
gene_zscores = HELPERS["gene_zscores"]
score_set = HELPERS["score_set"]


def patient_id_from_title(value: object) -> str | None:
    match = re.match(r"^(P\d+)(?:/|\s|$)", str(value).strip())
    return match.group(1) if match else None


def make_cohort(
    name: str,
    accession: str,
    platform: str,
    expression: pd.DataFrame,
    sample_ids: pd.Index,
    patient_ids: pd.Series | None = None,
    sample_metadata: pd.DataFrame | None = None,
) -> dict[str, Any]:
    selected_ids = pd.Index(sample_ids).intersection(expression.columns)
    if len(selected_ids) == 0:
        raise ValueError(f"No expression samples selected for {name}.")
    selected_expression = expression.loc[:, selected_ids]
    selected_patients = (
        patient_ids.reindex(selected_ids).dropna().astype(str)
        if patient_ids is not None
        else pd.Series(dtype=str)
    )
    return {
        "name": name,
        "accession": accession,
        "platform": platform,
        "expression": selected_expression,
        "sample_ids": selected_ids,
        "patient_ids": selected_patients,
        "sample_metadata": sample_metadata,
    }


def load_cohorts() -> dict[str, dict[str, Any]]:
    os.chdir(ROOT)
    score_header = pd.read_csv(ROOT / "data/scores.csv", nrows=0).columns[0]
    score_meta = pd.read_csv(
        ROOT / "data/scores.csv",
        index_col=score_header,
        usecols=[score_header, "trial", "arm", "patient"],
    )
    cohorts: dict[str, dict[str, Any]] = {}

    for trial, accession, platform in [
        ("UNIFI", "GSE206285", "GPL13158"),
        ("PURSUIT", "GSE92415", "GPL13158"),
        ("ACT1", "GSE23597", "GPL570"),
    ]:
        expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
        metadata = score_meta.loc[
            score_meta["trial"].eq(trial)
            & score_meta["arm"].isin(["drug", "placebo"])
        ]
        ids = metadata.index.intersection(expression.columns)
        cohorts[trial] = make_cohort(
            trial,
            accession,
            platform,
            expression,
            ids,
            patient_ids=metadata["patient"],
        )

    amap570 = annot("raw/GPL570.annot.gz")
    amap6244 = annot("raw/GPL6244.annot.gz")

    expression, samples = read_series("raw/GSE12251_series_matrix.txt.gz")
    expression = collapse(expression, amap570)
    patient_ids = samples["title"].map(patient_id_from_title)
    cohorts["GSE12251"] = make_cohort(
        "Arijs cohort B (GSE12251)",
        "GSE12251",
        "GPL570",
        expression,
        samples.index,
        patient_ids=patient_ids,
        sample_metadata=samples,
    )

    expression, samples = read_series("raw/GSE212849_series_matrix.txt.gz")
    cohorts["PROgECT"] = make_cohort(
        "PROgECT",
        "GSE212849",
        "GPL570",
        collapse(expression, amap570),
        samples.index,
        patient_ids=samples.get("patient"),
        sample_metadata=samples,
    )

    expression, samples = read_series("raw/GSE16879_series_matrix.txt.gz")
    uc_before = samples[
        samples["disease"].astype(str).str.upper().eq("UC")
        & samples["before or after first infliximab treatment"]
        .astype(str)
        .str.startswith("Before", na=False)
    ].copy()
    cohorts["GSE16879"] = make_cohort(
        "Leuven IFX UC baseline",
        "GSE16879",
        "GPL570",
        collapse(expression, amap570),
        uc_before.index,
        patient_ids=uc_before["title"].map(patient_id_from_title),
        sample_metadata=uc_before,
    )

    expression, samples = read_series("raw/GSE73661_series_matrix.txt.gz")
    baseline = samples[samples["week (w)"].astype(str).str.upper().eq("W0")].copy()
    baseline_treatment = baseline["induction therapy_maintenance therapy"].astype(str).str.lower()
    expression = collapse(expression, amap6244)
    for label, prefix in [
        ("GSE73661_VDZ", "vdz"),
        ("GSE73661_IFX", "ifx"),
    ]:
        selected = baseline.index[baseline_treatment.str.startswith(prefix, na=False)]
        cohorts[label] = make_cohort(
            label,
            "GSE73661",
            "GPL6244",
            expression,
            selected,
            patient_ids=baseline["study individual number"],
            sample_metadata=baseline.loc[selected],
        )
    return cohorts


def load_signature_sets() -> tuple[dict[str, list[str]], pd.DataFrame, pd.DataFrame]:
    marker_sets = json.loads((ROOT / "data/reference/sc_ref_markers.json").read_text())
    core = json.loads((ROOT / "data/reference/iaf_core_markers.json").read_text())
    gene_sets = {
        "S1": HELPERS["sets"]["INFLAMMATORY_FIBROBLAST"],
        "S2": marker_sets["Inflammatory fibroblast"][:25],
        "S3": core,
        "IL11": ["IL11"],
        "Arijs-5": ["TNFRSF11B", "STC1", "PTGS2", "IL13RA2", "IL11"],
        "Li-5": ["IL11", "PI15", "IL13RA2", "TWIST1", "TNFRSF11B"],
        "Fibroblast_identity_25": marker_sets["Fibroblast"][:25],
    }

    module_table = pd.read_excel(
        SOURCE_TABLES / "Friedrich_2021_MOESM3_WGCNA_modules.xlsx",
        sheet_name="module_gene_info",
        header=1,
    )
    for module in ["M4", "M5"]:
        genes = (
            module_table.loc[module_table["module"].eq(module), "geneName"]
            .dropna()
            .astype(str)
            .drop_duplicates()
            .tolist()
        )
        gene_sets[f"Friedrich_{module}"] = genes

    li_workbook = pd.ExcelFile(SOURCE_TABLES / "Li_2026_supporting_data_values.xlsx")
    li_five = pd.read_excel(
        li_workbook, sheet_name="Fig 5F", header=None, nrows=2
    ).iloc[1, 1:6].dropna().astype(str).tolist()
    if set(li_five) != set(gene_sets["Li-5"]):
        raise AssertionError("Li-5 project gene list does not match the published Fig. 5F panel.")

    thomas = pd.read_excel(
        SOURCE_TABLES / "Thomas_2024_MOESM9_baseline_response.xlsx",
        sheet_name="Baseline_UC",
    )
    thomas["coef"] = pd.to_numeric(thomas["coef"], errors="coerce")
    thomas["adjusted_pval"] = pd.to_numeric(thomas["adjusted_pval"], errors="coerce")
    thomas_fib = thomas[
        thomas["cell_state"].astype(str).str.contains("fibroblast", case=False, na=False)
        & thomas["adjusted_pval"].lt(0.05)
        & thomas["coef"].abs().gt(0.25)
    ].copy()
    thomas_gene_rows = []
    for state, group in thomas_fib.groupby("cell_state", sort=True):
        name = f"Thomas_UC_{state}"
        group = group.drop_duplicates("gene", keep="first")
        gene_sets[name] = group["gene"].astype(str).tolist()
        for rank, (_, row) in enumerate(group.iterrows(), start=1):
            thomas_gene_rows.append(
                {
                    "signature": name,
                    "rank": rank,
                    "gene": str(row["gene"]),
                    "source_direction": (
                        "positive coefficient"
                        if row["coef"] > 0
                        else "negative coefficient"
                    ),
                    "source_effect": float(row["coef"]),
                    "source_adjusted_p": float(row["adjusted_pval"]),
                }
            )

    if len(gene_sets["S1"]) != 10 or len(gene_sets["S2"]) != 25 or len(gene_sets["S3"]) != 32:
        raise AssertionError("Unexpected project signature sizes.")
    if len(gene_sets["Friedrich_M4"]) != 45 or len(gene_sets["Friedrich_M5"]) != 66:
        raise AssertionError("Unexpected Friedrich M4/M5 module sizes.")

    gene_rows: list[dict[str, Any]] = []
    for signature, genes in gene_sets.items():
        thomas_rows = {
            row["gene"]: row
            for row in thomas_gene_rows
            if row["signature"] == signature
        }
        for rank, gene in enumerate(genes, start=1):
            source_row = thomas_rows.get(gene, {})
            gene_rows.append(
                {
                    "signature": signature,
                    "rank": rank,
                    "gene": gene,
                    "source_direction": source_row.get("source_direction", ""),
                    "source_effect": source_row.get("source_effect", np.nan),
                    "source_adjusted_p": source_row.get("source_adjusted_p", np.nan),
                }
            )
    gene_table = pd.DataFrame(gene_rows)

    manifest_rows = []
    for signature, genes in gene_sets.items():
        if signature.startswith("Thomas_UC_"):
            manifest_rows.append(
                {
                    "signature": signature,
                    "status": "verified cell-state-specific DEG list; not a published composite score",
                    "gene_count": len(genes),
                    "reference": "Thomas et al. 2024, Nature Immunology, doi:10.1038/s41590-024-01994-8",
                    "source_location": "Supplementary Table 7 (MOESM9), Baseline_UC; fibroblast cell state",
                    "construction": "Source-table genes passing the paper legend threshold: |coefficient| > 0.25 and BH-adjusted p < 0.05",
                    "outcome_contribution": "Outcome-associated baseline DE; no composite score or weights reported",
                    "original_score_method": "MAST differential expression by cell state; no multi-gene score",
                    "project_score_method": "Unweighted mean of within-cohort gene z-scores, descriptive only",
                    "source_cohorts": "TAURUS-IBD adalimumab cohort; UC",
                    "project_cohort_overlap": "No shared bulk GEO accession verified; this source is single-cell",
                    "included_in_descriptive_scores": "yes",
                    "notes": "Coefficient signs are retained as reported; contrast coding is not converted into responder/nonresponder direction.",
                }
            )
        elif signature.startswith("Friedrich_"):
            module = signature.rsplit("_", 1)[-1]
            manifest_rows.append(
                {
                    "signature": signature,
                    "status": "verified WGCNA module",
                    "gene_count": len(genes),
                    "reference": "Friedrich et al. 2021, Nature Medicine, doi:10.1038/s41591-021-01520-5",
                    "source_location": "MOESM3 sheet module_gene_info; MOESM5 sheet anti-TNF (Arijs 2009)",
                    "construction": f"Bulk mucosal WGCNA module {module}; exact module membership copied from source table",
                    "outcome_contribution": "Module construction used expression co-variation; treatment response was tested downstream",
                    "original_score_method": "WGCNA module eigengene",
                    "project_score_method": "Unweighted mean of within-cohort gene z-scores; not the original eigengene",
                    "source_cohorts": "Discovery GSE166928; response evaluations include GSE16879, GSE12251, GSE23597 and GSE212849",
                    "project_cohort_overlap": "Direct accession or participant overlap with project cohorts",
                    "included_in_descriptive_scores": "yes",
                    "notes": "M4/M5 are mixed stromal/neutrophil programs, not cell-type-specific IAF signatures.",
                }
            )
        else:
            manifest_rows.append(project_manifest_row(signature, len(genes)))

    unrecovered = [
        {
            "signature": "Smillie_IAF_bulk_signature",
            "status": "not recovered",
            "gene_count": np.nan,
            "reference": "Smillie et al. 2019, Cell, doi:10.1016/j.cell.2019.06.029",
            "source_location": "Figure 5F and STAR Methods; text says an IAF gene signature was used on GSE14580",
            "construction": "Exact gene list and bulk scoring rule not stated in accessible article text; supplements and public code inspected but did not yield this list",
            "outcome_contribution": "Applied to reported 20 responders and 27 nonresponders; exact selection provenance unavailable",
            "original_score_method": "Not recoverable",
            "project_score_method": "Not scored; no list reconstructed",
            "source_cohorts": "GSE14580 as named in article",
            "project_cohort_overlap": "GSE14580 sample IDs are present in GSE16879",
            "included_in_descriptive_scores": "no",
            "notes": "Do not substitute illustrative markers IL13RA2, TNFRSF11B and IL11 for this signature.",
        },
        {
            "signature": "Smillie_Wang_antiTNF_resistance",
            "status": "source identified; exact gene list not recovered",
            "gene_count": np.nan,
            "reference": "Wang et al. 2016, Int J Clin Exp Med 9:23397-23406; cited by Smillie et al. 2019",
            "source_location": "Smillie Figure 5D-E and STAR Methods",
            "construction": "Meta-analysis-derived resistance signature projected onto cell subsets",
            "outcome_contribution": "Yes; Wang meta-analysis of anti-TNF response",
            "original_score_method": "Signature enrichment; exact gene list/weights not recovered",
            "project_score_method": "Not scored",
            "source_cohorts": "Wang et al. 2016; exact cohort accessions not recovered from inspected source",
            "project_cohort_overlap": "Not assessed at sample level because the exact source cohort list was not recovered",
            "included_in_descriptive_scores": "no",
            "notes": "Smillie Results report 60 responders/57 nonresponders; STAR Methods report 55/55.",
        },
        {
            "signature": "Smillie_Wang_antiTNF_sensitivity",
            "status": "source identified; exact gene list not recovered",
            "gene_count": np.nan,
            "reference": "Wang et al. 2016, Int J Clin Exp Med 9:23397-23406; cited by Smillie et al. 2019",
            "source_location": "Smillie Figure 5D-E and STAR Methods",
            "construction": "Meta-analysis-derived sensitivity signature projected onto cell subsets",
            "outcome_contribution": "Yes; Wang meta-analysis of anti-TNF response",
            "original_score_method": "Signature enrichment; exact gene list/weights not recovered",
            "project_score_method": "Not scored",
            "source_cohorts": "Wang et al. 2016; exact cohort accessions not recovered from inspected source",
            "project_cohort_overlap": "Not assessed at sample level because the exact source cohort list was not recovered",
            "included_in_descriptive_scores": "no",
            "notes": "This is distinct from Smillie's IAF marker genes and from its bulk IAF gene signature.",
        },
    ]
    manifest_rows.extend(unrecovered)
    return gene_sets, gene_table, pd.DataFrame(manifest_rows)


def project_manifest_row(signature: str, gene_count: int) -> dict[str, Any]:
    metadata = {
        "S1": (
            "verified project definition; historical provenance incomplete",
            "Project gene_sets.json; earliest located file date 2026-11-22",
            "scripts/gene_sets.json, INFLAMMATORY_FIBROBLAST",
            "10-gene literature-informed mechanism set; no per-gene source rule documented",
            "Outcome independence not proven from timestamps alone",
            "Unweighted mean of gene-wise z-scores; project score",
            "UNIFI, PURSUIT, ACT1; gene set fixed before first located result files by filesystem time only",
            "Potential outcome influence cannot be excluded",
        ),
        "S2": (
            "verified external atlas-derived marker set",
            "GSE214695 (Garrido-Trigo et al. 2023); data/reference/sc_ref_markers.json",
            "data/reference/sc_ref_markers.json, key Inflammatory fibroblast; GSE214695",
            "First 25 ranked inflammatory-fibroblast markers; ranked by logFC over next-highest cell group among genes >10 CPM",
            "No trial outcome data used",
            "Unweighted mean of available gene-wise z-scores; 24/25 map on microarrays",
            "GSE214695; no treatment cohort in construction",
            "Outcome-independent external cell-atlas definition",
        ),
        "S3": (
            "verified project definition",
            "data/reference/iaf_core_markers.json; selection code scripts/14_todo_checks.py",
            "data/reference/iaf_core_markers.json; scripts/14_todo_checks.py",
            "32 GSE214695 IAF candidate markers with item-rest r >= 0.5 in baseline UNIFI, PURSUIT and ACT1",
            "Outcome labels not used; baseline expression from the same RCTs contributed",
            "Unweighted mean of gene-wise z-scores; project score",
            "UNIFI, PURSUIT, ACT1",
            "Not an external validation set; selection used these trial expression matrices",
        ),
        "IL11": (
            "verified single-gene marker",
            "Single gene; discussed in Smillie 2019 and Li 2026",
            "scripts/25_three_scores.py; gene IL11",
            "Single-gene feature",
            "Not a multigene outcome-derived definition",
            "Within-cohort gene z-score",
            "N/A",
            "Not a cell-type-exclusive abundance measure",
        ),
        "Arijs-5": (
            "verified published top-five gene panel",
            "Arijs et al. 2009, Gut, doi:10.1136/gut.2009.178665; main text, Table 4 and Supplementary Table 4",
            "Arijs et al. 2009, Table 4; supplementary table listing combined-cohort LIMMA results",
            "Top five known genes from combined-cohort LIMMA analysis; TNFRSF11B, STC1, PTGS2, IL13RA2, IL11",
            "Yes; selected using infliximab response outcomes",
            "Original classifier used PAM on expression; project comparator is an unweighted mean, not the published classifier",
            "GSE14580 and GSE12251",
            "GSE14580 overlaps GSE16879; GSE12251 patient IDs overlap ACT1/GSE23597",
        ),
        "Li-5": (
            "verified published five-gene feature panel",
            "Li et al. 2026, JCI Insight, doi:10.1172/jci.insight.198895; Figure 5F and Supporting Data Values",
            "Li et al. 2026, Figure 5F; Supporting Data Values workbook, sheet Fig 5F",
            "Five genes selected from overlap of IL11+ fibroblast DEGs, stromal-M13 and bulk nonresponse-associated genes",
            "Yes; selected with treatment-response labels",
            "Original paper used machine-learning models on five genes; no single universal weight vector; project comparator is unweighted mean",
            "GSE16879, GSE12251, GSE23597 and GSE212849",
            "All four source accessions overlap current project cohorts or patient IDs",
        ),
        "Fibroblast_identity_25": (
            "verified external atlas-derived biological control",
            "GSE214695; first 25 entries of data/reference/sc_ref_markers.json[\\\"Fibroblast\\\"]",
            "data/reference/sc_ref_markers.json, key Fibroblast; GSE214695",
            "First 25 generic fibroblast markers ranked by logFC over next-highest cell group among genes >10 CPM",
            "No treatment outcomes",
            "Unweighted mean of available gene-wise z-scores",
            "GSE214695",
            "Generic fibroblast control; not inflammatory-fibroblast-specific",
        ),
    }
    status, source, source_location, construction, outcome, original, cohorts, overlap = metadata[signature]
    return {
        "signature": signature,
        "status": status,
        "gene_count": gene_count,
        "reference": source,
        "source_location": source_location,
        "construction": construction,
        "outcome_contribution": outcome,
        "original_score_method": original,
        "project_score_method": "Unweighted mean of within-cohort gene z-scores",
        "source_cohorts": cohorts,
        "project_cohort_overlap": overlap,
        "included_in_descriptive_scores": "yes",
        "notes": "Retain the original definition; descriptive validation is not outcome modeling.",
    }


def build_platform_coverage(
    gene_sets: dict[str, list[str]], cohorts: dict[str, dict[str, Any]]
) -> pd.DataFrame:
    representative = {
        "GPL13158": "UNIFI",
        "GPL570": "ACT1",
        "GPL6244": "GSE73661_IFX",
    }
    rows = []
    for platform, cohort_name in representative.items():
        available = set(cohorts[cohort_name]["expression"].index)
        for signature, genes in gene_sets.items():
            present = [gene for gene in genes if gene in available]
            rows.append(
                {
                    "platform": platform,
                    "representative_cohort": cohort_name,
                    "signature": signature,
                    "n_genes_defined": len(genes),
                    "n_genes_mapped": len(present),
                    "coverage_fraction": len(present) / len(genes) if genes else np.nan,
                    "missing_genes": ";".join(gene for gene in genes if gene not in available),
                }
            )
    return pd.DataFrame(rows)


def build_overlap_table(gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    rows = []
    for left, right in combinations(gene_sets, 2):
        a, b = set(gene_sets[left]), set(gene_sets[right])
        shared = sorted(a & b)
        rows.append(
            {
                "signature_1": left,
                "signature_2": right,
                "n_genes_1": len(a),
                "n_genes_2": len(b),
                "shared_gene_count": len(shared),
                "jaccard": len(shared) / len(a | b) if a | b else np.nan,
                "shared_genes": ";".join(shared),
            }
        )
    return pd.DataFrame(rows)


def build_score_correlations(
    gene_sets: dict[str, list[str]], cohorts: dict[str, dict[str, Any]]
) -> pd.DataFrame:
    rows = []
    for cohort in cohorts.values():
        expression = cohort["expression"]
        ids = cohort["sample_ids"]
        zscores = gene_zscores(expression, ids)
        scored = {
            name: score_set(zscores, genes)
            for name, genes in gene_sets.items()
        }
        score_frame = pd.DataFrame(scored, index=ids)
        present_sets = {
            name: [gene for gene in genes if gene in zscores.index]
            for name, genes in gene_sets.items()
        }
        for left, right in combinations(gene_sets, 2):
            pair = score_frame[[left, right]].dropna()
            rho = (
                float(spearmanr(pair[left], pair[right]).statistic)
                if len(pair) >= 3
                and pair[left].nunique() > 1
                and pair[right].nunique() > 1
                else np.nan
            )
            shared = set(gene_sets[left]) & set(gene_sets[right])
            left_unique = [
                gene for gene in present_sets[left] if gene not in shared
            ]
            right_unique = [
                gene for gene in present_sets[right] if gene not in shared
            ]
            unique_rho = np.nan
            unique_n = 0
            if left_unique and right_unique:
                unique_frame = pd.concat(
                    [
                        score_set(zscores, left_unique).rename("left"),
                        score_set(zscores, right_unique).rename("right"),
                    ],
                    axis=1,
                ).dropna()
                unique_n = len(unique_frame)
                if (
                    unique_n >= 3
                    and unique_frame["left"].nunique() > 1
                    and unique_frame["right"].nunique() > 1
                ):
                    unique_rho = float(
                        spearmanr(
                            unique_frame["left"], unique_frame["right"]
                        ).statistic
                    )
            rows.append(
                {
                    "cohort": cohort["name"],
                    "accession": cohort["accession"],
                    "platform": cohort["platform"],
                    "n_samples": len(ids),
                    "signature_1": left,
                    "signature_2": right,
                    "n_genes_1_mapped": len(present_sets[left]),
                    "n_genes_2_mapped": len(present_sets[right]),
                    "n_complete_scores": len(pair),
                    "spearman_rho": rho,
                    "shared_gene_count": len(shared),
                    "n_genes_1_unique_mapped": len(left_unique),
                    "n_genes_2_unique_mapped": len(right_unique),
                    "n_complete_unique_scores": unique_n,
                    "spearman_rho_unique_components": unique_rho,
                }
            )
    return pd.DataFrame(rows)


def reuse_step2_correlations(correlations: pd.DataFrame) -> pd.DataFrame:
    prior_path = ROOT / "manuscript_restructure/phase1_step2/overlap_and_score_concordance.csv"
    prior = pd.read_csv(prior_path)
    cohort_names = {
        "UNIFI": "UNIFI",
        "PURSUIT": "PURSUIT",
        "ACT1": "ACT1",
        "PROgECT": "PROgECT (GSE212849)",
        "Leuven IFX UC baseline": "Leuven IFX UC (GSE16879)",
        "GSE73661_VDZ": "Leuven vedolizumab (GSE73661)",
        "GSE73661_IFX": "Leuven IFX (GSE73661)",
    }
    original_signatures = {"S1", "S2", "S3", "IL11", "Arijs-5", "Li-5"}
    for row_index, row in correlations.iterrows():
        prior_cohort = cohort_names.get(row["cohort"])
        if (
            prior_cohort is None
            or row["signature_1"] not in original_signatures
            or row["signature_2"] not in original_signatures
        ):
            continue
        match = prior[
            prior["cohort"].eq(prior_cohort)
            & prior["signature_1"].eq(row["signature_1"])
            & prior["signature_2"].eq(row["signature_2"])
        ]
        if match.empty:
            continue
        original = match.iloc[0]
        correlations.loc[row_index, "n_complete_scores"] = original["n_pairwise"]
        correlations.loc[row_index, "spearman_rho"] = original["spearman_rho"]
        correlations.loc[row_index, "shared_gene_count"] = original["n_shared_genes"]
        correlations.loc[row_index, "n_genes_1_unique_mapped"] = original[
            "n_unique_genes_1_present"
        ]
        correlations.loc[row_index, "n_genes_2_unique_mapped"] = original[
            "n_unique_genes_2_present"
        ]
        has_unique_components = (
            original["n_unique_genes_1_present"] > 0
            and original["n_unique_genes_2_present"] > 0
        )
        correlations.loc[row_index, "n_complete_unique_scores"] = (
            original["n_pairwise"] if has_unique_components else 0
        )
        correlations.loc[row_index, "spearman_rho_unique_components"] = original[
            "spearman_unique_components"
        ]
    return correlations


def build_celltype_specificity(
    gene_sets: dict[str, list[str]], manifest: pd.DataFrame
) -> pd.DataFrame:
    reference = pd.read_csv(
        ROOT / "data/reference/sc_ref_signature.csv.gz", index_col=0
    )
    log_expression = np.log2(reference.clip(lower=0) + 1)
    gene_z = log_expression.sub(log_expression.mean(axis=1), axis=0).div(
        log_expression.std(axis=1).replace(0, np.nan), axis=0
    )
    cell_counts = pd.read_csv(ROOT / "data/reference/sc_ref_groups.csv").set_index(
        "group"
    )["n_cells"]
    method_map = manifest.set_index("signature")["project_score_method"].to_dict()
    rows = []
    for signature, genes in gene_sets.items():
        present = [gene for gene in genes if gene in gene_z.index]
        for cell_type in gene_z.columns:
            score = (
                float(gene_z.loc[present, cell_type].mean())
                if present
                else np.nan
            )
            rows.append(
                {
                    "signature": signature,
                    "cell_type": cell_type,
                    "mean_gene_z": score,
                    "n_genes_defined": len(genes),
                    "n_genes_in_reference": len(present),
                    "n_cells_pooled": int(cell_counts.loc[cell_type]),
                    "project_scoring_note": method_map.get(signature, ""),
                    "reference_unit": "pooled mean CPM per cell group; not donor-level",
                }
            )
    result = pd.DataFrame(rows)
    result["rank_within_signature"] = result.groupby("signature")[
        "mean_gene_z"
    ].rank(ascending=False, method="min")
    return result


def build_cohort_overlap_audit(
    cohorts: dict[str, dict[str, Any]]
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    gse14580 = pd.read_csv(
        SOURCE_TABLES / "GSE14580_sample_metadata.tsv", sep="\t"
    )
    source_14580_uc = gse14580[
        gse14580["source_name"].str.contains("UC", case=False, na=False)
        & gse14580["source_name"].str.contains("before", case=False, na=False)
    ]
    project_16879 = cohorts["GSE16879"]
    source_ids = set(source_14580_uc["GEO_sample_id"])
    project_ids = set(project_16879["sample_ids"])
    rows.append(
        {
            "literature_sources": "Arijs 2009; Smillie 2019",
            "source_accession": "GSE14580",
            "project_cohort": project_16879["name"],
            "project_accession": project_16879["accession"],
            "source_samples_relevant": len(source_ids),
            "project_samples": len(project_ids),
            "shared_GSMs": len(source_ids & project_ids),
            "shared_patient_ids": "not needed; exact GSM identity",
            "age_sex_fields": "not available in inspected GEO sample metadata",
            "baseline_characteristics": "UC, response and before/after infliximab; no age/sex fields",
            "conclusion": "Same specimens confirmed by shared GSMs",
            "notes": "GSE14580 has 30 total samples (6 controls, 24 UC); this conflicts with Smillie Figure 5F text reporting 20 responders and 27 nonresponders.",
        }
    )

    source_12251 = cohorts["GSE12251"]
    act1 = cohorts["ACT1"]
    patient_12251 = set(source_12251["patient_ids"].dropna().astype(str))
    patient_act1 = set(act1["patient_ids"].dropna().astype(str))
    rows.append(
        {
            "literature_sources": "Arijs 2009; Friedrich 2021; Li 2026",
            "source_accession": "GSE12251",
            "project_cohort": act1["name"],
            "project_accession": act1["accession"],
            "source_samples_relevant": len(source_12251["sample_ids"]),
            "project_samples": len(act1["sample_ids"]),
            "shared_GSMs": len(set(source_12251["sample_ids"]) & set(act1["sample_ids"])),
            "shared_patient_ids": len(patient_12251 & patient_act1),
            "age_sex_fields": "not available in inspected GEO sample metadata",
            "baseline_characteristics": "week-0 biopsies and dose in titles; response fields differ by dataset",
            "conclusion": "Patient overlap confirmed by 22 shared P-number IDs; GSE12251 has 23 biopsies from 22 people",
            "notes": "The project ACT1 analysis uses GSE23597; no exact GSM overlap, but all 22 GSE12251 participant labels recur in GSE23597.",
        }
    )

    for accession, project_name, literature in [
        ("GSE16879", "GSE16879", "Friedrich 2021; Li 2026"),
        ("GSE23597", "ACT1", "Friedrich 2021; Li 2026"),
        ("GSE212849", "PROgECT", "Friedrich 2021; Li 2026"),
    ]:
        project = cohorts[project_name]
        expression, samples = read_series(f"raw/{accession}_series_matrix.txt.gz")
        source_ids = set(samples.index)
        project_ids = set(project["sample_ids"])
        rows.append(
            {
                "literature_sources": literature,
                "source_accession": accession,
                "project_cohort": project["name"],
                "project_accession": project["accession"],
                "source_samples_relevant": len(source_ids),
                "project_samples": len(project_ids),
                "shared_GSMs": len(source_ids & project_ids),
                "shared_patient_ids": "same GEO accession; patient-level identity not separately needed",
                "age_sex_fields": "not consistently available in inspected GEO sample metadata",
                "baseline_characteristics": "same public series; project uses baseline cohort subset",
                "conclusion": "Direct series reuse; not an independent cohort comparison",
                "notes": "Cohort-level signature outcome evidence is not independent of these project datasets.",
            }
        )

    gse73661 = cohorts["GSE73661_IFX"]
    rows.append(
        {
            "literature_sources": "Project cohort overlap check",
            "source_accession": "GSE16879",
            "project_cohort": gse73661["name"],
            "project_accession": gse73661["accession"],
            "source_samples_relevant": len(project_16879["sample_ids"]),
            "project_samples": len(gse73661["sample_ids"]),
            "shared_GSMs": len(set(project_16879["sample_ids"]) & set(gse73661["sample_ids"])),
            "shared_patient_ids": "0 shared exact titles/patient labels",
            "age_sex_fields": "not available",
            "baseline_characteristics": (
                "GSE16879: 24 UC colon biopsies before IFX; response No=16, Yes=8. "
                "GSE73661: 23 colonic biopsies at W0, IFX; Mayo endoscopic subscore 3=19, 2=4."
            ),
            "conclusion": "No direct overlap detected by GSM or title/patient labels",
            "notes": "Age/sex and unique subject identifiers were unavailable, so patient-level non-overlap is not proven.",
        }
    )
    return pd.DataFrame(rows)


def build_literature_inventory(
    gene_sets: dict[str, list[str]],
    gene_table: pd.DataFrame,
    manifest: pd.DataFrame,
) -> pd.DataFrame:
    disease_and_population = {
        "S1": ("UC baseline colonic mucosa", "Project-defined inflammatory-fibroblast mechanism set"),
        "S2": ("Human colon, healthy/UC/Crohn disease", "Atlas-defined inflammatory fibroblasts"),
        "S3": ("UC baseline colonic mucosa", "IAF atlas candidates selected for cross-trial expression coherence"),
        "IL11": ("Human colonic mucosa in IBD/UC", "Single gene; not cell-exclusive in bulk"),
        "Arijs-5": ("Pretreatment UC colon biopsies before infliximab", "Bulk mucosa; not cell-type-specific"),
        "Li-5": ("IBD colon tissue and anti-TNF response cohorts", "IL11-positive fibroblast-associated feature panel"),
        "Fibroblast_identity_25": ("Human colon, healthy/UC/Crohn disease", "Generic fibroblasts; biological specificity control"),
        "Friedrich_M4": ("Bulk IBD mucosal biopsies", "Mixed stromal/myeloid WGCNA module"),
        "Friedrich_M5": ("Bulk IBD mucosal biopsies", "Neutrophil/myeloid-dominant mixed WGCNA module"),
        "Smillie_IAF_bulk_signature": ("Baseline UC colonic biopsies", "Bulk IAF signature; exact genes unavailable"),
        "Smillie_Wang_antiTNF_resistance": ("IBD mucosal anti-TNF response datasets", "Wang resistance signature projected onto cell populations"),
        "Smillie_Wang_antiTNF_sensitivity": ("IBD mucosal anti-TNF response datasets", "Wang sensitivity signature projected onto cell populations"),
    }
    geo_accessions = {
        "S1": "GSE206285; GSE92415; GSE23597",
        "S2": "GSE214695",
        "S3": "GSE206285; GSE92415; GSE23597",
        "IL11": "GSE14580; GSE12251; GSE16879; GSE23597; GSE212849",
        "Arijs-5": "GSE14580; GSE12251",
        "Li-5": "GSE16879; GSE12251; GSE23597; GSE212849",
        "Fibroblast_identity_25": "GSE214695",
        "Friedrich_M4": "GSE166928; GSE16879; GSE12251; GSE23597; GSE212849",
        "Friedrich_M5": "GSE166928; GSE16879; GSE12251; GSE23597; GSE212849",
        "Smillie_IAF_bulk_signature": "GSE14580",
        "Smillie_Wang_antiTNF_resistance": "not recovered",
        "Smillie_Wang_antiTNF_sensitivity": "not recovered",
    }
    context = {
        "S1": "The project gene_sets.json comment says literature-informed; no gene-level inclusion rationale or paper citation is attached.",
        "S2": "First 25 IAF markers ranked by log fold-change over the next-highest cell group, among genes expressed above 10 CPM.",
        "S3": "32 IAF candidates with item-rest r >= 0.5 in baseline UNIFI, PURSUIT and ACT1.",
        "IL11": "Single-gene marker/effector used as an illustrative comparator; not a multigene IAF signature.",
        "Arijs-5": "Top five known genes from the combined-cohort LIMMA responder/nonresponder analysis; PAM classifier, not a five-gene mean score.",
        "Li-5": "Five-feature panel selected from overlap of IL11-positive fibroblast DEGs, stromal-M13 and bulk nonresponse-associated genes.",
        "Fibroblast_identity_25": "First 25 generic fibroblast markers from the same external atlas ranking method as S2.",
        "Friedrich_M4": "Bulk co-expression module; membership derived by WGCNA, response association tested downstream.",
        "Friedrich_M5": "Bulk co-expression module; membership derived by WGCNA, response association tested downstream.",
        "Smillie_IAF_bulk_signature": "Exact gene list and scoring rule were not recovered from accessible article text, supplementary files or public code inspected.",
        "Smillie_Wang_antiTNF_resistance": "Meta-analysis-derived anti-TNF resistance set cited by Smillie; exact genes and source cohort accessions unavailable.",
        "Smillie_Wang_antiTNF_sensitivity": "Meta-analysis-derived anti-TNF sensitivity set cited by Smillie; exact genes and source cohort accessions unavailable.",
    }
    independence = {
        "S1": "Uncertain; the exact file date precedes located outcome outputs, but timestamps do not establish decision chronology.",
        "S2": "Yes; constructed from external GSE214695 atlas markers without trial response labels.",
        "S3": "Outcome-label blind, but trial baseline expression from UNIFI, PURSUIT and ACT1 contributed to selection.",
        "IL11": "Not a multigene signature construction; the project feature is the measured single gene.",
        "Arijs-5": "No; genes were selected from responder/nonresponder differential expression.",
        "Li-5": "No; treatment-response data contributed to feature selection.",
        "Fibroblast_identity_25": "Yes; generic fibroblast markers were ranked in the external atlas.",
        "Friedrich_M4": "Module membership was expression-co-variation-derived; response was evaluated downstream.",
        "Friedrich_M5": "Module membership was expression-co-variation-derived; response was evaluated downstream.",
        "Smillie_IAF_bulk_signature": "Unknown; exact construction and chronology were not recovered.",
        "Smillie_Wang_antiTNF_resistance": "No; source was an anti-TNF response meta-analysis.",
        "Smillie_Wang_antiTNF_sensitivity": "No; source was an anti-TNF response meta-analysis.",
    }
    doi_by_signature = {
        "S2": "10.1038/s41467-023-40156-6",
        "IL11": "10.1016/j.cell.2019.06.029; 10.1172/jci.insight.198895; 10.1136/gut.2009.178665",
        "Arijs-5": "10.1136/gut.2009.178665",
        "Li-5": "10.1172/jci.insight.198895",
        "Fibroblast_identity_25": "10.1038/s41467-023-40156-6",
        "Friedrich_M4": "10.1038/s41591-021-01520-5",
        "Friedrich_M5": "10.1038/s41591-021-01520-5",
        "Smillie_IAF_bulk_signature": "10.1016/j.cell.2019.06.029",
        "Smillie_Wang_antiTNF_resistance": "not recovered",
        "Smillie_Wang_antiTNF_sensitivity": "not recovered",
    }
    manifest_by_signature = manifest.set_index("signature")
    rows = []
    for signature, source in manifest_by_signature.iterrows():
        genes = gene_sets.get(signature, [])
        per_gene = gene_table[gene_table["signature"].eq(signature)]
        if signature.startswith("Thomas_UC_"):
            direction = "; ".join(
                f"{row.gene}:{row.source_direction} ({row.source_effect:.3g})"
                for row in per_gene.itertuples()
            )
            disease, population = (
                "Baseline UC colonic biopsies in the TAURUS-IBD adalimumab atlas",
                signature.removeprefix("Thomas_UC_"),
            )
            rationale = (
                "Source Supplementary Table 7 rows for this cell state passing "
                "|coefficient| > 0.25 and BH-adjusted p < 0.05; not a published composite score."
            )
            geo = "No shared bulk GEO accession verified"
        else:
            disease, population = disease_and_population.get(signature, ("", ""))
            rationale = context.get(signature, source["construction"])
            geo = geo_accessions.get(signature, source["source_cohorts"])
            if signature == "Arijs-5":
                direction = "All five genes higher in nonresponders in combined-cohort differential expression; no linear-score weights."
            elif signature.startswith("Smillie_Wang_"):
                direction = (
                    "Resistance-associated; direction is inherent in set label."
                    if signature.endswith("resistance")
                    else "Sensitivity-associated; direction is inherent in set label."
                )
            elif signature == "Smillie_IAF_bulk_signature":
                direction = "Not recoverable."
            else:
                direction = "No gene-level direction or weights; see verified_signature_gene_lists.csv for per-gene source values."

        reference = str(source["reference"])
        if signature.startswith("Thomas_UC_"):
            publication = "Thomas et al. 2024, Nature Immunology"
            doi = "10.1038/s41590-024-01994-8"
        elif signature.startswith("Friedrich_"):
            publication = "Friedrich et al. 2021, Nature Medicine"
            doi = doi_by_signature[signature]
        elif signature.startswith("Smillie_Wang_"):
            publication = "Wang et al. 2016, cited in Smillie et al. 2019"
            doi = "not recovered"
        elif signature in {"S1", "S3"}:
            publication = "Project-derived definition; no defining publication identified"
            doi = "not applicable"
        else:
            publication = reference
            doi = doi_by_signature.get(signature, "not applicable")

        rows.append(
            {
                "signature": signature,
                "publication_or_origin": publication,
                "doi": doi,
                "source_location": source["source_location"],
                "exact_gene_list": ";".join(genes),
                "gene_count": len(genes) if genes else source["gene_count"],
                "gene_direction_and_weights": direction,
                "original_scoring_method": source["original_score_method"],
                "project_descriptive_score": source["project_score_method"],
                "disease_and_tissue": disease,
                "cell_population": population,
                "biological_rationale_and_construction": rationale,
                "outcome_independent_construction": independence.get(
                    signature,
                    "Outcome-associated baseline DE; not a published composite score."
                    if signature.startswith("Thomas_UC_")
                    else source["outcome_contribution"],
                ),
                "treatment_response_used_for_selection": source["outcome_contribution"],
                "discovery_validation_cohorts": source["source_cohorts"],
                "geo_accessions": geo,
                "overlap_with_project_cohorts": source["project_cohort_overlap"],
                "direct_source_verification": source["status"],
                "notes": source["notes"],
            }
        )
    return pd.DataFrame(rows)


def build_s1_gene_support(gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    evidence = {
        "IL11": (
            "S2 atlas IAF markers; Arijs-5; Li-5; Smillie article text names IL11 as an illustrative IAF marker; Li 2026 concerns IL11-positive fibroblasts.",
            "IAF-associated marker and secreted inflammatory/fibrotic effector candidate.",
            "Garrido-Trigo 2023 GSE214695; Arijs et al. 2009 Table 4; Li et al. 2026 Figure 5F; Smillie et al. 2019 Figure 5.",
            "The exact S1 combination was not found. Literature support is retrospective and does not establish why IL11 was included in S1.",
        ),
        "IL13RA2": (
            "S2 atlas IAF markers; Arijs-5; Li-5; Smillie article text names IL13RA2 as an illustrative IAF marker.",
            "Atlas-supported IAF-associated marker and IL-13 receptor; not cell-exclusive in bulk tissue.",
            "Garrido-Trigo 2023 GSE214695; Arijs et al. 2009 Table 4; Li et al. 2026 Figure 5F; Smillie et al. 2019 Figure 5.",
            "The exact S1 combination was not found; no source states that IL13RA2 was selected for the project set.",
        ),
        "TNFRSF11B": (
            "S2 atlas IAF markers; Arijs-5; Li-5; Smillie article text names TNFRSF11B as an illustrative IAF marker.",
            "Atlas-supported IAF-associated marker and immune-modulatory osteoprotegerin gene; not IAF-exclusive.",
            "Garrido-Trigo 2023 GSE214695; Arijs et al. 2009 Table 4; Li et al. 2026 Figure 5F; Smillie et al. 2019 Figure 5.",
            "The exact S1 combination was not found; overlap with outcome-derived panels is retrospective context only.",
        ),
        "PDPN": (
            "Friedrich et al. 2021 M5 module membership; no direct IAF-specific evidence in the assessed signature sources.",
            "Broad stromal/fibroblast-associated surface marker; IAF specificity is not demonstrated by M5 membership.",
            "Friedrich et al. 2021 Supplementary Table 1 (MOESM3), M5.",
            "No traceable source for selection into S1 was found; module membership is not proof of an IAF role.",
        ),
        "FAP": (
            "Friedrich et al. 2021 M4 module membership; broadly associated with activated fibroblasts.",
            "Fibroblast activation-associated marker; not specific to IAFs.",
            "Friedrich et al. 2021 Supplementary Table 1 (MOESM3), M4.",
            "No traceable S1 gene-selection rationale was found; module membership is not a gene-specific causal result.",
        ),
        "IL24": (
            "S2 atlas IAF marker list; no separate response panel in verified sources.",
            "Atlas-supported IAF-associated inflammatory cytokine/effector candidate.",
            "Garrido-Trigo 2023 GSE214695; data/reference/sc_ref_markers.json.",
            "Exact S1 inclusion rationale is undocumented; atlas membership is retrospective context.",
        ),
        "CXCL6": (
            "S2 atlas IAF marker list and Friedrich M5 module membership.",
            "Atlas-supported IAF-associated chemokine/effector; also occurs in a mixed neutrophil/myeloid module.",
            "Garrido-Trigo 2023 GSE214695; Friedrich et al. 2021 Supplementary Table 1 (MOESM3), M5.",
            "Exact S1 inclusion rationale is undocumented; membership in a mixed module cautions against cell-specific claims.",
        ),
        "IL1R1": (
            "No direct support in the exact verified S2, Arijs-5, Li-5, Friedrich M4/M5 or Thomas baseline lists inspected.",
            "Inflammatory signaling receptor; specific IAF-marker status was not verified.",
            "No traceable signature-table source located.",
            "Biological plausibility is not provenance; selection into S1 remains unexplained.",
        ),
        "MMP3": (
            "S2 atlas IAF marker list and Friedrich M5 module membership.",
            "Atlas-supported IAF-associated matrix-remodeling effector; also occurs in a mixed neutrophil/myeloid module.",
            "Garrido-Trigo 2023 GSE214695; Friedrich et al. 2021 Supplementary Table 1 (MOESM3), M5.",
            "Exact S1 inclusion rationale is undocumented; M5 membership does not establish IAF specificity.",
        ),
        "TNFAIP6": (
            "No direct support in the exact verified S2, Arijs-5, Li-5, Friedrich M4/M5 or Thomas baseline lists inspected.",
            "IAF-specific classification was not verified from retrieved sources.",
            "No traceable signature-table source located.",
            "Do not infer original rationale from gene name or retrospective biological plausibility.",
        ),
    }
    rows = []
    for rank, gene in enumerate(gene_sets["S1"], start=1):
        support, classification, source, limits = evidence[gene]
        rows.append(
            {
                "gene": gene,
                "S1_rank": rank,
                "traceable_literature_or_atlas_support": support,
                "marker_or_effector_assessment": classification,
                "source_location": source,
                "exact_10_gene_combination_found": "no",
                "historical_selection_rationale": "not documented in located project files",
                "interpretive_limit": limits,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gene_sets, gene_table, manifest = load_signature_sets()
    cohorts = load_cohorts()

    coverage = build_platform_coverage(gene_sets, cohorts)
    overlap = build_overlap_table(gene_sets)
    correlations = reuse_step2_correlations(
        build_score_correlations(gene_sets, cohorts)
    )
    specificity = build_celltype_specificity(gene_sets, manifest)
    cohort_audit = build_cohort_overlap_audit(cohorts)
    literature_inventory = build_literature_inventory(gene_sets, gene_table, manifest)
    s1_gene_support = build_s1_gene_support(gene_sets)

    gene_table.to_csv(OUT / "verified_signature_gene_lists.csv", index=False)
    manifest.to_csv(OUT / "signature_source_manifest.csv", index=False)
    literature_inventory.to_csv(OUT / "literature_signature_inventory.csv", index=False)
    s1_gene_support.to_csv(OUT / "S1_gene_literature_support.csv", index=False)
    coverage.to_csv(OUT / "extended_platform_coverage.csv", index=False)
    overlap.to_csv(OUT / "extended_gene_overlap.csv", index=False)
    correlations.to_csv(OUT / "extended_score_correlations.csv", index=False)
    specificity.to_csv(OUT / "extended_celltype_specificity.csv", index=False)
    cohort_audit.to_csv(OUT / "cohort_overlap_audit.csv", index=False)

    run_log = [
        "Phase 1 Step 2B descriptive signature validation",
        "No treatment outcome models were fit.",
        "No response labels were used for expression standardization or score correlations.",
        "RCT cohorts include only randomized drug/placebo baseline samples, matching Step 2 cohort definitions.",
        "All cohort correlations are computed within cohort; no expression pooling across platforms.",
        "Original Step 2 pairwise and non-overlap correlations for six existing signatures are reused where available.",
        "Gene-wise z-scores are standardized across all selected baseline samples in each cohort.",
        "Signature score for technical comparison is the unweighted mean of available gene z-scores.",
        "Friedrich M4/M5 scores are exploratory means and are not the published WGCNA eigengene.",
        "Thomas cell-state DEG sets are exact source-table subsets; their mean scores are descriptive and not published composite scores.",
        "Cell-type specificity uses pooled GSE214695 mean CPM by cell group; no donor-level inference.",
        f"Scored gene sets: {len(gene_sets)}.",
        f"Gene-set overlap rows: {len(overlap)}.",
        f"Within-cohort correlation rows: {len(correlations)}.",
        "Cohorts: "
        + "; ".join(
            f"{c['name']} ({c['accession']}, {len(c['sample_ids'])} samples)"
            for c in cohorts.values()
        ),
        "Source workbooks retained in source_tables/ under their source CC BY 4.0 licenses.",
    ]
    (OUT / "run_log.txt").write_text("\n".join(run_log) + "\n")

    print("\n".join(run_log))
    print("Wrote Step 2B tables to", OUT)


if __name__ == "__main__":
    main()
