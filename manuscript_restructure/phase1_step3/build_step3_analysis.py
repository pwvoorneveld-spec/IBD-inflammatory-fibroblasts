"""Reproduce the Phase 1 Step 3 baseline severity analysis and vector figures."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from matplotlib.lines import Line2D
from statsmodels.nonparametric.smoothers_lowess import lowess
from statsmodels.stats.outliers_influence import variance_inflation_factor


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261210
BOOTSTRAPS = 800
Z95 = stats.norm.ppf(0.975)
COHORTS = ["UNIFI", "PURSUIT", "ACT1"]
REPRESENTATIVE = ["S2", "S1", "Li-5", "Fibroblast_identity_25"]
SIGNATURES_CSV = (
    ROOT
    / "manuscript_restructure/phase1_step2b/verified_signature_gene_lists.csv"
)

matplotlib.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    }
)

with (ROOT / "scripts/gene_sets.json").open(encoding="utf-8") as handle:
    mechanism_sets = json.load(handle)
mechanism_sets = {
    name: genes for name, genes in mechanism_sets.items() if not name.startswith("_")
}
signature_membership = pd.read_csv(SIGNATURES_CSV)
signature_genes = {
    name: list(dict.fromkeys(group["gene"].dropna().astype(str)))
    for name, group in signature_membership.groupby("signature", sort=False)
}
signature_order = list(signature_genes)
signature_names = set(signature_order)
assert {"S1", "S2", "S3", "Li-5", "Fibroblast_identity_25"}.issubset(
    signature_names
)

INFLAMMATION_20 = list(mechanism_sets["INFLAMMATION"])
INFLAMMATION_REMOVED = ["MMP1", "MMP3", "CHI3L1"]
INFL_NOFIB_17 = [
    gene for gene in INFLAMMATION_20 if gene not in INFLAMMATION_REMOVED
]
EPITHELIAL_10 = list(mechanism_sets["EPITHELIAL_DIFFERENTIATION"])

MEASURE_LABELS = {
    "Mayo_total_recorded": "Recorded Mayo score",
    "Neutrophils_LP_grade": "Lamina propria neutrophil grade",
    "Neutrophils_Epithelial_grade": "Epithelial neutrophil grade",
    "CRP_log10": "log10(CRP)",
    "Calprotectin_log10": "log10(calprotectin)",
    "Molecular_inflammation_17": "17-gene inflammation score",
    "Molecular_inflammation_20": "20-gene inflammation score",
    "Epithelial_differentiation_10": "Epithelial differentiation score",
}
MEASURE_FAMILIES = {
    "Mayo_total_recorded": "clinical",
    "Neutrophils_LP_grade": "histology",
    "Neutrophils_Epithelial_grade": "histology",
    "CRP_log10": "biochemical",
    "Calprotectin_log10": "biochemical",
    "Molecular_inflammation_17": "molecular_inflammation",
    "Molecular_inflammation_20": "molecular_inflammation",
    "Epithelial_differentiation_10": "epithelial_differentiation",
}
DISPLAY_MEASURES = list(MEASURE_LABELS)
COLORS = {
    "S2": "#0072B2",
    "S1": "#D55E00",
    "Li-5": "#009E73",
    "Fibroblast_identity_25": "#CC79A7",
}
SHORT_NAMES = {
    "Fibroblast_identity_25": "Fibroblast identity",
    "Thomas_UC_ABCA8pos_WNT2Bpos_FOShi_fibroblast": "Thomas ABCA8/WNT2B FOShi",
    "Thomas_UC_ABCA8pos_WNT2Bpos_FOSlo_fibroblast": "Thomas ABCA8/WNT2B FOSlo",
    "Thomas_UC_C3hi_CCL19pos_fibroblast": "Thomas C3hi/CCL19",
    "Thomas_UC_C3hi_RSPO3pos_fibroblast": "Thomas C3hi/RSPO3",
    "Thomas_UC_Myofibroblast": "Thomas myofibroblast",
    "Thomas_UC_SOX6pos_POSTNpos_fibroblast": "Thomas SOX6/POSTN",
    "Thomas_UC_THY1pos_FAPpos_PDPNpos_fibroblast": "Thomas THY1/FAP/PDPN",
    "Friedrich_M4": "Friedrich M4",
    "Friedrich_M5": "Friedrich M5",
}


def mean_gene_score(zscores: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, list[str]]:
    present = [gene for gene in genes if gene in zscores.index]
    if not present:
        return pd.Series(np.nan, index=zscores.columns, dtype=float), present
    return zscores.loc[present].mean(axis=0), present


def rho_summary(x: pd.Series, y: pd.Series) -> dict[str, float | int]:
    pair = pd.concat(
        [pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")],
        axis=1,
    ).dropna()
    n = len(pair)
    if n < 4 or pair.iloc[:, 0].nunique() < 2 or pair.iloc[:, 1].nunique() < 2:
        return {
            "n": n,
            "rho": np.nan,
            "ci_low": np.nan,
            "ci_high": np.nan,
            "p_value": np.nan,
        }
    rho, p_value = stats.spearmanr(pair.iloc[:, 0], pair.iloc[:, 1])
    clipped = float(np.clip(rho, -0.999999999, 0.999999999))
    se_z = np.sqrt((1 + clipped**2 / 2) / (n - 3))
    return {
        "n": n,
        "rho": float(rho),
        "ci_low": float(np.tanh(np.arctanh(clipped) - Z95 * se_z)),
        "ci_high": float(np.tanh(np.arctanh(clipped) + Z95 * se_z)),
        "p_value": float(p_value),
    }


def zscore(series: pd.Series) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce")
    sd = values.std(ddof=1)
    if not np.isfinite(sd) or sd == 0:
        return pd.Series(np.nan, index=values.index)
    return (values - values.mean()) / sd


def load_cohort(trial: str) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, list[str]]]:
    expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    metadata = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    metadata = metadata[metadata["arm"].isin(["drug", "placebo"])].copy()
    expression = expression.loc[:, metadata.index]
    if metadata["patient"].isna().any() or metadata["patient"].nunique() != len(metadata):
        raise ValueError(f"{trial} baseline randomized rows are not unique patients")
    if expression.index.duplicated().any():
        raise ValueError(f"{trial} expression matrix has duplicated gene symbols")

    zscores = expression.sub(expression.mean(axis=1), axis=0).div(
        expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0
    )
    coverage: dict[str, list[str]] = {}
    score_table = pd.DataFrame(index=metadata.index)
    for signature, genes in signature_genes.items():
        score, present = mean_gene_score(zscores, genes)
        coverage[signature] = present
        score_table[signature] = score

    infl20, coverage["INFLAMMATION_20"] = mean_gene_score(
        zscores, INFLAMMATION_20
    )
    infl17, coverage["INFL_NOFIB_17"] = mean_gene_score(zscores, INFL_NOFIB_17)
    epithelial, coverage["EPITHELIAL_DIFFERENTIATION_10"] = mean_gene_score(
        zscores, EPITHELIAL_10
    )
    score_table["INFLAMMATION_20"] = infl20
    score_table["INFL_NOFIB_17"] = infl17
    score_table["EPITHELIAL_DIFFERENTIATION_10"] = epithelial

    data = metadata.join(score_table)
    data["Mayo_total_recorded"] = pd.to_numeric(data["mayo"], errors="coerce")
    data["Neutrophils_LP_grade"] = pd.to_numeric(
        data["Neutrophils_LP"], errors="coerce"
    )
    data["Neutrophils_Epithelial_grade"] = pd.to_numeric(
        data["Neutrophils_Epithelium"], errors="coerce"
    )
    data["CRP_log10"] = np.log10(pd.to_numeric(data["CRP"], errors="coerce"))
    data["Calprotectin_log10"] = np.log10(
        pd.to_numeric(data["Calprotectin"], errors="coerce")
    )
    data["Molecular_inflammation_17"] = data["INFL_NOFIB_17"]
    data["Molecular_inflammation_20"] = data["INFLAMMATION_20"]
    data["Epithelial_differentiation_10"] = data[
        "EPITHELIAL_DIFFERENTIATION_10"
    ]
    return data, zscores, coverage


cohorts: dict[str, pd.DataFrame] = {}
gene_zscores: dict[str, pd.DataFrame] = {}
gene_coverage: dict[str, dict[str, list[str]]] = {}
for cohort_name in COHORTS:
    cohorts[cohort_name], gene_zscores[cohort_name], gene_coverage[cohort_name] = (
        load_cohort(cohort_name)
    )


def family_for(signature: str) -> str:
    if signature.startswith("Thomas_UC_"):
        return "Thomas cell-state DE list (unsigned exploratory mean-z)"
    if signature.startswith("Friedrich_"):
        return "Friedrich WGCNA membership (mean-z adaptation)"
    if signature in {"Arijs-5", "Li-5"}:
        return "Published response-associated gene panel (mean-z adaptation)"
    if signature == "Fibroblast_identity_25":
        return "External atlas fibroblast-identity control"
    if signature == "S2":
        return "External IAF atlas markers"
    if signature == "S3":
        return "Response-blind trial-baseline core"
    if signature == "S1":
        return "Historical project mechanism set"
    if signature == "IL11":
        return "Single-gene marker"
    return "Verified Step 2B definition"


coverage_rows = []
for cohort_name in COHORTS:
    data = cohorts[cohort_name]
    for signature, genes in signature_genes.items():
        present = gene_coverage[cohort_name][signature]
        coverage_rows.append(
            {
                "cohort": cohort_name,
                "n_patients": len(data),
                "signature": signature,
                "signature_family": family_for(signature),
                "n_genes_defined": len(genes),
                "n_genes_measured": len(present),
                "coverage_fraction": len(present) / len(genes) if genes else np.nan,
                "missing_genes": ";".join(g for g in genes if g not in present),
            }
        )
pd.DataFrame(coverage_rows).to_csv(
    OUT / "severity_signature_coverage.csv", index=False
)


def describe_values(series: pd.Series) -> dict[str, object]:
    values = pd.to_numeric(series, errors="coerce").dropna()
    if values.empty:
        return {
            "n_observed": 0,
            "n_missing": len(series),
            "n_unique": 0,
            "minimum": np.nan,
            "q1": np.nan,
            "median": np.nan,
            "q3": np.nan,
            "maximum": np.nan,
            "observed_levels": "",
        }
    q = values.quantile([0.25, 0.5, 0.75])
    counts = values.value_counts().sort_index()
    levels = ";".join(f"{key:g}:{value}" for key, value in counts.items())
    return {
        "n_observed": int(values.notna().sum()),
        "n_missing": int(len(series) - values.notna().sum()),
        "n_unique": int(values.nunique()),
        "minimum": float(values.min()),
        "q1": float(q.loc[0.25]),
        "median": float(q.loc[0.5]),
        "q3": float(q.loc[0.75]),
        "maximum": float(values.max()),
        "observed_levels": levels,
    }


severity_field_specs = [
    (
        "Mayo_total_recorded",
        "Recorded Mayo score",
        "mayo / source fields Mayo_score or mayo score",
        "Aggregate Mayo field as deposited. Observed maximum 12 is consistent with full Mayo; source metadata do not explicitly distinguish total from partial or provide components.",
        "score points; component definition not independently documented",
        "Available only in UNIFI and PURSUIT",
        "Use as recorded; do not reconstruct components.",
    ),
    (
        "Mayo_components",
        "Individual Mayo components",
        "not present in locked-cohort sample tables",
        "Stool frequency, rectal bleeding, physician global assessment, and their component subscores were not separately deposited in the reviewed locked cohorts.",
        "not applicable",
        "Not separately available",
        "No partial Mayo or component score reconstructed.",
    ),
    (
        "Mayo_endoscopic_subscore",
        "Mayo endoscopic subscore",
        "not present in locked-cohort sample tables",
        "No baseline endoscopic Mayo subscore was found in UNIFI, PURSUIT, or ACT1 metadata.",
        "not applicable",
        "Not available in locked cohorts",
        "Not imported from treated-only GSE73661.",
    ),
    (
        "Histological_inflammation",
        "Overall histological inflammation score",
        "not present in locked-cohort sample tables",
        "No global histology score was present; only the two UNIFI ordinal neutrophil grades below were available.",
        "not applicable",
        "Not available as a global score",
        "Do not treat individual grades as a validated composite histology score.",
    ),
    (
        "Neutrophils_LP_grade",
        "Lamina propria neutrophil grade",
        "UNIFI Field[Neutrophils_LP]",
        "Imported 0-3 ordinal grade; exact histology rubric and codebook not present in the local source metadata.",
        "ordinal grade 0-3",
        "UNIFI only",
        "scripts/18_fibroblast_characteristics.py flagged a possible coding issue; retained as raw ordinal field and treated as exploratory.",
    ),
    (
        "Neutrophils_Epithelial_grade",
        "Epithelial neutrophil grade",
        "UNIFI Field[Neutrophils_Epithelium]",
        "Imported 0-3 ordinal grade; exact histology rubric and codebook not present in the local source metadata.",
        "ordinal grade 0-3",
        "UNIFI only",
        "Same 57 missing records as lamina propria grade; rubric not independently verified.",
    ),
    (
        "CRP",
        "C-reactive protein",
        "UNIFI Field[CRP]",
        "Baseline CRP concentration as deposited.",
        "unit not specified in field metadata",
        "UNIFI only",
        "Positive and right-skewed; log10 used for plots and regressions.",
    ),
    (
        "Calprotectin",
        "Calprotectin",
        "UNIFI Field[Calprotectin]",
        "Baseline calprotectin as deposited; stool specimen is not stated in the field label.",
        "unit not specified in field metadata",
        "UNIFI only",
        "Positive and right-skewed; log10 used for plots and regressions.",
    ),
    (
        "INFL_NOFIB_17",
        "Fibroblast-free molecular inflammation score",
        "scripts/gene_sets.json INFLAMMATION minus MMP1, MMP3, CHI3L1",
        "Unweighted mean of gene-wise z-scores across the 17 retained genes; z reference is all randomized baseline UC patients within cohort.",
        "dimensionless mean gene z-score",
        "All three cohorts",
        "Primary molecular-inflammation severity measure; no response data used in scoring.",
    ),
    (
        "INFLAMMATION_20",
        "Original 20-gene inflammation score",
        "scripts/gene_sets.json INFLAMMATION",
        "Unweighted mean of gene-wise z-scores across 20 genes; sensitivity only because it shares genes with fibroblast signatures.",
        "dimensionless mean gene z-score",
        "All three cohorts",
        "Not the fibroblast-free score; shown to quantify overlap sensitivity.",
    ),
    (
        "EPITHELIAL_DIFFERENTIATION_10",
        "Epithelial differentiation score",
        "scripts/gene_sets.json EPITHELIAL_DIFFERENTIATION",
        "Unweighted mean of gene-wise z-scores across 10 genes.",
        "dimensionless mean gene z-score",
        "All three cohorts",
        "Identity/differentiation proxy, not a direct epithelial integrity or barrier-function assay.",
    ),
]

metadata_rows = []
missingness_rows = []
for cohort_name, data in cohorts.items():
    n_total = len(data)
    for key, label, source, definition, unit, status, note in severity_field_specs:
        if key in data.columns:
            values = data[key]
            summary = describe_values(values)
            availability = (
                "measured"
                if summary["n_observed"] > 0
                else "not deposited or not linked"
            )
        else:
            values = pd.Series(np.nan, index=data.index)
            summary = describe_values(values)
            availability = "not separately deposited"
        score_key = key if key in signature_names else None
        n_defined = np.nan
        n_measured = np.nan
        if key == "INFL_NOFIB_17":
            n_defined = len(INFL_NOFIB_17)
            n_measured = len(gene_coverage[cohort_name]["INFL_NOFIB_17"])
        elif key == "INFLAMMATION_20":
            n_defined = len(INFLAMMATION_20)
            n_measured = len(gene_coverage[cohort_name]["INFLAMMATION_20"])
        elif key == "EPITHELIAL_DIFFERENTIATION_10":
            n_defined = len(EPITHELIAL_10)
            n_measured = len(
                gene_coverage[cohort_name]["EPITHELIAL_DIFFERENTIATION_10"]
            )
        metadata_rows.append(
            {
                "cohort": cohort_name,
                "measure": key,
                "measure_label": label,
                "source_field_or_definition": source,
                "definition": definition,
                "unit": unit,
                "availability": availability,
                "n_patients": n_total,
                "n_observed": summary["n_observed"],
                "n_missing": summary["n_missing"]
                if availability == "measured"
                else np.nan,
                "minimum": summary["minimum"],
                "q1": summary["q1"],
                "median": summary["median"],
                "q3": summary["q3"],
                "maximum": summary["maximum"],
                "observed_levels": summary["observed_levels"],
                "n_genes_defined": n_defined,
                "n_genes_measured": n_measured,
                "notes": note,
            }
        )

    for measure in [
        "Mayo_total_recorded",
        "Neutrophils_LP_grade",
        "Neutrophils_Epithelial_grade",
        "CRP",
        "Calprotectin",
        "CRP_log10",
        "Calprotectin_log10",
        "INFL_NOFIB_17",
        "INFLAMMATION_20",
        "EPITHELIAL_DIFFERENTIATION_10",
    ]:
        values = data[measure] if measure in data else pd.Series(np.nan, index=data.index)
        summary = describe_values(values)
        availability = "available" if summary["n_observed"] > 0 else "not deposited or not linked"
        missingness_rows.append(
            {
                "cohort": cohort_name,
                "measure": measure,
                "availability": availability,
                "n_patients": n_total,
                **summary,
                "missing_fraction": summary["n_missing"] / n_total,
            }
        )

pd.DataFrame(metadata_rows).to_csv(
    OUT / "severity_metadata_inventory.csv", index=False
)
pd.DataFrame(missingness_rows).to_csv(OUT / "severity_missingness.csv", index=False)


correlation_rows = []
for cohort_name, data in cohorts.items():
    for signature in signature_order:
        for measure in DISPLAY_MEASURES:
            summary = rho_summary(data[signature], data[measure])
            correlation_rows.append(
                {
                    "cohort": cohort_name,
                    "n_cohort_patients": len(data),
                    "signature": signature,
                    "signature_family": family_for(signature),
                    "n_signature_genes_defined": len(signature_genes[signature]),
                    "n_signature_genes_measured": len(
                        gene_coverage[cohort_name][signature]
                    ),
                    "coverage_fraction": len(gene_coverage[cohort_name][signature])
                    / len(signature_genes[signature]),
                    "severity_measure": measure,
                    "severity_label": MEASURE_LABELS[measure],
                    "test_family": MEASURE_FAMILIES[measure],
                    **summary,
                    "ci_method": "Bonett-Wright Fisher-z approximation for Spearman rho",
                }
            )
correlations = pd.DataFrame(correlation_rows)
correlations["fdr_bh"] = np.nan
for _, indices in correlations.groupby(["cohort", "test_family"]).groups.items():
    pvalues = correlations.loc[indices, "p_value"]
    valid = pvalues.notna()
    if valid.any():
        correlations.loc[pvalues.index[valid], "fdr_bh"] = stats.false_discovery_control(
            pvalues.loc[valid].to_numpy(), method="bh"
        )
correlations.to_csv(OUT / "signature_severity_correlations.csv", index=False)


overlap_rows = []
for signature, genes in signature_genes.items():
    gene_set = set(genes)
    overlap20 = sorted(gene_set & set(INFLAMMATION_20))
    overlap17 = sorted(gene_set & set(INFL_NOFIB_17))
    row: dict[str, object] = {
        "signature": signature,
        "signature_family": family_for(signature),
        "n_signature_genes": len(gene_set),
        "n_overlap_inflammation20": len(overlap20),
        "jaccard_inflammation20": len(overlap20)
        / len(gene_set | set(INFLAMMATION_20)),
        "shared_inflammation20_genes": ";".join(overlap20),
        "n_overlap_infl_nofib17": len(overlap17),
        "jaccard_infl_nofib17": len(overlap17)
        / len(gene_set | set(INFL_NOFIB_17)),
        "shared_infl_nofib17_genes": ";".join(overlap17),
    }
    for cohort_name in COHORTS:
        row[f"{cohort_name}_signature_coverage"] = (
            f"{len(gene_coverage[cohort_name][signature])}/{len(gene_set)}"
        )
        row[f"{cohort_name}_infl17_coverage"] = (
            f"{len(gene_coverage[cohort_name]['INFL_NOFIB_17'])}/{len(INFL_NOFIB_17)}"
        )
    overlap_rows.append(row)
overlap_table = pd.DataFrame(overlap_rows)
overlap_table.to_csv(OUT / "molecular_inflammation_overlap.csv", index=False)


nonoverlap_rows = []
target_sets = {
    "INFL_NOFIB_17": INFL_NOFIB_17,
    "INFLAMMATION_20": INFLAMMATION_20,
    "EPITHELIAL_DIFFERENTIATION_10": EPITHELIAL_10,
}
target_measure = {
    "INFL_NOFIB_17": "Molecular_inflammation_17",
    "INFLAMMATION_20": "Molecular_inflammation_20",
    "EPITHELIAL_DIFFERENTIATION_10": "Epithelial_differentiation_10",
}
for cohort_name in COHORTS:
    z = gene_zscores[cohort_name]
    data = cohorts[cohort_name]
    for signature in signature_order:
        defined = set(signature_genes[signature])
        for target, target_genes in target_sets.items():
            shared = sorted(defined & set(target_genes))
            left_genes = [g for g in signature_genes[signature] if g not in shared and g in z.index]
            right_genes = [g for g in target_genes if g not in shared and g in z.index]
            left_score, _ = mean_gene_score(z, left_genes)
            right_score, _ = mean_gene_score(z, right_genes)
            summary = rho_summary(left_score, right_score)
            full_measure = target_measure[target]
            full_corr = correlations[
                (correlations["cohort"] == cohort_name)
                & (correlations["signature"] == signature)
                & (correlations["severity_measure"] == full_measure)
            ]
            nonoverlap_rows.append(
                {
                    "cohort": cohort_name,
                    "signature": signature,
                    "target_score": target,
                    "n_shared_genes_removed_from_both": len(shared),
                    "removed_genes": ";".join(shared),
                    "n_signature_genes_remaining_measured": len(left_genes),
                    "n_target_genes_remaining_measured": len(right_genes),
                    "full_score_rho": float(full_corr.iloc[0]["rho"])
                    if not full_corr.empty
                    else np.nan,
                    "full_score_p_value": float(full_corr.iloc[0]["p_value"])
                    if not full_corr.empty
                    else np.nan,
                    **summary,
                    "ci_method": "Bonett-Wright Fisher-z approximation for Spearman rho",
                }
            )
nonoverlap = pd.DataFrame(nonoverlap_rows)
nonoverlap["fdr_bh"] = np.nan
for _, indices in nonoverlap.groupby(["cohort", "target_score"]).groups.items():
    pvalues = nonoverlap.loc[indices, "p_value"]
    valid = pvalues.notna()
    if valid.any():
        nonoverlap.loc[pvalues.index[valid], "fdr_bh"] = stats.false_discovery_control(
            pvalues.loc[valid].to_numpy(), method="bh"
        )
nonoverlap.to_csv(OUT / "nonoverlap_severity_correlations.csv", index=False)


def design_matrix(data: pd.DataFrame, terms: list[str]) -> pd.DataFrame:
    design = pd.DataFrame({"Intercept": np.ones(len(data))}, index=data.index)
    for term in terms:
        if term in {"Neutrophils_LP_grade", "Neutrophils_Epithelial_grade"}:
            levels = sorted(data[term].dropna().unique())
            category = pd.Categorical(data[term], categories=levels, ordered=True)
            dummies = pd.get_dummies(
                category, prefix=term, drop_first=True, dtype=float
            )
            dummies.index = data.index
            design = pd.concat([design, dummies], axis=1)
        else:
            design[f"{term}_z"] = zscore(data[term])
    return design.astype(float)


# Step labels are V0-V5. The M0-M4 names are reserved for the treatment-outcome
# adjustment models defined in 01_research_framework.md and are not reused here:
# these models are a variance decomposition of the score itself, not outcome models.
model_chain = {
    "UNIFI": [
        ("V0", "Intercept only", []),
        ("V1", "Recorded Mayo", ["Mayo_total_recorded"]),
        (
            "V2",
            "Mayo + histology grades",
            [
                "Mayo_total_recorded",
                "Neutrophils_LP_grade",
                "Neutrophils_Epithelial_grade",
            ],
        ),
        (
            "V3",
            "Mayo + histology + log biomarkers",
            [
                "Mayo_total_recorded",
                "Neutrophils_LP_grade",
                "Neutrophils_Epithelial_grade",
                "CRP_log10",
                "Calprotectin_log10",
            ],
        ),
        (
            "V4",
            "V3 + molecular inflammation",
            [
                "Mayo_total_recorded",
                "Neutrophils_LP_grade",
                "Neutrophils_Epithelial_grade",
                "CRP_log10",
                "Calprotectin_log10",
                "INFL_NOFIB_17",
            ],
        ),
        (
            "V5",
            "V4 + epithelial differentiation",
            [
                "Mayo_total_recorded",
                "Neutrophils_LP_grade",
                "Neutrophils_Epithelial_grade",
                "CRP_log10",
                "Calprotectin_log10",
                "INFL_NOFIB_17",
                "EPITHELIAL_DIFFERENTIATION_10",
            ],
        ),
    ],
    "PURSUIT": [
        ("V0", "Intercept only", []),
        ("V1", "Recorded Mayo", ["Mayo_total_recorded"]),
        (
            "V2",
            "Mayo + molecular inflammation",
            ["Mayo_total_recorded", "INFL_NOFIB_17"],
        ),
        (
            "V3",
            "Mayo + molecular + epithelial scores",
            [
                "Mayo_total_recorded",
                "INFL_NOFIB_17",
                "EPITHELIAL_DIFFERENTIATION_10",
            ],
        ),
    ],
    "ACT1": [
        ("V0", "Intercept only", []),
        ("V1", "Molecular inflammation", ["INFL_NOFIB_17"]),
        (
            "V2",
            "Molecular + epithelial scores",
            ["INFL_NOFIB_17", "EPITHELIAL_DIFFERENTIATION_10"],
        ),
    ],
}


def adjusted_r2(x: np.ndarray, y: np.ndarray, p: int) -> float:
    n = len(y)
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    residual = y - x @ beta
    total = y - y.mean()
    total_ss = float(total @ total)
    if total_ss <= 0 or n <= p + 1:
        return np.nan
    r2 = 1 - float(residual @ residual) / total_ss
    return float(1 - (1 - r2) * (n - 1) / (n - p - 1))


def model_diagnostics(x: np.ndarray, columns: list[str]) -> tuple[float, float, str]:
    condition = float(np.linalg.cond(x))
    if x.shape[1] <= 2:
        return condition, 1.0, ""
    vif_rows = []
    for column in range(1, x.shape[1]):
        value = variance_inflation_factor(x, column)
        vif_rows.append((columns[column], float(value)))
    maximum = max((value for _, value in vif_rows), default=1.0)
    max_term = max(vif_rows, key=lambda row: row[1])[0] if vif_rows else ""
    note = (
        f"maximum VIF for {max_term}"
        if maximum > 5 or condition > 30
        else ""
    )
    return condition, maximum, note


nested_rows = []
model_plot_data: dict[str, dict[str, list[dict[str, object]]]] = {}
rng = np.random.default_rng(SEED)
for cohort_name in COHORTS:
    data = cohorts[cohort_name]
    chain = model_chain[cohort_name]
    all_terms = list(dict.fromkeys(term for _, _, terms in chain for term in terms))
    complete = data.dropna(subset=all_terms).copy() if all_terms else data.copy()
    model_plot_data[cohort_name] = {}
    design_matrices = []
    for model_id, label, terms in chain:
        x_df = design_matrix(complete, terms)
        design_matrices.append((model_id, label, terms, x_df))
    bootstrap_indices = rng.integers(
        0, len(complete), size=(BOOTSTRAPS, len(complete))
    )
    for score in REPRESENTATIVE:
        y = pd.to_numeric(complete[score], errors="coerce").to_numpy(dtype=float)
        bootstrap_by_model: list[np.ndarray] = []
        prior_boot = None
        prior_estimate = None
        model_plot_data[cohort_name][score] = []
        for model_id, label, terms, x_df in design_matrices:
            x = x_df.to_numpy(dtype=float)
            p = int(np.linalg.matrix_rank(x) - 1)
            estimate = adjusted_r2(x, y, p)
            boot = np.empty(BOOTSTRAPS, dtype=float)
            for b, indices in enumerate(bootstrap_indices):
                boot[b] = adjusted_r2(x[indices], y[indices], p)
            ci_low, ci_high = np.nanquantile(boot, [0.025, 0.975])
            if prior_boot is None:
                delta = np.nan
                delta_low = np.nan
                delta_high = np.nan
            else:
                delta_boot = boot - prior_boot
                delta = estimate - prior_estimate
                delta_low, delta_high = np.nanquantile(
                    delta_boot, [0.025, 0.975]
                )
            condition, max_vif, collinearity_note = model_diagnostics(
                x, list(x_df.columns)
            )
            nested_rows.append(
                {
                    "cohort": cohort_name,
                    "score": score,
                    "model_id": model_id,
                    "model": label,
                    "predictors": ";".join(terms),
                    "n_complete_cases": len(complete),
                    "n_model_parameters_excluding_intercept": p,
                    "adjusted_r_squared": estimate,
                    "adjusted_r2_ci_low": float(ci_low),
                    "adjusted_r2_ci_high": float(ci_high),
                    "incremental_adjusted_r2": delta,
                    "incremental_ci_low": float(delta_low),
                    "incremental_ci_high": float(delta_high),
                    "condition_number": condition,
                    "maximum_vif": max_vif,
                    "collinearity_note": collinearity_note,
                    "uncertainty_method": f"percentile patient bootstrap, B={BOOTSTRAPS}",
                    "same_complete_case_sequence": True,
                }
            )
            model_plot_data[cohort_name][score].append(
                {
                    "model_id": model_id,
                    "label": label,
                    "estimate": estimate,
                    "ci_low": float(ci_low),
                    "ci_high": float(ci_high),
                    "n": len(complete),
                }
            )
            prior_boot = boot
            prior_estimate = estimate
            bootstrap_by_model.append(boot)
pd.DataFrame(nested_rows).to_csv(
    OUT / "severity_nested_models.csv", index=False
)


def plot_median_iqr(ax, data, measure, title, labels):
    observed = sorted(pd.to_numeric(data[measure], errors="coerce").dropna().unique())
    offsets = np.linspace(-0.18, 0.18, len(REPRESENTATIVE))
    for score_index, score in enumerate(REPRESENTATIVE):
        xs, medians, lower, upper = [], [], [], []
        for value in observed:
            vals = data.loc[data[measure] == value, score].dropna()
            if vals.empty:
                continue
            q1, median, q3 = vals.quantile([0.25, 0.5, 0.75])
            xs.append(value + offsets[score_index])
            medians.append(median)
            lower.append(median - q1)
            upper.append(q3 - median)
        if xs:
            ax.errorbar(
                xs,
                medians,
                yerr=[lower, upper],
                fmt="o-",
                lw=1,
                ms=3,
                capsize=1.5,
                color=COLORS[score],
                label=SHORT_NAMES.get(score, score),
            )
    ax.set_title(title)
    ax.set_xlabel(labels)
    ax.set_ylabel("Within-cohort standardized score")
    ax.grid(axis="y", alpha=0.2)


# ---------------------------------------------------------------- main figure
# Main-figure severity measures. Lamina propria neutrophil grade (unverified
# coding) and the historical 20-gene inflammation score are supplementary.
MAIN_MEASURES = [
    "Mayo_total_recorded",
    "Neutrophils_Epithelial_grade",
    "CRP_log10",
    "Calprotectin_log10",
    "Molecular_inflammation_17",
    "Epithelial_differentiation_10",
]
MAIN_MEASURE_LABELS = {
    "Mayo_total_recorded": "Mayo",
    "Neutrophils_Epithelial_grade": "Epi. neutrophils",
    "CRP_log10": "log CRP",
    "Calprotectin_log10": "log calprotectin",
    "Molecular_inflammation_17": "Inflammation, 17 genes",
    "Epithelial_differentiation_10": "Epithelial differentiation",
}


def available_measures(cohort_name: str) -> list[str]:
    """Measures with at least one estimable correlation in this cohort."""
    current = correlations[correlations["cohort"] == cohort_name]
    return [
        measure
        for measure in MAIN_MEASURES
        if current.loc[current["severity_measure"] == measure, "rho"].notna().any()
    ]


def plot_main_heatmaps(fig: plt.Figure, spec) -> list[plt.Axes]:
    per_cohort = {name: available_measures(name) for name in COHORTS}
    sub = spec.subgridspec(
        1, 3, width_ratios=[len(per_cohort[name]) for name in COHORTS], wspace=0.08
    )
    signature_labels = [SHORT_NAMES.get(name, name) for name in signature_order]
    cmap = plt.get_cmap("RdBu_r")
    norm = matplotlib.colors.Normalize(vmin=-1, vmax=1)
    mappable = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    axes = []
    for index, cohort_name in enumerate(COHORTS):
        measures = per_cohort[cohort_name]
        ax = fig.add_subplot(sub[0, index])
        axes.append(ax)
        current = correlations[correlations["cohort"] == cohort_name]
        pivot = current.pivot(
            index="signature", columns="severity_measure", values="rho"
        ).reindex(index=signature_order, columns=measures)
        matrix = pivot.to_numpy(dtype=float)
        for row_index in range(len(signature_order)):
            for column_index in range(len(measures)):
                value = matrix[row_index, column_index]
                ax.add_patch(
                    matplotlib.patches.Rectangle(
                        (column_index, row_index),
                        1,
                        1,
                        facecolor=cmap(norm(value)) if np.isfinite(value) else "#EDEDED",
                        edgecolor="#DDDDDD",
                        linewidth=0.25,
                    )
                )
                row = current[
                    (current["signature"] == signature_order[row_index])
                    & (current["severity_measure"] == measures[column_index])
                ]
                if row.empty or not np.isfinite(value):
                    continue
                qvalue = row.iloc[0]["fdr_bh"]
                if pd.notna(qvalue) and qvalue < 0.05:
                    ax.text(
                        column_index + 0.5,
                        row_index + 0.5,
                        "*",
                        ha="center",
                        va="center",
                        fontsize=7,
                        color="black",
                    )
        ax.set_xlim(0, len(measures))
        ax.set_ylim(len(signature_order), 0)
        ax.set_title(f"{cohort_name} (n={len(cohorts[cohort_name])})")
        ax.set_xticks(
            np.arange(len(measures)) + 0.5,
            [MAIN_MEASURE_LABELS[measure] for measure in measures],
            rotation=45,
            ha="right",
        )
        ax.set_yticks(
            np.arange(len(signature_order)) + 0.5,
            signature_labels if index == 0 else [],
        )
        ax.tick_params(length=0)
        if index == 0:
            ax.set_ylabel("Pre-existing signature")
    colorbar = fig.colorbar(mappable, ax=axes, fraction=0.018, pad=0.015)
    colorbar.set_label("Spearman rho")
    # Keep the figure fully vector: matplotlib rasterises colorbar solids by default.
    colorbar.solids.set_rasterized(False)
    return axes


def plot_score_scatter(ax, cohort_name: str, measure: str, title: str, xlabel: str) -> None:
    """S2 against one severity measure, with the stored Spearman rho in the title."""
    data = cohorts[cohort_name]
    x = data[measure]
    y = data["S2"]
    valid = x.notna() & y.notna()
    ax.scatter(x[valid], y[valid], s=10, alpha=0.35, color=COLORS["S2"], linewidths=0)
    if valid.sum() > 5:
        smooth = lowess(y[valid], x[valid], frac=0.6, return_sorted=True)
        ax.plot(smooth[:, 0], smooth[:, 1], color="#222222", lw=1.3)
    row = correlations[
        (correlations["cohort"] == cohort_name)
        & (correlations["signature"] == "S2")
        & (correlations["severity_measure"] == measure)
    ].iloc[0]
    ax.set_title(f"{title}; n={int(row['n'])}, rho={row['rho']:.2f}")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("S2 score")
    ax.grid(alpha=0.15)


def create_figure3() -> None:
    fig = plt.figure(figsize=(16, 17.5))
    grid = fig.add_gridspec(
        5,
        3,
        height_ratios=[5.0, 3.2, 3.2, 3.3, 3.3],
        hspace=0.58,
        wspace=0.35,
    )
    fig.subplots_adjust(bottom=0.065, top=0.932)
    fig.text(
        0.01,
        0.962,
        "A  Baseline signature-severity correlations",
        fontsize=10,
        fontweight="bold",
    )
    fig.text(
        0.01,
        0.951,
        "Each cohort shows only the severity measures deposited for that cohort. "
        "Signature order and colour scale are identical across cohorts. "
        "Asterisk: Benjamini-Hochberg q < 0.05 within the cohort-by-measure-family test family.",
        fontsize=8,
    )
    plot_main_heatmaps(fig, grid[0, :])

    for column, cohort_name in enumerate(["UNIFI", "PURSUIT"]):
        ax = fig.add_subplot(grid[1, column])
        plot_median_iqr(
            ax,
            cohorts[cohort_name],
            "Mayo_total_recorded",
            f"{'B  ' if column == 0 else ''}{cohort_name}: recorded Mayo score",
            "Recorded Mayo score",
        )
        if column == 0:
            ax.legend(frameon=False, ncol=2, loc="best")
    ax_note = fig.add_subplot(grid[1, 2])
    ax_note.set_axis_off()
    ax_note.text(
        0,
        0.92,
        "Recorded Mayo values are reported as deposited; individual components and "
        "baseline endoscopic subscores were not available in the locked RCT metadata. "
        "Mayo is not deposited for ACT1.",
        va="top",
        wrap=True,
    )

    ax_hist = fig.add_subplot(grid[2, 0])
    plot_median_iqr(
        ax_hist,
        cohorts["UNIFI"],
        "Neutrophils_Epithelial_grade",
        "C  UNIFI: epithelial neutrophil grade",
        "Ordinal grade (0-3)",
    )
    ax_hist.set_xticks([0, 1, 2, 3])
    ax_hist.legend(frameon=False, ncol=2, loc="best")
    ax_hist_note = fig.add_subplot(grid[2, 1:])
    ax_hist_note.set_axis_off()
    ax_hist_note.text(
        0,
        0.92,
        "Grades are the raw 0-3 ordinal fields and are deposited for UNIFI only. "
        "The lamina propria neutrophil grade is shown in the supplementary figure: its "
        "coding was previously flagged for verification and the grading rubric was not "
        "available locally.",
        va="top",
        wrap=True,
    )

    for column, cohort_name in enumerate(COHORTS):
        plot_score_scatter(
            fig.add_subplot(grid[3, column]),
            cohort_name,
            "Molecular_inflammation_17",
            f"{'D  ' if column == 0 else ''}{cohort_name}",
            "17-gene inflammation score",
        )
    for column, cohort_name in enumerate(COHORTS):
        plot_score_scatter(
            fig.add_subplot(grid[4, column]),
            cohort_name,
            "Epithelial_differentiation_10",
            f"{'E  ' if column == 0 else ''}{cohort_name}",
            "Epithelial differentiation score",
        )

    fig.suptitle(
        "Relationship between inflammatory fibroblast programmes and disease severity",
        fontsize=13,
        y=0.995,
    )
    fig.text(
        0.01,
        0.012,
        "Scores: per-gene z-scores computed within cohort across that cohort's baseline randomized samples, "
        "then the unweighted mean of the measured genes; both randomized arms are included because every variable is pre-treatment. "
        "Panels B and C: points are medians and error bars are the interquartile range of the score within each level of the severity measure; "
        "they are not confidence intervals. Panels D and E: one point per patient, black line is a LOWESS smoother (frac 0.6), "
        "rho is the Spearman correlation for S2 from signature_severity_correlations.csv. "
        "Cohort sizes: UNIFI n=550, PURSUIT n=87, ACT1 n=44; panel-specific n reflects missing values and is printed in each title. "
        "Measures not deposited in a cohort are omitted from that cohort's panel A rather than plotted as zero.",
        fontsize=7.5,
        va="bottom",
        wrap=True,
    )
    fig.savefig(OUT / "Figure3.pdf", bbox_inches="tight")
    fig.savefig(OUT / "Figure3.svg", bbox_inches="tight")
    plt.close(fig)


# -------------------------------------------------------- supplementary (moved)
def create_supplementary_moved() -> None:
    """Panels moved out of the main figure: lamina propria histology, the
    historical 20-gene inflammation comparison, and the V0-V5 variance models."""
    overlap_scores = ["S2", "S1", "S3", "Li-5", "Fibroblast_identity_25"]
    fig = plt.figure(figsize=(16, 13))
    grid = fig.add_gridspec(3, 3, height_ratios=[2.7, 3.0, 3.0], hspace=0.6, wspace=0.33)
    fig.subplots_adjust(bottom=0.08)

    axA = fig.add_subplot(grid[0, 0])
    plot_median_iqr(
        axA,
        cohorts["UNIFI"],
        "Neutrophils_LP_grade",
        "A  UNIFI: lamina propria neutrophil grade",
        "Ordinal grade (0-3)",
    )
    axA.set_xticks([0, 1, 2, 3])
    axA.legend(frameon=False, ncol=2, loc="best")
    lp_row = correlations[
        (correlations["cohort"] == "UNIFI")
        & (correlations["signature"] == "S2")
        & (correlations["severity_measure"] == "Neutrophils_LP_grade")
    ].iloc[0]
    ep_row = correlations[
        (correlations["cohort"] == "UNIFI")
        & (correlations["signature"] == "S2")
        & (correlations["severity_measure"] == "Neutrophils_Epithelial_grade")
    ].iloc[0]
    ax_note = fig.add_subplot(grid[0, 1:])
    ax_note.set_axis_off()
    ax_note.text(
        0,
        0.92,
        "Unverified coding. The lamina propria neutrophil grade gives S2 rho "
        f"{lp_row['rho']:.2f} (95% CI {lp_row['ci_low']:.2f} to {lp_row['ci_high']:.2f}, "
        f"q = {lp_row['fdr_bh']:.2f}, n = {int(lp_row['n'])}), opposite in direction to the "
        f"epithelial neutrophil grade in the same patients (rho {ep_row['rho']:.2f}, "
        f"q < 0.001, n = {int(ep_row['n'])}).\n\n"
        "The grading rubric was not available locally and this field was already flagged "
        "for verification in the project record. The discrepancy is reported as a "
        "data-quality question about the deposited field, not as a biological finding, "
        "and no hypothesis is rejected on the basis of it.",
        va="top",
        wrap=True,
    )

    for column, cohort_name in enumerate(COHORTS):
        ax = fig.add_subplot(grid[1, column])
        rows = nonoverlap[
            (nonoverlap["cohort"] == cohort_name)
            & (nonoverlap["target_score"] == "INFLAMMATION_20")
            & (nonoverlap["signature"].isin(overlap_scores))
        ].set_index("signature").reindex(overlap_scores)
        ypos = np.arange(len(overlap_scores))[::-1].astype(float)
        for y, (_, row) in zip(ypos, rows.iterrows()):
            ax.plot(
                [row["full_score_rho"], row["rho"]],
                [y, y],
                color="#BBBBBB",
                lw=1.1,
                zorder=1,
            )
        ax.plot(
            rows["full_score_rho"],
            ypos,
            "o",
            color="#999999",
            ms=5,
            ls="none",
            label="all genes",
            zorder=2,
        )
        ax.plot(
            rows["rho"],
            ypos,
            "o",
            color=COLORS["S1"],
            ms=5,
            ls="none",
            label="shared genes removed from both",
            zorder=3,
        )
        for y, (_, row) in zip(ypos, rows.iterrows()):
            removed = row["removed_genes"]
            if isinstance(removed, str) and removed:
                ax.text(
                    0.02,
                    y - 0.34,
                    f"-{removed.replace(';', ', ')}",
                    fontsize=6,
                    color="#666666",
                    transform=ax.get_yaxis_transform(),
                )
        ax.axvline(0, color="#333333", lw=0.8, ls="--")
        ax.set_yticks(ypos, [SHORT_NAMES.get(s, s) for s in overlap_scores])
        ax.set_ylim(-0.75, len(overlap_scores) - 0.35)
        ax.set_xlim(-0.8, 0.95)
        ax.set_xlabel("Spearman rho with the 20-gene score")
        ax.set_title(f"{'B  ' if column == 0 else ''}{cohort_name}: historical 20-gene score")
        ax.grid(axis="x", alpha=0.2)
        if column == 0:
            ax.legend(frameon=False, fontsize=7, loc="lower right")

    for column, cohort_name in enumerate(COHORTS):
        ax = fig.add_subplot(grid[2, column])
        for score in REPRESENTATIVE:
            rows = model_plot_data[cohort_name][score]
            xvalues = np.arange(len(rows))
            estimates = np.array([r["estimate"] for r in rows], dtype=float)
            lo = np.array([r["ci_low"] for r in rows], dtype=float)
            hi = np.array([r["ci_high"] for r in rows], dtype=float)
            ax.errorbar(
                xvalues,
                estimates,
                yerr=[estimates - lo, hi - estimates],
                marker="o",
                ms=3,
                lw=1,
                capsize=1.5,
                color=COLORS[score],
                label=SHORT_NAMES.get(score, score),
            )
        ax.set_title(
            f"{'C  ' if column == 0 else ''}{cohort_name}; common complete-case "
            f"n={model_plot_data[cohort_name][REPRESENTATIVE[0]][0]['n']}"
        )
        ax.set_xticks(
            np.arange(len(model_chain[cohort_name])),
            [item[0] for item in model_chain[cohort_name]],
        )
        ax.set_xlabel("Variance-decomposition step")
        ax.set_ylabel("Adjusted R-squared")
        ax.grid(axis="y", alpha=0.2)
        if column == 0:
            ax.legend(frameon=False, loc="best")

    fig.suptitle(
        "Supplementary Figure 3b. Panels held back from the main severity figure",
        fontsize=12,
        y=0.995,
    )
    fig.text(
        0.01,
        0.012,
        "Scores are within-cohort gene z-score means, as in the main figure. "
        "Panel A: points are medians and error bars the interquartile range within each grade; they are not confidence intervals. "
        "Panel B: Spearman rho of each signature with the historical 20-gene inflammation score, before and after removing the genes "
        "shared by the two sets from both sides; removed genes are named beside each pair. "
        "Panel C: adjusted R-squared from the V0-V5 variance-decomposition models, in which the signature score is the dependent "
        "variable and severity measures are the predictors; error bars are percentile patient-bootstrap 95% intervals (B = 800) and "
        "the steps are fitted on one common complete-case set per cohort (UNIFI n=452, PURSUIT n=87, ACT1 n=44). "
        "V0-V5 are not the M0-M4 treatment-outcome models of the research framework.",
        fontsize=7.5,
        va="bottom",
        wrap=True,
    )
    fig.savefig(OUT / "Supplementary_Figure3b_moved_panels.pdf", bbox_inches="tight")
    fig.savefig(OUT / "Supplementary_Figure3b_moved_panels.svg", bbox_inches="tight")
    plt.close(fig)


def create_supplementary_figure() -> None:
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    for column, measure in enumerate(["CRP_log10", "Calprotectin_log10"]):
        ax = axes[0, column]
        data = cohorts["UNIFI"]
        for score in REPRESENTATIVE:
            valid = data[measure].notna() & data[score].notna()
            ax.scatter(
                data.loc[valid, measure],
                data.loc[valid, score],
                s=10,
                alpha=0.25,
                color=COLORS[score],
                label=SHORT_NAMES.get(score, score),
                linewidths=0,
            )
            if valid.sum() > 5:
                smooth = lowess(
                    data.loc[valid, score],
                    data.loc[valid, measure],
                    frac=0.6,
                    return_sorted=True,
                )
                ax.plot(smooth[:, 0], smooth[:, 1], color=COLORS[score], lw=1.3)
        ax.set_title(f"UNIFI: {MEASURE_LABELS[measure]}")
        ax.set_xlabel(MEASURE_LABELS[measure])
        ax.set_ylabel("Within-cohort standardized score")
        ax.grid(alpha=0.15)
    axes[0, 2].set_axis_off()
    axes[0, 2].legend(
        handles=[
            Line2D([0], [0], color=COLORS[s], marker="o", lw=1, label=SHORT_NAMES.get(s, s))
            for s in REPRESENTATIVE
        ],
        frameon=False,
        loc="center",
    )
    for column, cohort_name in enumerate(COHORTS):
        ax = axes[1, column]
        data = cohorts[cohort_name]
        for score in REPRESENTATIVE:
            valid = data["INFL_NOFIB_17"].notna() & data[score].notna()
            smooth = lowess(
                data.loc[valid, score],
                data.loc[valid, "INFL_NOFIB_17"],
                frac=0.6,
                return_sorted=True,
            )
            ax.plot(
                smooth[:, 0],
                smooth[:, 1],
                color=COLORS[score],
                lw=1.4,
                label=SHORT_NAMES.get(score, score),
            )
        ax.set_title(f"{cohort_name}: LOWESS trends")
        ax.set_xlabel("17-gene inflammation score")
        ax.set_ylabel("Within-cohort standardized score")
        ax.grid(alpha=0.15)
    fig.suptitle(
        "Supplementary Figure 3. Biochemical and molecular severity relationships",
        fontsize=12,
    )
    fig.savefig(OUT / "Supplementary_Figure3_relationships.pdf", bbox_inches="tight")
    fig.savefig(OUT / "Supplementary_Figure3_relationships.svg", bbox_inches="tight")
    plt.close(fig)


create_figure3()
create_supplementary_figure()
create_supplementary_moved()

print(f"Baseline randomized sample sizes: { {k: len(v) for k, v in cohorts.items()} }")
print(f"Scored signatures: {len(signature_order)}")
print(f"Correlation rows: {len(correlations)}")
print(
    "Molecular score coverage:",
    {
        cohort: {
            "INFL_NOFIB_17": len(gene_coverage[cohort]["INFL_NOFIB_17"]),
            "INFLAMMATION_20": len(gene_coverage[cohort]["INFLAMMATION_20"]),
            "EPITHELIAL_DIFFERENTIATION_10": len(
                gene_coverage[cohort]["EPITHELIAL_DIFFERENTIATION_10"]
            ),
        }
        for cohort in COHORTS
    },
)
print(f"Output directory: {OUT}")
