"""Reproduce the signature-only validation tables and supplementary figure."""

from __future__ import annotations

import contextlib
import gzip
import io
import json
import os
import re
import sys
from datetime import datetime
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.rcParams["svg.fonttype"] = "none"
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
os.chdir(ROOT)
OUT.mkdir(parents=True, exist_ok=True)

sys.argv = ["build_signature_validation.py", "raw", "data"]
loader = {}
load_source = (ROOT / "scripts/01_load.py").read_text()
exec(load_source.split("amap13158 = annot")[0], loader)
read_series = loader["read_series"]
annot = loader["annot"]
collapse = loader["collapse"]

sets = {
    key: value
    for key, value in json.loads((ROOT / "scripts/gene_sets.json").read_text()).items()
    if not key.startswith("_")
}
marker_sets = json.loads((ROOT / "data/reference/sc_ref_markers.json").read_text())
core = json.loads((ROOT / "data/reference/iaf_core_markers.json").read_text())
marker_rank = marker_sets["Inflammatory fibroblast"]
s2_fixed = marker_rank[:25]
signature_order = ["S1", "S2", "S3", "IL11", "Arijs-5", "Li-5"]
signatures = {
    "S1": sets["INFLAMMATORY_FIBROBLAST"],
    "S2": s2_fixed,
    "S3": core,
    "IL11": ["IL11"],
    "Arijs-5": ["TNFRSF11B", "STC1", "PTGS2", "IL13RA2", "IL11"],
    "Li-5": ["IL11", "PI15", "IL13RA2", "TWIST1", "TNFRSF11B"],
}
signature_definitions = {
    "S1": (
        "10-gene v1 mechanism set; note in gene_sets.json says literature-informed and fixed 2026-11-22",
        "Project gene set; no single source paper or gene-by-gene selection rule documented",
    ),
    "S2": (
        "First 25 ranked inflammatory-fibroblast markers",
        "GSE214695 (Garrido-Trigo et al. 2023); no treatment outcomes",
    ),
    "S3": (
        "Markers with item-rest r >= 0.5 in baseline UC of each RCT",
        "Trial baseline expression in UNIFI, PURSUIT, ACT1; selection code does not use outcomes",
    ),
    "IL11": ("Single marker gene", "Literature marker; no multi-gene signature construction"),
    "Arijs-5": (
        "Five infliximab non-responder-associated genes used in the project definition",
        "Arijs et al. 2009; published outcome-associated source genes",
    ),
    "Li-5": (
        "Published five-gene anti-TNF response signature",
        "Li W et al. 2026; published outcome-derived signature",
    ),
}

if len(signatures["S1"]) != 10 or len(signatures["S2"]) != 25 or len(core) != 32:
    raise ValueError("Unexpected S1, S2, or S3 signature size.")


def gene_zscores(expression: pd.DataFrame, reference_ids: pd.Index) -> pd.DataFrame:
    reference = expression.loc[:, reference_ids]
    sd = reference.std(axis=1).replace(0, np.nan)
    return expression.sub(reference.mean(axis=1), axis=0).div(sd, axis=0)


def score_set(zscores: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [gene for gene in genes if gene in zscores.index]
    if not present:
        return pd.Series(np.nan, index=zscores.columns, dtype=float)
    return zscores.loc[present].mean(axis=0)


def score_matrix(
    expression: pd.DataFrame, reference_ids: pd.Index
) -> tuple[pd.DataFrame, dict[str, list[str]], pd.DataFrame]:
    zscores = gene_zscores(expression, reference_ids)
    output: dict[str, pd.Series] = {}
    used_genes: dict[str, list[str]] = {}
    for name in signature_order:
        used = [gene for gene in signatures[name] if gene in zscores.index]
        used_genes[name] = used
        output[name] = score_set(zscores, signatures[name])
    dynamic_s2 = [gene for gene in marker_rank if gene in zscores.index][:25]
    used_genes["S2_legacy_dynamic25"] = dynamic_s2
    output["S2_legacy_dynamic25"] = score_set(zscores, dynamic_s2)
    return pd.DataFrame(output), used_genes, zscores


def load_single_arm_cohorts() -> list[tuple[str, str, pd.DataFrame, pd.Index]]:
    """Load baseline UC samples using the existing 04_singlearm.py cohort definitions."""
    amap570 = annot("raw/GPL570.annot.gz")
    amap6244 = annot("raw/GPL6244.annot.gz")
    cohorts: list[tuple[str, str, pd.DataFrame, pd.Index]] = []

    expression, samples = read_series("raw/GSE212849_series_matrix.txt.gz")
    samples["y"] = samples["mucosal healing at week 6"].map({"Y": 1, "N": 0})
    cohorts.append(
        (
            "PROgECT (GSE212849)",
            "GPL570",
            collapse(expression, amap570),
            samples.index[samples["y"].notna()],
        )
    )

    expression, samples = read_series("raw/GSE16879_series_matrix.txt.gz")
    samples = samples[
        (samples["disease"] == "UC")
        & samples["before or after first infliximab treatment"].str.startswith(
            "Before", na=False
        )
    ].copy()
    samples["y"] = samples["response to infliximab"].map({"Yes": 1, "No": 0})
    cohorts.append(
        (
            "Leuven IFX UC (GSE16879)",
            "GPL570",
            collapse(expression, amap570),
            samples.index[samples["y"].notna()],
        )
    )

    expression, samples = read_series("raw/GSE73661_series_matrix.txt.gz")
    samples["pid"] = samples["study individual number"]
    followup = samples[~samples["week (w)"].isin(["W0", "CO"])].copy()
    followup["response"] = (
        followup["title"].str.extract(r"UC (NR|R) ")[0].map({"R": 1, "NR": 0})
    )
    first_followup = (
        followup.dropna(subset=["response"])
        .sort_values("week (w)")
        .groupby("pid")["response"]
        .first()
    )
    baseline = samples[samples["week (w)"].eq("W0")].copy()
    baseline["y"] = baseline["pid"].map(first_followup)
    gse73661_expression = collapse(expression, amap6244)
    for label, prefix in [
        ("Leuven vedolizumab (GSE73661)", "vdz"),
        ("Leuven IFX (GSE73661)", "IFX"),
    ]:
        treatment = baseline["induction therapy_maintenance therapy"]
        if prefix == "vdz":
            selected = treatment.str.startswith("vdz", na=False)
        else:
            selected = treatment.str.startswith("IFX", na=False)
        ids = baseline.index[selected & baseline["y"].notna()]
        cohorts.append((label, "GPL6244", gse73661_expression, ids))
    return cohorts


def build_signature_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    rows = []
    for signature in signature_order:
        for rank, gene in enumerate(signatures[signature], start=1):
            rows.append(
                {
                    "signature": signature,
                    "rank": rank,
                    "gene": gene,
                    "construction": signature_definitions[signature][0],
                    "source_and_outcome_use": signature_definitions[signature][1],
                }
            )
    gene_lists = pd.DataFrame(rows)

    gene_order: list[str] = []
    for signature in signature_order:
        for gene in signatures[signature]:
            if gene not in gene_order:
                gene_order.append(gene)
    membership = pd.DataFrame({"gene": gene_order})
    for signature in signature_order:
        gene_set = set(signatures[signature])
        membership[signature] = membership["gene"].isin(gene_set).astype(int)

    overlap_rows = []
    for left, right in combinations(signature_order, 2):
        left_set = set(signatures[left])
        right_set = set(signatures[right])
        shared = sorted(left_set & right_set)
        union = left_set | right_set
        overlap_rows.append(
            {
                "signature_1": left,
                "signature_2": right,
                "size_1": len(left_set),
                "size_2": len(right_set),
                "n_shared": len(shared),
                "jaccard": len(shared) / len(union),
                "shared_genes": ";".join(shared),
            }
        )
    overlap = pd.DataFrame(overlap_rows)
    gene_lists.to_csv(OUT / "signature_gene_lists.csv", index=False)
    membership.to_csv(OUT / "gene_membership_matrix.csv", index=False)
    overlap.to_csv(OUT / "pairwise_gene_overlap.csv", index=False)
    return gene_lists, membership, overlap


def build_platform_tables(
    expression_indexes: dict[str, set[str]],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, list[str]]]:
    platform_paths = {
        "GPL13158": ROOT / "raw/GPL13158.annot.gz",
        "GPL570": ROOT / "raw/GPL570.annot.gz",
        "GPL6244": ROOT / "raw/GPL6244.annot.gz",
    }
    union_genes = list(dict.fromkeys(g for name in signature_order for g in signatures[name]))
    coverage_rows = []
    missing_rows = []
    probe_mapping_rows = []
    selected_s2: dict[str, list[str]] = {}

    for platform, path in platform_paths.items():
        mapped = annot(str(path))
        with gzip.open(path, "rt", errors="replace") as handle:
            annotation_lines = [
                line for line in handle if not line.startswith(("!", "#", "^"))
            ]
        raw = pd.read_csv(
            io.StringIO("".join(annotation_lines)),
            sep="\t",
            dtype=str,
            usecols=["ID", "Gene symbol"],
        )
        raw_symbols = raw["Gene symbol"].fillna("").astype(str)
        raw_tokens = raw_symbols.map(
            lambda value: [token.strip() for token in re.split(r"\s*///\s*", value)]
        )
        present_symbols = expression_indexes[platform]

        for gene in union_genes:
            unambiguous_probes = mapped.index[mapped.eq(gene)].astype(str).tolist()
            ambiguous_mask = raw_tokens.map(lambda tokens: gene in tokens) & raw_symbols.str.contains(
                "///", regex=False
            )
            ambiguous_probes = raw.loc[ambiguous_mask, "ID"].astype(str).tolist()
            if gene in present_symbols:
                status = "mapped and present after collapse"
            elif unambiguous_probes:
                status = "unambiguous annotation but no collapsed expression row"
            elif ambiguous_probes:
                status = "ambiguous multi-gene annotations only; excluded"
            else:
                status = "no exact gene-symbol annotation"
            memberships = [name for name in signature_order if gene in signatures[name]]
            probe_mapping_rows.append(
                {
                    "platform": platform,
                    "gene": gene,
                    "signature_memberships": ";".join(memberships),
                    "n_unambiguous_probes": len(unambiguous_probes),
                    "unambiguous_probe_ids": ";".join(unambiguous_probes),
                    "n_ambiguous_probes": len(ambiguous_probes),
                    "ambiguous_probe_ids": ";".join(ambiguous_probes),
                    "present_after_collapse": gene in present_symbols,
                    "mapping_status": status,
                    "collapse_selection": "highest-mean unambiguous probe per gene (01_load.py)",
                }
            )

        for signature in signature_order:
            genes = signatures[signature]
            available = [gene for gene in genes if gene in present_symbols]
            missing = [gene for gene in genes if gene not in present_symbols]
            coverage_rows.append(
                {
                    "platform": platform,
                    "signature": signature,
                    "n_defined": len(genes),
                    "n_present": len(available),
                    "coverage_fraction": len(available) / len(genes),
                    "present_genes": ";".join(available),
                    "missing_genes": ";".join(missing),
                    "multiple_probe_policy": "01_load.py collapse(): highest-mean unambiguous probe per gene",
                }
            )
            for gene in missing:
                unambiguous_probes = mapped.index[mapped.eq(gene)].astype(str).tolist()
                ambiguous_mask = raw_tokens.map(lambda tokens: gene in tokens) & raw_symbols.str.contains(
                    "///", regex=False
                )
                ambiguous_probes = raw.loc[ambiguous_mask, "ID"].astype(str).tolist()
                if unambiguous_probes:
                    reason = "Unambiguous platform annotation exists, but gene absent after expression collapse"
                elif ambiguous_probes:
                    reason = "Only multi-gene/ambiguous probe annotations; excluded by 01_load.py"
                else:
                    reason = "No exact gene-symbol annotation on platform"
                missing_rows.append(
                    {
                        "platform": platform,
                        "signature": signature,
                        "gene": gene,
                        "n_unambiguous_probes": len(unambiguous_probes),
                        "unambiguous_probe_ids": ";".join(unambiguous_probes),
                        "n_ambiguous_probes": len(ambiguous_probes),
                        "ambiguous_probe_ids": ";".join(ambiguous_probes),
                        "reason": reason,
                    }
                )

        selected_s2[platform] = [gene for gene in marker_rank if gene in present_symbols][:25]
        coverage_rows.append(
            {
                "platform": platform,
                "signature": "S2_legacy_dynamic25",
                "n_defined": 25,
                "n_present": len(selected_s2[platform]),
                "coverage_fraction": len(selected_s2[platform]) / 25,
                "present_genes": ";".join(selected_s2[platform]),
                "missing_genes": "",
                "multiple_probe_policy": "First 25 available genes in ranked top-50 list (legacy three-score implementation)",
            }
        )

    coverage = pd.DataFrame(coverage_rows)
    missing = pd.DataFrame(missing_rows)
    probe_mapping = pd.DataFrame(probe_mapping_rows)
    coverage.to_csv(OUT / "platform_coverage.csv", index=False)
    missing.to_csv(OUT / "missing_gene_reasons.csv", index=False)
    probe_mapping.to_csv(OUT / "probe_annotation_mapping.csv", index=False)
    return coverage, missing, selected_s2


def correlation_rows(
    cohort: str,
    scores: pd.DataFrame,
    gene_overlap: pd.DataFrame,
    zscores: pd.DataFrame,
) -> list[dict[str, object]]:
    rows = []
    for left, right in combinations(signature_order, 2):
        pair = scores[[left, right]].dropna()
        rho = (
            float(stats.spearmanr(pair[left], pair[right]).statistic)
            if len(pair) >= 3
            else np.nan
        )
        gene_pair = gene_overlap[
            ((gene_overlap["signature_1"] == left) & (gene_overlap["signature_2"] == right))
            | ((gene_overlap["signature_1"] == right) & (gene_overlap["signature_2"] == left))
        ]
        shared = set(signatures[left]) & set(signatures[right])
        left_unique = [gene for gene in signatures[left] if gene not in shared and gene in zscores.index]
        right_unique = [gene for gene in signatures[right] if gene not in shared and gene in zscores.index]
        left_unique_score = score_set(zscores, left_unique)
        right_unique_score = score_set(zscores, right_unique)
        unique_pair = pd.concat(
            [left_unique_score.rename("left"), right_unique_score.rename("right")],
            axis=1,
        ).dropna()
        unique_rho = (
            float(stats.spearmanr(unique_pair["left"], unique_pair["right"]).statistic)
            if len(unique_pair) >= 3
            else np.nan
        )
        rows.append(
            {
                "cohort": cohort,
                "signature_1": left,
                "signature_2": right,
                "n_pairwise": len(pair),
                "spearman_rho": rho,
                "n_shared_genes": int(gene_pair.iloc[0]["n_shared"]),
                "jaccard": float(gene_pair.iloc[0]["jaccard"]),
                "shared_genes": gene_pair.iloc[0]["shared_genes"],
                "n_unique_genes_1_present": len(left_unique),
                "n_unique_genes_2_present": len(right_unique),
                "spearman_unique_components": unique_rho,
            }
        )
    return rows


def build_atlas_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    reference = pd.read_csv(
        ROOT / "data/reference/sc_ref_signature.csv.gz", index_col=0
    )
    log_expression = np.log2(reference.clip(lower=0) + 1)
    gene_sd = log_expression.std(axis=1).replace(0, np.nan)
    gene_z = log_expression.sub(log_expression.mean(axis=1), axis=0).div(
        gene_sd, axis=0
    )
    group_names = list(reference.columns)
    groups = pd.read_csv(ROOT / "data/reference/sc_ref_groups.csv").set_index("group")
    broad_classes = {
        "Colonocyte": "Epithelial",
        "Inflammatory colonocyte": "Epithelial",
        "Goblet": "Epithelial",
        "Cycling TA": "Epithelial",
        "Inflammatory fibroblast": "Inflammatory fibroblast",
        "Fibroblast": "Other fibroblast",
        "Myofibroblast/pericyte": "Other stromal",
        "Endothelium": "Endothelial",
        "Neutrophil": "Myeloid",
        "Inflammatory monocyte/macrophage": "Myeloid",
        "Resident macrophage": "Myeloid",
        "Dendritic cell": "Myeloid",
        "Mast cell": "Other immune",
        "Plasma cell": "Lymphoid",
        "B cell": "Lymphoid",
        "CD4 T cell": "Lymphoid",
        "Treg": "Lymphoid",
        "CD8/cytotoxic T cell": "Lymphoid",
        "NK/ILC": "Lymphoid",
    }
    category_order = [
        "Epithelial",
        "Inflammatory fibroblast",
        "Other fibroblast",
        "Other stromal",
        "Endothelial",
        "Myeloid",
        "Other immune",
        "Lymphoid",
    ]
    group_order = sorted(
        group_names,
        key=lambda name: (category_order.index(broad_classes[name]), group_names.index(name)),
    )

    score_rows = []
    gene_rows = []
    for signature in signature_order:
        present = [gene for gene in signatures[signature] if gene in gene_z.index]
        missing = [gene for gene in signatures[signature] if gene not in gene_z.index]
        for group in group_order:
            score = (
                float(gene_z.loc[present, group].mean()) if present else np.nan
            )
            score_rows.append(
                {
                    "signature": signature,
                    "cell_type": group,
                    "broad_class": broad_classes[group],
                    "score_mean_gene_z": score,
                    "n_signature_genes_present": len(present),
                    "n_signature_genes_missing": len(missing),
                    "pooled_n_cells": int(groups.loc[group, "n_cells"]),
                }
            )
        for gene in signatures[signature]:
            if gene not in reference.index:
                continue
            for group in group_order:
                gene_rows.append(
                    {
                        "signature": signature,
                        "gene": gene,
                        "cell_type": group,
                        "mean_CPM_per_cell": float(reference.loc[gene, group]),
                        "log2_mean_CPM_plus1": float(log_expression.loc[gene, group]),
                        "pooled_n_cells": int(groups.loc[group, "n_cells"]),
                    }
                )

    atlas_scores = pd.DataFrame(score_rows)
    atlas_scores["rank_within_signature"] = atlas_scores.groupby("signature")[
        "score_mean_gene_z"
    ].rank(ascending=False, method="min")
    atlas_expression = pd.DataFrame(gene_rows)

    summaries = []
    for signature in signature_order:
        values = atlas_scores[atlas_scores["signature"].eq(signature)].set_index(
            "cell_type"
        )["score_mean_gene_z"]
        other_fibroblast = values.reindex(["Fibroblast"]).mean()
        myeloid = values.reindex(
            [
                "Neutrophil",
                "Inflammatory monocyte/macrophage",
                "Resident macrophage",
                "Dendritic cell",
            ]
        ).mean()
        lymphoid = values.reindex(
            ["Plasma cell", "B cell", "CD4 T cell", "Treg", "CD8/cytotoxic T cell", "NK/ILC"]
        ).mean()
        epithelial = values.reindex(
            ["Colonocyte", "Inflammatory colonocyte", "Goblet", "Cycling TA"]
        ).mean()
        summaries.append(
            {
                "signature": signature,
                "n_genes_in_reference": sum(
                    gene in reference.index for gene in signatures[signature]
                ),
                "top_cell_type": values.idxmax(),
                "top_cell_type_score": float(values.max()),
                "IAF_score": float(values["Inflammatory fibroblast"]),
                "other_fibroblast_score": float(other_fibroblast),
                "IAF_minus_other_fibroblast": float(
                    values["Inflammatory fibroblast"] - other_fibroblast
                ),
                "myeloid_mean_score": float(myeloid),
                "lymphoid_mean_score": float(lymphoid),
                "epithelial_mean_score": float(epithelial),
                "IAF_minus_myeloid_mean": float(
                    values["Inflammatory fibroblast"] - myeloid
                ),
            }
        )

    atlas_summary = pd.DataFrame(summaries)
    atlas_scores.to_csv(OUT / "signature_celltype_scores.csv", index=False)
    atlas_expression.to_csv(OUT / "signature_gene_atlas_expression.csv", index=False)
    atlas_summary.to_csv(OUT / "signature_celltype_summary.csv", index=False)
    return atlas_scores, atlas_expression, atlas_summary


def build_figure(
    membership: pd.DataFrame,
    overlap: pd.DataFrame,
    correlations: pd.DataFrame,
    atlas_scores: pd.DataFrame,
) -> None:
    labels = signature_order
    fig = plt.figure(figsize=(17, 19), constrained_layout=True)
    grid = fig.add_gridspec(
        3,
        2,
        width_ratios=[1.05, 0.95],
        height_ratios=[1.05, 0.78, 1.05],
    )

    ax_a = fig.add_subplot(grid[0, 0])
    gene_matrix = membership.set_index("gene")[labels]
    ax_a.pcolormesh(
        np.arange(len(labels) + 1),
        np.arange(len(gene_matrix) + 1),
        gene_matrix.to_numpy(),
        cmap="Greys",
        vmin=0,
        vmax=1,
        edgecolors="#d5d5d5",
        linewidth=0.3,
        shading="flat",
    )
    ax_a.set_title("A  Gene membership")
    ax_a.set_xlim(0, len(labels))
    ax_a.set_ylim(len(gene_matrix), 0)
    ax_a.set_xticks(np.arange(len(labels)) + 0.5, labels=labels, rotation=35, ha="right")
    ax_a.set_yticks(np.arange(len(gene_matrix)) + 0.5, labels=gene_matrix.index, fontsize=8)
    ax_a.set_xlabel("Signature")
    ax_a.set_ylabel("Gene")

    ax_b = fig.add_subplot(grid[0, 1])
    jaccard = np.eye(len(labels))
    shared = np.zeros_like(jaccard)
    for i, label in enumerate(labels):
        shared[i, i] = len(signatures[label])
    for _, row in overlap.iterrows():
        i = labels.index(row["signature_1"])
        j = labels.index(row["signature_2"])
        jaccard[i, j] = jaccard[j, i] = row["jaccard"]
        shared[i, j] = shared[j, i] = row["n_shared"]
    im_b = ax_b.pcolormesh(
        np.arange(len(labels) + 1),
        np.arange(len(labels) + 1),
        jaccard,
        cmap="Blues",
        vmin=0,
        vmax=1,
        edgecolors="white",
        linewidth=0.3,
        shading="flat",
    )
    ax_b.set_title("B  Pairwise gene overlap")
    ax_b.set_xlim(0, len(labels))
    ax_b.set_ylim(len(labels), 0)
    ax_b.set_xticks(np.arange(len(labels)) + 0.5, labels=labels, rotation=35, ha="right")
    ax_b.set_yticks(np.arange(len(labels)) + 0.5, labels=labels)
    for i in range(len(labels)):
        for j in range(len(labels)):
            ax_b.text(
                j + 0.5,
                i + 0.5,
                f"{int(shared[i, j])}\n{jaccard[i, j]:.2f}",
                ha="center",
                va="center",
                fontsize=7,
                color="black",
            )
    colorbar_b = fig.colorbar(
        im_b,
        ax=ax_b,
        fraction=0.046,
        pad=0.04,
        boundaries=np.linspace(0, 1, 101),
        label="Jaccard similarity",
    )
    colorbar_b.solids.set_rasterized(False)

    subgrid = grid[1, :].subgridspec(1, 3, wspace=0.14)
    rct_names = ["UNIFI", "PURSUIT", "ACT1"]
    corr_images = []
    for index, cohort in enumerate(rct_names):
        ax = fig.add_subplot(subgrid[0, index])
        matrix = pd.DataFrame(np.eye(len(labels)), index=labels, columns=labels)
        data = correlations[correlations["cohort"].eq(cohort)]
        for _, row in data.iterrows():
            left = row["signature_1"]
            right = row["signature_2"]
            value = row["spearman_rho"]
            matrix.loc[left, right] = matrix.loc[right, left] = value
        image = ax.pcolormesh(
            np.arange(len(labels) + 1),
            np.arange(len(labels) + 1),
            matrix.to_numpy(),
            cmap="RdBu_r",
            vmin=-1,
            vmax=1,
            edgecolors="white",
            linewidth=0.25,
            shading="flat",
        )
        corr_images.append(image)
        n = int(data["n_pairwise"].iloc[0])
        ax.set_title(f"{cohort} (n={n})")
        ax.set_xlim(0, len(labels))
        ax.set_ylim(len(labels), 0)
        ax.set_xticks(np.arange(len(labels)) + 0.5, labels=labels, rotation=45, ha="right", fontsize=9)
        ax.set_yticks(np.arange(len(labels)) + 0.5, labels=labels, fontsize=9)
        for i in range(len(labels)):
            for j in range(len(labels)):
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    f"{matrix.iloc[i, j]:.2f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                )
        if index == 0:
            ax.set_ylabel("C  Baseline UC score correlation")
    corr_axes = [fig.axes[-3], fig.axes[-2], fig.axes[-1]]
    colorbar_c = fig.colorbar(
        corr_images[0],
        ax=corr_axes,
        fraction=0.025,
        pad=0.02,
        boundaries=np.linspace(-1, 1, 101),
        label="Spearman rho",
    )
    colorbar_c.solids.set_rasterized(False)

    ax_d = fig.add_subplot(grid[2, :])
    atlas_order = atlas_scores["cell_type"].drop_duplicates().tolist()
    d_matrix = (
        atlas_scores.pivot(index="cell_type", columns="signature", values="score_mean_gene_z")
        .reindex(index=atlas_order, columns=labels)
    )
    im_d = ax_d.pcolormesh(
        np.arange(len(labels) + 1),
        np.arange(len(atlas_order) + 1),
        d_matrix.to_numpy(),
        cmap="RdBu_r",
        edgecolors="white",
        linewidth=0.25,
        shading="flat",
    )
    ax_d.set_title("D  Cell-type transcriptional enrichment")
    ax_d.set_xlim(0, len(labels))
    ax_d.set_ylim(len(atlas_order), 0)
    ax_d.set_xticks(np.arange(len(labels)) + 0.5, labels=labels, rotation=35, ha="right", fontsize=9)
    ax_d.set_yticks(np.arange(len(atlas_order)) + 0.5, labels=atlas_order, fontsize=9)
    iaf_row = atlas_order.index("Inflammatory fibroblast")
    ax_d.get_yticklabels()[iaf_row].set_fontweight("bold")
    ax_d.set_ylabel("GSE214695 reference cell group")
    colorbar_d = fig.colorbar(
        im_d,
        ax=ax_d,
        fraction=0.046,
        pad=0.04,
        boundaries=np.linspace(im_d.norm.vmin, im_d.norm.vmax, 101),
        label="Mean per-gene z across groups",
    )
    colorbar_d.solids.set_rasterized(False)

    fig.suptitle(
        "Inflammatory-fibroblast signature definitions and validation",
        fontsize=15,
        fontweight="bold",
    )
    fig.text(
        0.5,
        0.005,
        "Scores are descriptive. Atlas summaries pool cells across donors; no donor-level inference or treatment-response results are shown.",
        ha="center",
        fontsize=10,
    )
    fig.savefig(OUT / "supplementary_signature_validation.pdf")
    fig.savefig(OUT / "supplementary_signature_validation.svg")
    plt.close(fig)


def main() -> None:
    gene_lists, membership, overlap = build_signature_tables()
    score_data = pd.read_csv(ROOT / "data/scores.csv", index_col=0)
    stored_s1 = score_data
    stored_s2 = pd.read_csv(ROOT / "data/cell_scores.csv", index_col=0)

    correlation_data: list[dict[str, object]] = []
    cohort_sizes = []
    reproducibility_rows = []
    item_rest_rows = []
    expression_indexes: dict[str, set[str]] = {}
    rct_score_tables: dict[str, pd.DataFrame] = {}

    for trial, platform in [
        ("UNIFI", "GPL13158"),
        ("PURSUIT", "GPL13158"),
        ("ACT1", "GPL570"),
    ]:
        expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
        expression_indexes.setdefault(platform, set()).update(expression.index)
        metadata = score_data[score_data["trial"].eq(trial)].copy()
        metadata = metadata.loc[metadata.index.isin(expression.columns)]
        baseline_ids = metadata.index[metadata["arm"].isin(["drug", "placebo"])]
        raw_scores, used_genes, zscores = score_matrix(
            expression.loc[:, baseline_ids], baseline_ids
        )
        candidates = [gene for gene in marker_rank if gene in expression.index][:50]
        item_rest = expression.loc[candidates, baseline_ids].T
        item_rest = item_rest.sub(item_rest.mean(axis=0), axis=1).div(
            item_rest.std(axis=0).replace(0, np.nan), axis=1
        )
        for gene in candidates:
            rest_score = item_rest.drop(columns=gene).mean(axis=1)
            item_rest_r = float(np.corrcoef(item_rest[gene], rest_score)[0, 1])
            item_rest_rows.append(
                {
                    "cohort": trial,
                    "gene": gene,
                    "item_rest_r": item_rest_r,
                    "meets_0_5_threshold": item_rest_r >= 0.5,
                }
            )
        rct_score_tables[trial] = raw_scores.loc[baseline_ids, signature_order]
        correlation_data.extend(
            correlation_rows(trial, rct_score_tables[trial], overlap, zscores)
        )
        cohort_sizes.append(
            {
                "cohort": trial,
                "accession": {"UNIFI": "GSE206285", "PURSUIT": "GSE92415", "ACT1": "GSE23597"}[trial],
                "platform": platform,
                "n_baseline_UC": len(baseline_ids),
            }
        )

        s1_ids = baseline_ids.intersection(stored_s1.index)
        s1_diff = (
            raw_scores.loc[s1_ids, "S1"]
            - stored_s1.loc[s1_ids, "INFLAMMATORY_FIBROBLAST"]
        ).abs()
        dynamic_ids = baseline_ids.intersection(stored_s2.index)
        dynamic_diff = (
            raw_scores.loc[dynamic_ids, "S2_legacy_dynamic25"]
            - stored_s2.loc[dynamic_ids, "cell_Inflammatory_fibroblast"]
        ).abs()
        fixed_ids = baseline_ids.intersection(stored_s2.index)
        fixed_vs_stored = raw_scores.loc[fixed_ids, "S2"].corr(
            stored_s2.loc[fixed_ids, "cell_Inflammatory_fibroblast"], method="spearman"
        )
        fixed_vs_dynamic = raw_scores.loc[fixed_ids, "S2"].corr(
            raw_scores.loc[fixed_ids, "S2_legacy_dynamic25"], method="spearman"
        )
        reproducibility_rows.extend(
            [
                {
                    "cohort": trial,
                    "score_version": "S1",
                    "n_compared": len(s1_diff),
                    "max_abs_difference_from_saved_score": float(s1_diff.max()),
                    "spearman_with_saved_score": 1.0,
                },
                {
                    "cohort": trial,
                    "score_version": "S2_legacy_dynamic25",
                    "n_compared": len(dynamic_diff),
                    "max_abs_difference_from_saved_score": float(dynamic_diff.max()),
                    "spearman_with_saved_score": 1.0,
                },
                {
                    "cohort": trial,
                    "score_version": "S2_fixed_top25",
                    "n_compared": len(fixed_ids),
                    "max_abs_difference_from_saved_score": float(
                        (
                            raw_scores.loc[fixed_ids, "S2"]
                            - stored_s2.loc[fixed_ids, "cell_Inflammatory_fibroblast"]
                        ).abs().max()
                    ),
                    "spearman_with_saved_score": float(fixed_vs_stored),
                },
                {
                    "cohort": trial,
                    "score_version": "S2_fixed_vs_legacy",
                    "n_compared": len(fixed_ids),
                    "max_abs_difference_from_saved_score": float(
                        (
                            raw_scores.loc[fixed_ids, "S2"]
                            - raw_scores.loc[fixed_ids, "S2_legacy_dynamic25"]
                        ).abs().max()
                    ),
                    "spearman_with_saved_score": float(fixed_vs_dynamic),
                },
            ]
        )
        if s1_diff.max() > 1e-8 or dynamic_diff.max() > 1e-8:
            raise AssertionError(f"Existing score reproduction failed for {trial}.")

    external_cohorts = load_single_arm_cohorts()
    platform_by_cohort = {
        "PROgECT (GSE212849)": "GPL570",
        "Leuven IFX UC (GSE16879)": "GPL570",
        "Leuven vedolizumab (GSE73661)": "GPL6244",
        "Leuven IFX (GSE73661)": "GPL6244",
    }
    for name, platform, expression, ids in external_cohorts:
        ids = pd.Index(ids).intersection(expression.columns)
        expression_indexes.setdefault(platform, set()).update(expression.index)
        if len(ids) < 3:
            continue
        cohort_scores, _, zscores = score_matrix(expression.loc[:, ids], ids)
        cohort_scores = cohort_scores.loc[:, signature_order]
        correlation_data.extend(
            correlation_rows(name, cohort_scores, overlap, zscores)
        )
        cohort_sizes.append(
            {
                "cohort": name,
                "accession": name.split("(")[-1].rstrip(")"),
                "platform": platform,
                "n_baseline_UC": len(ids),
            }
        )

    correlations = pd.DataFrame(correlation_data)
    correlations.to_csv(OUT / "score_correlations_long.csv", index=False)
    item_rest_table = pd.DataFrame(item_rest_rows)
    item_rest_wide = item_rest_table.pivot(
        index="gene", columns="cohort", values="item_rest_r"
    )
    selected_core = set(
        item_rest_wide.index[
            (item_rest_wide[["UNIFI", "PURSUIT", "ACT1"]] >= 0.5).all(axis=1)
        ]
    )
    reconstructed_core = [
        gene for gene in marker_rank[:50] if gene in selected_core
    ]
    if reconstructed_core != core:
        raise AssertionError("S3 reconstruction from item-rest correlations did not match.")
    item_rest_table["selected_in_S3"] = item_rest_table["gene"].isin(core)
    item_rest_table.to_csv(OUT / "s3_item_rest_correlations.csv", index=False)
    cohort_sizes_table = pd.DataFrame(cohort_sizes)
    cohort_sizes_table.to_csv(OUT / "cohort_sample_sizes.csv", index=False)
    reproducibility = pd.DataFrame(reproducibility_rows)
    reproducibility.to_csv(OUT / "score_reproducibility.csv", index=False)

    correlations.to_csv(OUT / "overlap_and_score_concordance.csv", index=False)

    coverage, missing, selected_s2 = build_platform_tables(expression_indexes)
    atlas_scores, atlas_expression, atlas_summary = build_atlas_tables()
    build_figure(membership, overlap, correlations, atlas_scores)

    log_lines = [
        f"Run: {datetime.now().astimezone().isoformat(timespec='seconds')}",
        "Purpose: signature definition, score technical validation, score-score correlations, and atlas specificity only.",
        "No treatment-outcome models or treatment-response association tests were fit.",
        "No longitudinal or spatial data were analyzed.",
        "RCT scores were standardized per gene against baseline UC biopsies in both randomized arms.",
        "Single-arm cohorts were standardized per gene against baseline UC samples with response availability; outcome values were not used.",
        "Signature score: mean of available per-gene z scores; final model-scale score standardization is cohort-specific unit SD.",
        "Missing gene values were not imputed; zero-variance genes yield NaN z scores and pandas mean skips those genes.",
        "Legacy S2 uses the first 25 genes present from the ranked top-50 atlas list; fixed S2 uses the exact first 25 markers.",
        f"Baseline cohort sample sizes: {cohort_sizes_table.to_dict(orient='records')}",
        f"Fixed S2 coverage: {coverage[coverage.signature.eq('S2')][['platform','n_present','n_defined','missing_genes']].to_dict(orient='records')}",
        f"Missing marker detail: {missing[missing.signature.eq('S2')].to_dict(orient='records')}",
        f"S3 item-rest reconstruction from baseline expression exactly matches iaf_core_markers.json: {reconstructed_core == core} ({len(reconstructed_core)} genes).",
        f"Atlas group-mean input: {atlas_scores['cell_type'].nunique()} cell groups; donor-level rows are not present in the saved reference.",
        f"Output directory: {OUT}",
    ]
    (OUT / "run_log.txt").write_text("\n".join(log_lines) + "\n")

    print("Cohort sample sizes:")
    print(cohort_sizes_table.to_string(index=False))
    print("\nS2 platform coverage:")
    print(coverage[coverage["signature"].isin(["S2", "S2_legacy_dynamic25"])].to_string(index=False))
    print("\nScore reproduction:")
    print(reproducibility.to_string(index=False))
    print("\nCell-type specificity summary:")
    print(atlas_summary.to_string(index=False))
    print("\nStrong non-overlap score correlations:")
    print(
        correlations.sort_values("spearman_unique_components", ascending=False)
        .groupby("cohort", as_index=False)
        .head(3)
        [["cohort", "signature_1", "signature_2", "n_shared_genes",
          "n_unique_genes_1_present", "n_unique_genes_2_present",
          "spearman_rho", "spearman_unique_components"]]
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
