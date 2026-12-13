"""Phase 1 Step 2C: final signature comparison figure.

Visualization and documentation only. Every number drawn here is read from the
Step 2 / Step 2B result tables; nothing is recomputed from expression data, no
outcome is used, and no hypothesis test is performed. The only derived quantity
is the hierarchical clustering ORDER of the UNIFI correlation matrix, which is a
display ordering and not an inference.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[2]
STEP2B = ROOT / "manuscript_restructure/phase1_step2b"
OUT = Path(__file__).resolve().parent
TABLES = OUT / "Figure2_source_tables"
TABLES.mkdir(parents=True, exist_ok=True)

COHORTS = ["UNIFI", "PURSUIT", "ACT1"]
PRINCIPAL = ["S2", "S1", "S3", "IL11", "Arijs-5", "Li-5"]
COMPARATOR = "Fibroblast_identity_25"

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

SHORT = {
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

# Signatures whose genes come from the GSE214695 atlas that is also used for the
# cell-type characterisation in panel C. Their panel C profile is circular by
# construction and is not independent validation.
SAME_ATLAS = {"S2", "S3", COMPARATOR}

CELL_SHORT = {
    "Inflammatory colonocyte": "Infl. colonocyte",
    "Inflammatory fibroblast": "Infl. fibroblast",
    "Myofibroblast/pericyte": "Myofibro./pericyte",
    "Inflammatory monocyte/macrophage": "Infl. mono/macrophage",
    "Resident macrophage": "Resident macroph.",
    "CD8/cytotoxic T cell": "CD8/cytotoxic T",
}

ORIGIN = {
    "S1": "Project mechanism set, gene_sets.json",
    "S2": "GSE214695 atlas (Garrido-Trigo 2023)",
    "S3": "GSE214695 atlas top-50, filtered in trial baselines",
    "IL11": "Single gene",
    "Arijs-5": "Arijs 2009, Gut",
    "Li-5": "Li 2026, JCI Insight",
    COMPARATOR: "GSE214695 atlas, generic fibroblast",
    "Friedrich_M4": "Friedrich 2021, Nat Med (WGCNA module)",
    "Friedrich_M5": "Friedrich 2021, Nat Med (WGCNA module)",
}
BASIS = {
    "S1": "Biological mechanism",
    "S2": "Cellular identity (scRNA-seq atlas)",
    "S3": "Cellular identity + trial baseline expression",
    "IL11": "Biological mechanism (single marker)",
    "Arijs-5": "Treatment non-response",
    "Li-5": "Treatment non-response",
    COMPARATOR: "Cellular identity (scRNA-seq atlas)",
    "Friedrich_M4": "Bulk co-expression module",
    "Friedrich_M5": "Bulk co-expression module",
}
RESPONSE_USED = {
    "S1": "No, but provenance incomplete",
    "S2": "No",
    "S3": "No (baseline expression only)",
    "IL11": "No",
    "Arijs-5": "Yes",
    "Li-5": "Yes",
    COMPARATOR: "No",
    "Friedrich_M4": "No (response tested downstream)",
    "Friedrich_M5": "No (response tested downstream)",
}
SCORING = {
    "Arijs-5": "mean z; not the original PAM classifier",
    "Li-5": "mean z; not the original feature model",
    "Friedrich_M4": "mean z; not the published eigengene",
    "Friedrich_M5": "mean z; not the published eigengene",
}
THOMAS_ORIGIN = "Thomas 2024, Nat Immunol (cell-state DE)"
THOMAS_BASIS = "Cell-state DE list; unsigned, direction unresolved"
THOMAS_RESPONSE = "Yes (outcome-associated baseline DE)"
THOMAS_SCORING = "mean z of an unsigned DE list; not a published score"

# ----------------------------------------------------------------- input data
manifest = pd.read_csv(STEP2B / "signature_source_manifest.csv")
manifest = manifest[manifest["included_in_descriptive_scores"] == "yes"].copy()
overlap = pd.read_csv(STEP2B / "extended_gene_overlap.csv")
celltype = pd.read_csv(STEP2B / "extended_celltype_specificity.csv")
scorecorr = pd.read_csv(STEP2B / "extended_score_correlations.csv")

SIGNATURES = list(manifest["signature"])
assert len(SIGNATURES) == 16, SIGNATURES


def nice(name: str) -> str:
    return SHORT.get(name, name)


def is_thomas(name: str) -> bool:
    return name.startswith("Thomas_UC_")


def corr_matrix(cohort: str, column: str = "spearman_rho") -> pd.DataFrame:
    """Square matrix from the stored pairwise table; diagonal set to 1."""
    rows = scorecorr[scorecorr["cohort"] == cohort]
    matrix = pd.DataFrame(np.nan, index=SIGNATURES, columns=SIGNATURES, dtype=float)
    for _, row in rows.iterrows():
        a, b, value = row["signature_1"], row["signature_2"], row[column]
        if a in matrix.index and b in matrix.columns:
            matrix.loc[a, b] = value
            matrix.loc[b, a] = value
    for name in SIGNATURES:
        matrix.loc[name, name] = 1.0
    return matrix


unifi = corr_matrix("UNIFI")
distance = 1 - unifi.to_numpy(dtype=float)
np.fill_diagonal(distance, 0.0)
distance = (distance + distance.T) / 2
ORDER = [SIGNATURES[i] for i in leaves_list(linkage(squareform(distance, checks=False), method="average"))]

# --------------------------------------------------------------- source tables
panel_a = pd.DataFrame(
    [
        {
            "signature": name,
            "display_name": nice(name),
            "n_genes": int(row["gene_count"]),
            "origin": THOMAS_ORIGIN if is_thomas(name) else ORIGIN[name],
            "derivation_basis": THOMAS_BASIS if is_thomas(name) else BASIS[name],
            "response_labels_used_in_construction": THOMAS_RESPONSE
            if is_thomas(name)
            else RESPONSE_USED[name],
            "project_scoring": THOMAS_SCORING
            if is_thomas(name)
            else SCORING.get(name, "mean z of measured genes"),
            "same_atlas_as_panel_C": name in SAME_ATLAS,
            "source_status": row["status"],
        }
        for name, row in manifest.set_index("signature").iterrows()
    ]
)
panel_a.to_csv(TABLES / "panelA_signature_overview.csv", index=False)

panel_b_sets = PRINCIPAL + [COMPARATOR]
panel_b = overlap[
    overlap["signature_1"].isin(panel_b_sets) & overlap["signature_2"].isin(panel_b_sets)
].copy()
panel_b.to_csv(TABLES / "panelB_gene_overlap.csv", index=False)

celltype.to_csv(TABLES / "panelC_celltype_characterisation.csv", index=False)

for cohort in COHORTS:
    corr_matrix(cohort).reindex(index=ORDER, columns=ORDER).to_csv(
        TABLES / f"panelD_correlation_matrix_{cohort}.csv"
    )
pd.DataFrame({"clustered_order_from_UNIFI": ORDER}).to_csv(
    TABLES / "panelD_signature_order.csv", index=False
)

panel_e = scorecorr[
    scorecorr["cohort"].isin(COHORTS)
    & scorecorr["signature_1"].isin(PRINCIPAL)
    & scorecorr["signature_2"].isin(PRINCIPAL)
][
    [
        "cohort",
        "signature_1",
        "signature_2",
        "shared_gene_count",
        "n_genes_1_unique_mapped",
        "n_genes_2_unique_mapped",
        "spearman_rho",
        "spearman_rho_unique_components",
    ]
].copy()
panel_e.to_csv(TABLES / "panelE_shared_gene_sensitivity.csv", index=False)

# ---------------------------------------------------------------------- figure
DIVERGING = plt.get_cmap("RdBu_r")
SEQUENTIAL = plt.get_cmap("Blues")
INK = "#333333"
ACCENT = "#D55E00"
GREY = "#999999"

fig = plt.figure(figsize=(18.5, 25.5))
grid = fig.add_gridspec(
    4, 3, height_ratios=[5.6, 4.8, 6.6, 4.4], hspace=0.34, wspace=0.3
)
fig.subplots_adjust(left=0.055, right=0.975, top=0.965, bottom=0.035)

# -------- Panel A: overview table
axA = fig.add_subplot(grid[0, :])
axA.set_axis_off()
axA.set_title(
    "A  Signature definitions included in the comparison", loc="left", fontweight="bold"
)
columns = [
    ("Signature", 0.000),
    ("Genes", 0.150),
    ("Origin", 0.195),
    ("Derivation basis", 0.470),
    ("Response labels used?", 0.735),
    ("Project scoring", 0.880),
]
panel_a_display = panel_a.set_index("signature").reindex(
    PRINCIPAL + [COMPARATOR, "Friedrich_M4", "Friedrich_M5"]
    + [s for s in SIGNATURES if is_thomas(s)]
)
rows = len(panel_a_display)
top, step = 0.93, 0.055
for label, x in columns:
    axA.text(x, top + 0.045, label, fontsize=8, fontweight="bold", va="bottom")
axA.plot([0, 1], [top + 0.030, top + 0.030], color=INK, lw=0.8)
for index, (name, row) in enumerate(panel_a_display.iterrows()):
    y = top - index * step
    if index % 2 == 0:
        axA.add_patch(
            matplotlib.patches.Rectangle(
                (-0.004, y - 0.014),
                1.008,
                step * 0.86,
                facecolor="#F4F4F4",
                edgecolor="none",
                zorder=0,
            )
        )
    marker = " ●" if row["same_atlas_as_panel_C"] else ""
    values = [
        row["display_name"] + marker,
        str(row["n_genes"]),
        row["origin"],
        row["derivation_basis"],
        row["response_labels_used_in_construction"],
        row["project_scoring"],
    ]
    for (_, x), value in zip(columns, values):
        axA.text(x, y, value, fontsize=6.8, va="baseline", color=INK, zorder=2)
axA.set_xlim(-0.01, 1.01)
axA.set_ylim(top - rows * step - 0.02, top + 0.10)
axA.text(
    0,
    top - rows * step - 0.005,
    "● genes drawn from the GSE214695 atlas that is also used for the cell-type characterisation in panel C.  "
    "S1 provenance is incomplete: no per-gene source or selection rule was recovered, and outcome independence is documented but not independently verifiable.  "
    "Arijs-5 and Li-5 were selected using treatment-response labels, and the project mean-z score is not their original classifier.  "
    "Thomas lists are unsigned differential-expression subsets with unresolved direction and are not validated cell-state activity scores.",
    fontsize=6.6,
    va="top",
    color="#555555",
)

# -------- Panel B: gene overlap among the principal definitions
axB = fig.add_subplot(grid[1, 0])
sets_b = panel_b_sets
counts = pd.DataFrame(0, index=sets_b, columns=sets_b, dtype=float)
jaccard = pd.DataFrame(np.nan, index=sets_b, columns=sets_b, dtype=float)
sizes = panel_a.set_index("signature")["n_genes"]
for _, row in panel_b.iterrows():
    a, b = row["signature_1"], row["signature_2"]
    counts.loc[a, b] = counts.loc[b, a] = row["shared_gene_count"]
    jaccard.loc[a, b] = jaccard.loc[b, a] = row["jaccard"]
for name in sets_b:
    counts.loc[name, name] = sizes[name]
    jaccard.loc[name, name] = 1.0
for i, a in enumerate(sets_b):
    for j, b in enumerate(sets_b):
        if j > i:
            continue
        value = jaccard.loc[a, b]
        axB.add_patch(
            matplotlib.patches.Rectangle(
                (j, i),
                1,
                1,
                facecolor=SEQUENTIAL(0.12 + 0.78 * value) if i != j else "#E8E8E8",
                edgecolor="white",
                lw=0.8,
            )
        )
        if i == j:
            axB.text(j + 0.5, i + 0.5, f"{int(counts.loc[a, b])}\ngenes", ha="center",
                     va="center", fontsize=6.2, color=INK)
        else:
            axB.text(j + 0.5, i + 0.38, f"{int(counts.loc[a, b])}", ha="center",
                     va="center", fontsize=7.6,
                     color="white" if value > 0.33 else INK)
            axB.text(j + 0.5, i + 0.68, f"J={value:.2f}", ha="center", va="center",
                     fontsize=5.6, color="white" if value > 0.33 else "#666666")
axB.set_xlim(0, len(sets_b))
axB.set_ylim(len(sets_b), 0)
axB.set_xticks(np.arange(len(sets_b)) + 0.5, [nice(s) for s in sets_b], rotation=40, ha="right")
axB.set_yticks(np.arange(len(sets_b)) + 0.5, [nice(s) for s in sets_b])
axB.tick_params(length=0)
for spine in axB.spines.values():
    spine.set_visible(False)
axB.set_title("B  Gene membership and overlap", loc="left", fontweight="bold")
axB.text(
    0,
    len(sets_b) + 1.35,
    "Diagonal: genes in the definition. Off-diagonal: shared gene count with the\n"
    "Jaccard index below it; shading is the Jaccard index. Overlap is a property of\n"
    "the gene lists and does not by itself explain score concordance (panel E).",
    fontsize=6.6,
    color="#555555",
    va="top",
)

# -------- Panel C: cell-type characterisation
axC = fig.add_subplot(grid[1, 1:])
cell_order = list(celltype["cell_type"].drop_duplicates())
pivot = celltype.pivot(index="signature", columns="cell_type", values="mean_gene_z").reindex(
    index=panel_a_display.index, columns=cell_order
)
values = pivot.to_numpy(dtype=float)
limit = float(np.nanmax(np.abs(values)))
norm = matplotlib.colors.Normalize(-limit, limit)
for i in range(values.shape[0]):
    for j in range(values.shape[1]):
        value = values[i, j]
        axC.add_patch(
            matplotlib.patches.Rectangle(
                (j, i),
                1,
                1,
                facecolor=DIVERGING(norm(value)) if np.isfinite(value) else "#EDEDED",
                edgecolor="white",
                lw=0.4,
            )
        )
axC.set_xlim(0, values.shape[1])
axC.set_ylim(values.shape[0], 0)
axC.set_xticks(
    np.arange(values.shape[1]) + 0.5,
    [CELL_SHORT.get(c, c) for c in cell_order],
    rotation=45,
    ha="right",
)
axC.set_yticks(
    np.arange(values.shape[0]) + 0.5,
    [nice(s) + (" ●" if s in SAME_ATLAS else "") for s in panel_a_display.index],
)
axC.tick_params(length=0)
for spine in axC.spines.values():
    spine.set_visible(False)
axC.set_title("C  Expression in the GSE214695 cell-type reference", loc="left", fontweight="bold")
bar = fig.colorbar(
    matplotlib.cm.ScalarMappable(norm=norm, cmap=DIVERGING), ax=axC, fraction=0.016, pad=0.012
)
bar.set_label("Mean gene z across cell groups")
bar.solids.set_rasterized(False)
axC.text(
    0,
    values.shape[0] + 3.9,
    "Pooled mean CPM per annotated cell group, not donor-level, and not an abundance estimate. ● marks definitions whose genes were taken\n"
    "from this same atlas: for those rows the profile is circular by construction and is not independent validation. A high value in a cell group\n"
    "does not establish that a bulk score measures that cell type.",
    fontsize=6.6,
    color="#555555",
    va="top",
)

# -------- Panel D: full concordance matrices
axes_d = []
for index, cohort in enumerate(COHORTS):
    ax = fig.add_subplot(grid[2, index])
    axes_d.append(ax)
    matrix = corr_matrix(cohort).reindex(index=ORDER, columns=ORDER).to_numpy(dtype=float)
    norm_d = matplotlib.colors.Normalize(-1, 1)
    for i in range(len(ORDER)):
        for j in range(len(ORDER)):
            value = matrix[i, j]
            ax.add_patch(
                matplotlib.patches.Rectangle(
                    (j, i),
                    1,
                    1,
                    facecolor=DIVERGING(norm_d(value)) if np.isfinite(value) else "#EDEDED",
                    edgecolor="white",
                    lw=0.3,
                )
            )
            if np.isfinite(value):
                ax.text(
                    j + 0.5,
                    i + 0.5,
                    f"{value:.2f}".replace("0.", ".").replace("-.", "-."),
                    ha="center",
                    va="center",
                    fontsize=4.2,
                    color="white" if abs(value) > 0.62 else INK,
                )
    ax.set_xlim(0, len(ORDER))
    ax.set_ylim(len(ORDER), 0)
    ax.set_xticks(np.arange(len(ORDER)) + 0.5, [nice(s) for s in ORDER], rotation=45, ha="right",
                  fontsize=5.6)
    ax.set_yticks(
        np.arange(len(ORDER)) + 0.5,
        [nice(s) for s in ORDER] if index == 0 else [],
        fontsize=5.6,
    )
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    n_samples = int(scorecorr.loc[scorecorr["cohort"] == cohort, "n_samples"].iloc[0])
    ax.set_title(
        f"{'D  ' if index == 0 else ''}{cohort} (n={n_samples})", loc="left", fontweight="bold" if index == 0 else "normal"
    )
bar_d = fig.colorbar(
    matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(-1, 1), cmap=DIVERGING),
    ax=axes_d,
    fraction=0.015,
    pad=0.012,
)
bar_d.set_label("Spearman rho")
bar_d.solids.set_rasterized(False)
axes_d[0].text(
    0,
    len(ORDER) + 5.0,
    "All 16 scored definitions, within-cohort Spearman correlations of the baseline scores. Signature order is the average-linkage "
    "clustering of 1 minus Spearman rho in UNIFI and is held fixed for PURSUIT and ACT1. Colour scale -1 to +1 in all three panels. "
    "Coefficients are shown without significance marks; no test is performed.",
    fontsize=6.6,
    color="#555555",
    va="top",
)

# -------- Panel E: shared-gene sensitivity
pairs = [
    (a, b)
    for i, a in enumerate(PRINCIPAL)
    for b in PRINCIPAL[i + 1 :]
]
for index, cohort in enumerate(COHORTS):
    ax = fig.add_subplot(grid[3, index])
    rows = panel_e[panel_e["cohort"] == cohort].set_index(["signature_1", "signature_2"])
    ypos = np.arange(len(pairs))[::-1].astype(float)
    labels = []
    for y, (a, b) in zip(ypos, pairs):
        row = rows.loc[(a, b)] if (a, b) in rows.index else rows.loc[(b, a)]
        full = float(row["spearman_rho"])
        unique = float(row["spearman_rho_unique_components"])
        labels.append(f"{nice(a)} - {nice(b)}  ({int(row['shared_gene_count'])} shared)")
        if np.isfinite(unique):
            ax.plot([unique, full], [y, y], color="#CCCCCC", lw=1.0, zorder=1)
            ax.plot(unique, y, "o", color=ACCENT, ms=4.5, zorder=3)
        else:
            ax.text(
                0.995,
                y,
                "not computable",
                fontsize=5.6,
                color=GREY,
                ha="right",
                va="center",
                transform=ax.get_yaxis_transform(),
            )
        ax.plot(full, y, "o", color=GREY, ms=4.5, zorder=2)
    ax.set_yticks(ypos, labels if index == 0 else [], fontsize=6)
    ax.set_xlim(0.4, 1.02)
    ax.set_ylim(-0.8, len(pairs) - 0.2)
    ax.set_xlabel("Spearman rho between scores")
    ax.set_title(
        f"{'E  ' if index == 0 else ''}{cohort}", loc="left", fontweight="bold" if index == 0 else "normal"
    )
    ax.grid(axis="x", alpha=0.2)
    if index == 0:
        ax.legend(
            handles=[
                matplotlib.lines.Line2D([], [], color=GREY, marker="o", ls="none", label="all genes"),
                matplotlib.lines.Line2D(
                    [], [], color=ACCENT, marker="o", ls="none", label="shared genes removed from both"
                ),
            ],
            frameon=False,
            fontsize=6.4,
            loc="lower left",
        )

fig.suptitle(
    "Figure 2. Inflammatory fibroblast and treatment non-response signature definitions: origin, overlap and concordance",
    fontsize=13,
    y=0.985,
)
fig.text(
    0.004,
    0.004,
    "All values are taken from the Step 2 and Step 2B result tables; nothing was recomputed from expression data for this figure and no outcome data were used. "
    "Scores are unweighted means of within-cohort gene z-scores. Panel E: pairs in which one definition retains no unique measured gene after removal are marked not computable. "
    "Cohort sizes: UNIFI n=550, PURSUIT n=87, ACT1 n=44.",
    fontsize=7,
    color="#555555",
    va="bottom",
)

fig.savefig(OUT / "Figure2.pdf", bbox_inches="tight")
fig.savefig(OUT / "Figure2.svg", bbox_inches="tight")
plt.close(fig)

print("signatures:", len(SIGNATURES))
print("clustered order:", ORDER)
print("source tables:", sorted(p.name for p in TABLES.glob("*.csv")))
print("output:", OUT)
