"""Phase 2 Step 4: unadjusted signature-outcome associations within each arm.

Univariable logistic regression of the induction endpoint on one standardized
signature score, fitted separately in each cohort and each randomized arm. No
covariate, no interaction term, no arm comparison, no pooling, no subgroup.

Estimation is ordinary maximum-likelihood logistic regression throughout. No
penalized or alternative estimator is substituted anywhere: models that fail to
converge, or that show separation, are reported with their status rather than
replaced.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
STEP2B = ROOT / "manuscript_restructure/phase1_step2b"
STEP2C = ROOT / "manuscript_restructure/phase1_step2c"
STEP2D = ROOT / "manuscript_restructure/phase1_step2d"
OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)

COHORTS = ["UNIFI", "PURSUIT", "ACT1"]
ENDPOINT = {
    "UNIFI": ("Mucosal healing, week 8 (deposited label)", "week 8"),
    "PURSUIT": ("Clinical response, week 6", "week 6"),
    "ACT1": ("Clinical response, week 8", "week 8"),
}
ARM_LABEL = {
    "UNIFI": {"drug": "Ustekinumab", "placebo": "Placebo"},
    "PURSUIT": {"drug": "Golimumab", "placebo": "Placebo"},
    "ACT1": {"drug": "Infliximab", "placebo": "Placebo"},
}
DRUG_COLOUR = "#347CA5"
PLACEBO_COLOUR = "#D19A28"
INK = "#333333"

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

# ---------------------------------------------------------------- definitions
overview = pd.read_csv(STEP2C / "Figure2_source_tables/panelA_signature_overview.csv")
# Step 2C hierarchy order, as displayed in Figure 2 panel A
HIERARCHY = ["S2", "S1", "S3", "IL11", "Arijs-5", "Li-5", "Fibroblast_identity_25",
             "Friedrich_M4", "Friedrich_M5"]
SIGNATURES = HIERARCHY + [s for s in overview["signature"] if s not in HIERARCHY]
DISPLAY = dict(zip(overview["signature"], overview["display_name"]))
assert len(SIGNATURES) == 16

membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
SIGNATURE_GENES = {
    name: list(dict.fromkeys(group["gene"].dropna().astype(str)))
    for name, group in membership.groupby("signature", sort=False)
}
assert set(SIGNATURES) <= set(SIGNATURE_GENES)

# ------------------------------------------------------------------- scoring
def load_cohort(trial: str) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    metadata = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    metadata = metadata[metadata["arm"].isin(["drug", "placebo"])].copy()
    if metadata["patient"].nunique() != len(metadata):
        raise ValueError(f"{trial}: baseline rows are not unique patients")
    expression = expression.loc[:, metadata.index]
    zscores = expression.sub(expression.mean(axis=1), axis=0).div(
        expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0
    )
    coverage: dict[str, list[str]] = {}
    for name in SIGNATURES:
        genes = SIGNATURE_GENES[name]
        present = [g for g in genes if g in zscores.index]
        coverage[name] = present
        raw = zscores.loc[present].mean(axis=0)
        # Standardized across the ENTIRE baseline population of the cohort,
        # both arms together, before any arm is separated out.
        metadata[name] = (raw - raw.mean()) / raw.std(ddof=1)
    return metadata, coverage


cohorts: dict[str, pd.DataFrame] = {}
coverages: dict[str, dict[str, list[str]]] = {}
for trial in COHORTS:
    cohorts[trial], coverages[trial] = load_cohort(trial)

# --------------------------------------------------- Task 1: population check
step2d = pd.read_csv(STEP2D / "existing_cohort_outcome_counts.csv")
PRINCIPAL_2D = {
    "UNIFI": "week-8 mucosal healing (deposited label)",
    "PURSUIT": "clinical response",
    "ACT1": "clinical response",
}
population_rows = []
for trial in COHORTS:
    data = cohorts[trial]
    endpoint, timing = ENDPOINT[trial]
    reference = step2d[
        (step2d["trial"] == trial)
        & (step2d["endpoint"] == PRINCIPAL_2D[trial])
        & (step2d["assessment_time"] == timing)
    ]
    for arm in ["drug", "placebo"]:
        subset = data[data["arm"] == arm]
        observed = subset["outcome"].notna()
        responders = int(subset.loc[observed, "outcome"].sum())
        reference_arm = reference[reference["arm"].str.contains(
            "placebo" if arm == "placebo" else "|".join(
                ["ustekinumab", "golimumab", "infliximab", "drug"]
            )
        )]
        expected_n = int(reference_arm["endpoint_complete_n"].iloc[0]) if len(reference_arm) else -1
        expected_r = int(reference_arm["responders"].iloc[0]) if len(reference_arm) else -1
        population_rows.append(
            {
                "cohort": trial,
                "arm": arm,
                "arm_label": ARM_LABEL[trial][arm],
                "endpoint": endpoint,
                "assessment_time": timing,
                "unique_patients_with_expression": len(subset),
                "outcome_observed": int(observed.sum()),
                "outcome_missing": int((~observed).sum()),
                "favourable_outcome_events": responders,
                "non_events": int(observed.sum()) - responders,
                "event_fraction": responders / int(observed.sum()),
                "step2d_expected_complete_n": expected_n,
                "step2d_expected_responders": expected_r,
                "matches_step2d": bool(expected_n == int(observed.sum()) and expected_r == responders),
            }
        )
population = pd.DataFrame(population_rows)
population.to_csv(OUT / "analytical_population.csv", index=False)
assert population["matches_step2d"].all(), population

# ------------------------------------------- Task 2: unadjusted associations
def fit_one(y: np.ndarray, x: np.ndarray) -> dict[str, object]:
    """Unpenalized logistic regression of y on one standardized predictor."""
    design = sm.add_constant(x.reshape(-1, 1), has_constant="add")
    separated = (x[y == 1].min() > x[y == 0].max()) or (x[y == 1].max() < x[y == 0].min())
    result: dict[str, object] = {
        "n": int(len(y)),
        "events": int(y.sum()),
        "non_events": int(len(y) - y.sum()),
        "estimator": "maximum-likelihood logistic regression (statsmodels Logit, Newton)",
        "complete_separation_in_predictor": bool(separated),
    }
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = sm.Logit(y, design).fit(disp=0, maxiter=200)
        beta = float(model.params[1])
        se = float(model.bse[1])
        converged = bool(model.mle_retvals.get("converged", False))
        result.update(
            {
                "converged": converged,
                "log_odds_ratio": beta,
                "standard_error": se,
                "odds_ratio": float(np.exp(beta)),
                "ci_low": float(np.exp(beta - 1.959963985 * se)),
                "ci_high": float(np.exp(beta + 1.959963985 * se)),
                "p_value": float(model.pvalues[1]),
            }
        )
        unstable = (not converged) or separated or abs(beta) > 5 or se > 5
        result["estimate_flag"] = (
            "unstable: "
            + ", ".join(
                filter(
                    None,
                    [
                        None if converged else "did not converge",
                        "complete separation in the predictor" if separated else None,
                        "|log OR| > 5" if abs(beta) > 5 else None,
                        "SE > 5" if se > 5 else None,
                    ],
                )
            )
            if unstable
            else "stable"
        )
    except Exception as error:  # noqa: BLE001 - reported, never silently replaced
        result.update(
            {
                "converged": False,
                "log_odds_ratio": np.nan,
                "standard_error": np.nan,
                "odds_ratio": np.nan,
                "ci_low": np.nan,
                "ci_high": np.nan,
                "p_value": np.nan,
                "estimate_flag": f"not estimable: {type(error).__name__}",
            }
        )
    return result


rows = []
for trial in COHORTS:
    data = cohorts[trial]
    endpoint, timing = ENDPOINT[trial]
    for arm in ["drug", "placebo"]:
        subset = data[(data["arm"] == arm) & data["outcome"].notna()]
        y = subset["outcome"].to_numpy(dtype=float)
        for name in SIGNATURES:
            x = subset[name].to_numpy(dtype=float)
            rows.append(
                {
                    "cohort": trial,
                    "arm": arm,
                    "arm_label": ARM_LABEL[trial][arm],
                    "endpoint": endpoint,
                    "assessment_time": timing,
                    "signature": name,
                    "display_name": DISPLAY[name],
                    "n_genes_defined": len(SIGNATURE_GENES[name]),
                    "n_genes_measured": len(coverages[trial][name]),
                    "model": "outcome ~ standardized signature score",
                    "scale": "odds ratio per 1 SD of the score in the whole cohort",
                    **fit_one(y, x),
                }
            )
associations = pd.DataFrame(rows)

# BH across the 16 signatures within each cohort and arm, for the principal endpoint
associations["q_value_bh_within_cohort_arm"] = np.nan
for (_, _), index in associations.groupby(["cohort", "arm"]).groups.items():
    pvalues = associations.loc[index, "p_value"]
    usable = pvalues.notna()
    if usable.any():
        associations.loc[pvalues.index[usable], "q_value_bh_within_cohort_arm"] = (
            stats.false_discovery_control(pvalues[usable].to_numpy(), method="bh")
        )
associations["bh_family"] = "16 signatures within this cohort and arm, principal endpoint"
associations.to_csv(OUT / "unadjusted_arm_associations.csv", index=False)

# ------------------------------------------------------- Task 3: forest plot
fig = plt.figure(figsize=(13.5, 7.6))
grid = fig.add_gridspec(1, 3, wspace=0.12)
fig.subplots_adjust(left=0.175, right=0.985, top=0.855, bottom=0.165)
ypos = np.arange(len(SIGNATURES))[::-1].astype(float)
for index, trial in enumerate(COHORTS):
    ax = fig.add_subplot(grid[0, index])
    for arm, colour, offset, marker in (
        ("drug", DRUG_COLOUR, 0.19, "o"),
        ("placebo", PLACEBO_COLOUR, -0.19, "s"),
    ):
        subset = associations[
            (associations["cohort"] == trial) & (associations["arm"] == arm)
        ].set_index("signature").reindex(SIGNATURES)
        counts = population[(population["cohort"] == trial) & (population["arm"] == arm)].iloc[0]
        label = (
            f"{ARM_LABEL[trial][arm]}  n={counts['outcome_observed']}, "
            f"{counts['favourable_outcome_events']} events"
        )
        for y, (_, row) in zip(ypos, subset.iterrows()):
            if not np.isfinite(row["odds_ratio"]):
                continue
            ax.plot(
                [row["ci_low"], row["ci_high"]],
                [y + offset, y + offset],
                color=colour,
                lw=1.1,
                solid_capstyle="butt",
                zorder=2,
            )
            if str(row["estimate_flag"]).startswith("unstable"):
                ax.plot(row["odds_ratio"], y + offset, marker=marker, ms=4.6, mfc="white",
                        mec=colour, mew=1.1, zorder=3)
            else:
                ax.plot(row["odds_ratio"], y + offset, marker=marker, ms=4.2, color=colour,
                        mec="white", mew=0.5, zorder=3)
        ax.plot([], [], marker=marker, color=colour, lw=1.1, label=label)
    ax.axvline(1, color=INK, lw=0.9, ls="--", zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(0.018, 32)
    ax.set_xticks([0.02, 0.1, 0.5, 1, 2, 10, 25],
                  ["0.02", "0.1", "0.5", "1", "2", "10", "25"])
    ax.set_yticks(ypos, [DISPLAY[s] for s in SIGNATURES] if index == 0 else [])
    ax.set_ylim(-0.8, len(SIGNATURES) - 0.2)
    ax.set_xlabel("Odds ratio per 1 SD of the score")
    endpoint, _ = ENDPOINT[trial]
    ax.set_title(f"{trial}\n{endpoint}", loc="left", fontsize=8.4)
    ax.grid(axis="x", alpha=0.18)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.085), frameon=False, fontsize=6.6)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
fig.suptitle(
    "Figure 4. Unadjusted association of each signature with the induction endpoint, within randomized arm",
    fontsize=11,
    y=0.965,
)
fig.text(
    0.004,
    0.004,
    "Univariable logistic regression of the endpoint on one standardized signature score, fitted separately in each cohort and arm; favourable outcome coded 1. "
    "Odds ratios are per 1 SD of the score, standardized across the whole baseline population of that cohort before the arms were separated. Bars are 95% Wald confidence intervals. "
    "Open symbols mark estimates flagged unstable (non-convergence or separation); see unadjusted_arm_associations.csv for the flag and the BH q-value. "
    "The 16 definitions are highly correlated and are not independent replications. No arm comparison, pooling or adjustment is shown.",
    fontsize=6.4,
    color="#555555",
    va="bottom",
)
fig.savefig(OUT / "Figure4_unadjusted.pdf", bbox_inches="tight")
fig.savefig(OUT / "Figure4_unadjusted.svg", bbox_inches="tight")
plt.close(fig)

# ------------------------------------------- supplementary: distributions
SHOWN = ["S2", "S1", "Li-5"]
fig, axes = plt.subplots(3, 3, figsize=(12.5, 9.6), sharey="row")
fig.subplots_adjust(left=0.085, right=0.985, top=0.885, bottom=0.115, hspace=0.42, wspace=0.12)
for row, name in enumerate(SHOWN):
    for column, trial in enumerate(COHORTS):
        ax = axes[row, column]
        data = cohorts[trial]
        data = data[data["outcome"].notna()]
        groups, labels, colours = [], [], []
        for arm, colour in (("drug", DRUG_COLOUR), ("placebo", PLACEBO_COLOUR)):
            for value, tag in ((0.0, "no event"), (1.0, "event")):
                values = data.loc[(data["arm"] == arm) & (data["outcome"] == value), name]
                groups.append(values.to_numpy(dtype=float))
                labels.append(f"{ARM_LABEL[trial][arm]}\n{tag}\nn={len(values)}")
                colours.append(colour)
        positions = np.arange(len(groups), dtype=float)
        parts = ax.violinplot(groups, positions=positions, widths=0.8, showextrema=False)
        for body, colour in zip(parts["bodies"], colours):
            body.set_facecolor(colour)
            body.set_alpha(0.25)
            body.set_edgecolor(colour)
        box = ax.boxplot(
            groups,
            positions=positions,
            widths=0.26,
            showfliers=False,
            patch_artist=True,
            medianprops={"color": INK, "lw": 1.1},
        )
        for patch, colour in zip(box["boxes"], colours):
            patch.set_facecolor("white")
            patch.set_edgecolor(colour)
        for position, values, colour in zip(positions, groups, colours):
            jitter = np.random.default_rng(4).normal(0, 0.055, size=len(values))
            ax.plot(position + jitter, values, "o", ms=2.1, color=colour, alpha=0.4,
                    mew=0, zorder=3)
        ax.set_xticks(positions, labels, fontsize=5.8)
        ax.grid(axis="y", alpha=0.15)
        if column == 0:
            ax.set_ylabel(f"{DISPLAY[name]} score (SD units)")
        endpoint, _ = ENDPOINT[trial]
        ax.set_title(f"{trial}: {endpoint}" if row == 0 else trial, fontsize=7.8, loc="left")
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
fig.suptitle(
    "Supplementary Figure 4. Distribution of three signature scores by outcome and randomized arm",
    fontsize=11,
    y=0.965,
)
fig.text(
    0.004,
    0.004,
    "Scores are standardized across the whole baseline population of each cohort, so the y axis is in SD units of that cohort. Violins show the distribution, boxes the median and interquartile range, "
    "whiskers 1.5 x IQR, and points are individual patients. Groups are defined by the deposited endpoint, with the favourable outcome labelled 'event'. "
    "Descriptive only: no test is performed and no comparison between arms is implied.",
    fontsize=6.4,
    color="#555555",
    va="bottom",
)
fig.savefig(OUT / "Supplementary_Figure4_distributions.pdf", bbox_inches="tight")
fig.savefig(OUT / "Supplementary_Figure4_distributions.svg", bbox_inches="tight")
plt.close(fig)

print(population.to_string(index=False))
print()
unstable = associations[~associations["estimate_flag"].eq("stable")]
print("rows:", len(associations), "| unstable or not estimable:", len(unstable))
if len(unstable):
    print(unstable[["cohort", "arm", "signature", "odds_ratio", "estimate_flag"]].to_string(index=False))
print("any q < 0.05:", int((associations["q_value_bh_within_cohort_arm"] < 0.05).sum()))
print("output:", OUT)

# ---------------------------------------------------------------- run log ----
import platform
import subprocess
from datetime import datetime, timezone

lines: list[str] = []
lines.append("Phase 2, Step 4 - unadjusted outcome associations in drug and placebo arms")
lines.append(f"script          : {Path(__file__).name}")
lines.append(f"run (UTC)       : {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}")
lines.append(f"python          : {platform.python_version()} ({platform.platform()})")
lines.append(
    "packages        : "
    f"numpy {np.__version__}, pandas {pd.__version__}, "
    f"statsmodels {sm.__version__}, scipy {__import__('scipy').__version__}, "
    f"matplotlib {matplotlib.__version__}"
)
lines.append("")
lines.append("INPUTS (read only, nothing modified)")
for label, path in [
    ("Step 2B scores", STEP2B),
    ("Step 2C hierarchy", STEP2C),
    ("Step 2D selection", STEP2D),
]:
    lines.append(f"  {label:<18} {path}")
lines.append("")
lines.append("ANALYTICAL POPULATION (cross-checked against Step 2D)")
for row in population.itertuples():
    lines.append(
        f"  {row.cohort:<8} {row.arm:<8} patients={row.unique_patients_with_expression:<4} "
        f"outcome_observed={row.outcome_observed:<4} missing={row.outcome_missing:<2} "
        f"events={row.favourable_outcome_events:<4} non_events={row.non_events:<4} "
        f"matches_step2d={row.matches_step2d}"
    )
lines.append(f"  all six cells match Step 2D: {bool(population['matches_step2d'].all())}")
lines.append("")
lines.append("MODELS")
lines.append(f"  models fitted            : {len(associations)} (3 cohorts x 2 arms x {len(SIGNATURES)} signatures)")
lines.append(f"  estimator                : {associations['estimator'].unique().tolist()}")
lines.append(f"  converged                : {int(associations['converged'].sum())} / {len(associations)}")
lines.append(f"  complete separation      : {int(associations['complete_separation_in_predictor'].sum())}")
lines.append(f"  flagged not stable       : {len(unstable)}")
lines.append(f"  estimator substitutions  : 0 (none permitted in this step)")
lines.append(
    "  BH families              : "
    f"{associations.groupby(['cohort', 'arm']).ngroups} "
    f"({associations['bh_family'].unique()[0]})"
)
lines.append(f"  q < 0.05                 : {int((associations['q_value_bh_within_cohort_arm'] < 0.05).sum())}")
for (trial, arm), block in associations.groupby(["cohort", "arm"], sort=False):
    lines.append(
        f"    {trial:<8} {arm:<8} q<0.05: {int((block['q_value_bh_within_cohort_arm'] < 0.05).sum()):>2}/16   "
        f"OR range {block['odds_ratio'].min():.3f}-{block['odds_ratio'].max():.3f}"
    )
lines.append("")
lines.append("OUTPUTS")
for name in [
    "analytical_population.csv",
    "unadjusted_arm_associations.csv",
    "Figure4_unadjusted.pdf",
    "Figure4_unadjusted.svg",
    "Supplementary_Figure4_distributions.pdf",
    "Supplementary_Figure4_distributions.svg",
]:
    path = OUT / name
    lines.append(f"  {name:<44} {path.stat().st_size:>8} bytes")
for name in ["Figure4_unadjusted.svg", "Supplementary_Figure4_distributions.svg"]:
    raster = (OUT / name).read_text().count("<image")
    lines.append(f"  raster elements in {name:<40} {raster}")
lines.append("")
lines.append("NOT DONE IN THIS STEP (by instruction)")
for item in [
    "covariate adjustment of any kind",
    "M0-M4 interaction or correction models",
    "formal comparison between arms or between cohorts",
    "pooled or meta-analytic estimates",
    "subgroup or prior anti-TNF stratification",
    "molecular inflammation adjustment",
    "new signature development or signature selection on outcome",
    "any additional hypothesis test",
]:
    lines.append(f"  - {item}")
lines.append("")
lines.append("Step 4 stops here and awaits manual scientific interpretation.")
(OUT / "run_log.txt").write_text("\n".join(lines) + "\n")
print("run_log.txt written")
