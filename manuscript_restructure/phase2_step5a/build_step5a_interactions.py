"""Phase 2 Step 5A: unadjusted treatment interaction (M0).

Task 1 repeats the Step 4 unadjusted within-arm analysis for the UNIFI secondary
endpoint (deposited week-8 clinical remission). Task 2 fits, for all 16 signatures
and all four cohort-endpoint combinations,

    M0:  outcome ~ signature + arm + signature:arm        (placebo = reference)

with no covariate and no other term. Estimation is ordinary maximum likelihood
throughout; no penalized or alternative estimator is substituted anywhere. Nothing
earlier is modified: this script reads the Step 2B/2C definitions, the harmonised
cohort tables, the Step 4 outputs and the historical model-a table, and writes only
into manuscript_restructure/phase2_step5a/.
"""

from __future__ import annotations

import platform
import warnings
from datetime import datetime, timezone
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
STEP4 = ROOT / "manuscript_restructure/phase2_step4"
OUT = Path(__file__).resolve().parent

LOG: list[str] = []


def say(text: str = "") -> None:
    print(text)
    LOG.append(text)


# ----------------------------------------------------------------- settings
COMBOS = [
    ("UNIFI_mucosal_healing", "UNIFI", "outcome",
     "Mucosal healing, week 8 (deposited label)", "week 8", "principal"),
    ("UNIFI_clinical_remission", "UNIFI", "outcome2",
     "Clinical remission, week 8 (deposited label)", "week 8", "secondary"),
    ("PURSUIT_clinical_response", "PURSUIT", "outcome",
     "Clinical response, week 6", "week 6", "principal"),
    ("ACT1_clinical_response", "ACT1", "outcome",
     "Clinical response, week 8", "week 8", "principal"),
]
PANEL_TITLE = {
    "UNIFI_mucosal_healing": "UNIFI (ustekinumab)\nmucosal healing, week 8 (principal)",
    "UNIFI_clinical_remission": "UNIFI (ustekinumab)\nclinical remission, week 8 (secondary)",
    "PURSUIT_clinical_response": "PURSUIT (golimumab)\nclinical response, week 6",
    "ACT1_clinical_response": "ACT1 (infliximab)\nclinical response, week 8",
}
ARM_LABEL = {"UNIFI": "Ustekinumab", "PURSUIT": "Golimumab", "ACT1": "Infliximab"}
DRUG_COLOUR = "#347CA5"
PLACEBO_COLOUR = "#D19A28"
INTERACTION_COLOUR = "#444444"
INK = "#333333"
EXPECTED_REMISSION = {"drug": (49, 364), "placebo": (14, 186)}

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

# -------------------------------------------------------------- definitions
overview = pd.read_csv(STEP2C / "Figure2_source_tables/panelA_signature_overview.csv")
HIERARCHY = ["S2", "S1", "S3", "IL11", "Arijs-5", "Li-5", "Fibroblast_identity_25",
             "Friedrich_M4", "Friedrich_M5"]
SIGNATURES = HIERARCHY + [s for s in overview["signature"] if s not in HIERARCHY]
DISPLAY = dict(zip(overview["signature"], overview["display_name"]))
assert len(SIGNATURES) == 16
PRINCIPAL = {"S2": "principal biological definition",
             "S1": "historical project definition",
             "Li-5": "published non-response comparator"}

membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
SIGNATURE_GENES = {
    name: list(dict.fromkeys(group["gene"].dropna().astype(str)))
    for name, group in membership.groupby("signature", sort=False)
}

# ----------------------------------------------------------------- scoring
def load_cohort(trial: str) -> tuple[pd.DataFrame, dict[str, int]]:
    """Step 4 scoring, unchanged: per-gene z within the cohort, unweighted mean z,
    then standardized across the entire baseline population of the cohort, both
    arms together, before any arm is separated out."""
    expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    metadata = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    metadata = metadata[metadata["arm"].isin(["drug", "placebo"])].copy()
    if metadata["patient"].nunique() != len(metadata):
        raise ValueError(f"{trial}: baseline rows are not unique patients")
    expression = expression.loc[:, metadata.index]
    zscores = expression.sub(expression.mean(axis=1), axis=0).div(
        expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0
    )
    measured: dict[str, int] = {}
    for name in SIGNATURES:
        present = [g for g in SIGNATURE_GENES[name] if g in zscores.index]
        measured[name] = len(present)
        raw = zscores.loc[present].mean(axis=0)
        metadata[name] = (raw - raw.mean()) / raw.std(ddof=1)
    return metadata, measured


cohorts: dict[str, pd.DataFrame] = {}
coverage: dict[str, dict[str, int]] = {}
for trial in ["UNIFI", "PURSUIT", "ACT1"]:
    cohorts[trial], coverage[trial] = load_cohort(trial)

# --------------------------------------------------- Task 1: UNIFI remission
def fit_single(y: np.ndarray, x: np.ndarray) -> dict[str, object]:
    design = sm.add_constant(x.reshape(-1, 1), has_constant="add")
    separated = (x[y == 1].min() > x[y == 0].max()) or (x[y == 1].max() < x[y == 0].min())
    row: dict[str, object] = {
        "n": int(len(y)), "events": int(y.sum()), "non_events": int(len(y) - y.sum()),
        "estimator": "maximum-likelihood logistic regression (statsmodels Logit, Newton)",
        "complete_separation_in_predictor": bool(separated),
    }
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = sm.Logit(y, design).fit(disp=0, maxiter=200)
        beta, se = float(model.params[1]), float(model.bse[1])
        converged = bool(model.mle_retvals.get("converged", False))
        row.update({
            "converged": converged, "log_odds_ratio": beta, "standard_error": se,
            "odds_ratio": float(np.exp(beta)),
            "ci_low": float(np.exp(beta - 1.959963985 * se)),
            "ci_high": float(np.exp(beta + 1.959963985 * se)),
            "p_value": float(model.pvalues[1]),
        })
        problems = [
            None if converged else "did not converge",
            "complete separation in the predictor" if separated else None,
            "|log OR| > 5" if abs(beta) > 5 else None,
            "SE > 5" if se > 5 else None,
        ]
        row["estimate_flag"] = ("unstable: " + ", ".join(filter(None, problems))
                                if any(problems) else "stable")
    except Exception as error:  # noqa: BLE001 - reported, never silently replaced
        row.update({"converged": False, "log_odds_ratio": np.nan, "standard_error": np.nan,
                    "odds_ratio": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                    "p_value": np.nan, "estimate_flag": f"not estimable: {type(error).__name__}"})
    return row


remission_rows = []
unifi = cohorts["UNIFI"]
for arm in ["drug", "placebo"]:
    subset = unifi[(unifi["arm"] == arm) & unifi["outcome2"].notna()]
    y = subset["outcome2"].to_numpy(dtype=float)
    events, total = int(y.sum()), len(y)
    expected = EXPECTED_REMISSION[arm]
    say(f"UNIFI clinical remission, {arm}: {events}/{total} "
        f"(expected {expected[0]}/{expected[1]}) -> {'match' if (events, total) == expected else 'MISMATCH'}")
    assert (events, total) == expected
    for name in SIGNATURES:
        remission_rows.append({
            "cohort": "UNIFI", "arm": arm, "arm_label": ARM_LABEL["UNIFI"] if arm == "drug" else "Placebo",
            "endpoint": "Clinical remission, week 8 (deposited label)",
            "endpoint_role": "secondary", "assessment_time": "week 8",
            "signature": name, "display_name": DISPLAY[name],
            "n_genes_defined": len(SIGNATURE_GENES[name]),
            "n_genes_measured": coverage["UNIFI"][name],
            "model": "outcome ~ standardized signature score",
            "scale": "odds ratio per 1 SD of the score in the whole cohort",
            **fit_single(y, subset[name].to_numpy(dtype=float)),
        })
remission = pd.DataFrame(remission_rows)
remission["q_value_bh_within_arm"] = np.nan
for _, index in remission.groupby("arm").groups.items():
    pvalues = remission.loc[index, "p_value"]
    usable = pvalues.notna()
    remission.loc[pvalues.index[usable], "q_value_bh_within_arm"] = stats.false_discovery_control(
        pvalues[usable].to_numpy(), method="bh")
remission["bh_family"] = "16 signatures within this arm, UNIFI secondary endpoint (separate from the principal endpoint)"
remission.to_csv(OUT / "UNIFI_clinical_remission_unadjusted.csv", index=False)

# ----------------------------------------------------------- Task 2: fit M0
def fit_m0(y: np.ndarray, score: np.ndarray, drug: np.ndarray) -> dict[str, object]:
    """M0: outcome ~ score + arm + score:arm, placebo as the reference arm."""
    design = np.column_stack([np.ones(len(y)), score, drug, score * drug])
    row: dict[str, object] = {
        "n": int(len(y)), "events": int(y.sum()), "non_events": int(len(y) - y.sum()),
        "n_drug": int(drug.sum()), "events_drug": int(y[drug == 1].sum()),
        "n_placebo": int(len(y) - drug.sum()), "events_placebo": int(y[drug == 0].sum()),
        "estimator": "maximum-likelihood logistic regression (statsmodels Logit, Newton)",
        "reference_arm": "placebo",
    }
    separated = False
    for mask in (drug == 1, drug == 0):
        s, yy = score[mask], y[mask]
        if yy.sum() and (len(yy) - yy.sum()):
            separated |= bool((s[yy == 1].min() > s[yy == 0].max()) or (s[yy == 1].max() < s[yy == 0].min()))
    row["complete_separation_in_predictor"] = separated
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = sm.Logit(y, design).fit(disp=0, maxiter=200)
        beta = np.asarray(model.params, dtype=float)
        covariance = np.asarray(model.cov_params(), dtype=float)
        se = np.sqrt(np.diag(covariance))
        b_placebo, se_placebo = beta[1], se[1]
        b_drug = beta[1] + beta[3]
        se_drug = float(np.sqrt(covariance[1, 1] + covariance[3, 3] + 2 * covariance[1, 3]))
        b_int, se_int = beta[3], se[3]
        converged = bool(model.mle_retvals.get("converged", False))

        def triple(prefix: str, b: float, s: float) -> dict[str, float]:
            return {
                f"log_or_{prefix}": float(b), f"se_{prefix}": float(s),
                f"or_{prefix}": float(np.exp(b)),
                f"ci_low_{prefix}": float(np.exp(b - 1.959963985 * s)),
                f"ci_high_{prefix}": float(np.exp(b + 1.959963985 * s)),
                f"p_{prefix}": float(2 * stats.norm.sf(abs(b / s))),
            }

        row.update({"converged": converged})
        row.update(triple("drug", b_drug, se_drug))
        row.update(triple("placebo", b_placebo, se_placebo))
        row.update(triple("interaction", b_int, se_int))
        problems = [
            None if converged else "did not converge",
            "complete separation in the predictor within an arm" if separated else None,
            "|log OR| > 5" if max(abs(b_drug), abs(b_placebo), abs(b_int)) > 5 else None,
            "SE > 5" if max(se_drug, se_placebo, se_int) > 5 else None,
        ]
        row["estimation_warning"] = ("unstable: " + ", ".join(filter(None, problems))
                                     if any(problems) else "none")
    except Exception as error:  # noqa: BLE001
        for prefix in ("drug", "placebo", "interaction"):
            row.update({f"log_or_{prefix}": np.nan, f"se_{prefix}": np.nan, f"or_{prefix}": np.nan,
                        f"ci_low_{prefix}": np.nan, f"ci_high_{prefix}": np.nan, f"p_{prefix}": np.nan})
        row.update({"converged": False, "estimation_warning": f"not estimable: {type(error).__name__}"})
    return row


m0_rows = []
for key, trial, column, endpoint, timing, role in COMBOS:
    data = cohorts[trial]
    subset = data[data[column].notna()]
    y = subset[column].to_numpy(dtype=float)
    drug = (subset["arm"] == "drug").to_numpy(dtype=float)
    for name in SIGNATURES:
        m0_rows.append({
            "combination": key, "cohort": trial, "drug_label": ARM_LABEL[trial],
            "endpoint": endpoint, "endpoint_role": role, "assessment_time": timing,
            "signature": name, "display_name": DISPLAY[name],
            "signature_role": PRINCIPAL.get(name, ""),
            "n_genes_defined": len(SIGNATURE_GENES[name]),
            "n_genes_measured": coverage[trial][name],
            "model": "M0: outcome ~ signature + arm + signature:arm",
            "scale": "odds ratio per 1 SD of the score in the whole cohort",
            **fit_m0(y, subset[name].to_numpy(dtype=float), drug),
        })
m0 = pd.DataFrame(m0_rows)
m0["q_value_bh_interaction"] = np.nan
for _, index in m0.groupby("combination").groups.items():
    pvalues = m0.loc[index, "p_interaction"]
    usable = pvalues.notna()
    m0.loc[pvalues.index[usable], "q_value_bh_interaction"] = stats.false_discovery_control(
        pvalues[usable].to_numpy(), method="bh")
m0["bh_family"] = "16 signature interactions within this cohort-endpoint combination"
m0.to_csv(OUT / "M0_interaction_results.csv", index=False)

# ------------------------------------- concordance of M0 with the Step 4 fits
step4 = pd.read_csv(STEP4 / "unadjusted_arm_associations.csv")
step4_key = {("UNIFI_mucosal_healing", "UNIFI"), ("PURSUIT_clinical_response", "PURSUIT"),
             ("ACT1_clinical_response", "ACT1")}
reference_rows = []
for key, trial, column, *_ in COMBOS:
    source = (step4[step4["cohort"] == trial] if (key, trial) in step4_key
              else remission.assign(cohort="UNIFI"))
    for arm in ["drug", "placebo"]:
        block = source[source["arm"] == arm].set_index("signature")
        for name in SIGNATURES:
            reference_rows.append({
                "combination": key, "arm": arm, "signature": name,
                "reference_source": "phase2_step4/unadjusted_arm_associations.csv"
                if (key, trial) in step4_key else "phase2_step5a/UNIFI_clinical_remission_unadjusted.csv",
                "reference_or": float(block.loc[name, "odds_ratio"]),
                "reference_ci_low": float(block.loc[name, "ci_low"]),
                "reference_ci_high": float(block.loc[name, "ci_high"]),
            })
concordance = pd.DataFrame(reference_rows).merge(
    pd.concat([
        m0[["combination", "signature", f"or_{arm}", f"ci_low_{arm}", f"ci_high_{arm}"]]
        .rename(columns={f"or_{arm}": "m0_or", f"ci_low_{arm}": "m0_ci_low",
                         f"ci_high_{arm}": "m0_ci_high"}).assign(arm=arm)
        for arm in ["drug", "placebo"]
    ]),
    on=["combination", "signature", "arm"], how="left",
)
concordance["absolute_difference_in_or"] = (concordance["m0_or"] - concordance["reference_or"]).abs()
concordance["relative_difference"] = (
    concordance["absolute_difference_in_or"] / concordance["reference_or"].abs())
concordance["agrees_to_1e6"] = concordance["relative_difference"] < 1e-6
concordance = concordance[[
    "combination", "arm", "signature", "reference_source", "reference_or", "reference_ci_low",
    "reference_ci_high", "m0_or", "m0_ci_low", "m0_ci_high", "absolute_difference_in_or",
    "relative_difference", "agrees_to_1e6"]]
concordance.to_csv(OUT / "M0_step4_concordance_check.csv", index=False)

# ------------------------------------- Task 4: comparison with historical Firth
historical = pd.read_csv(ROOT / "results/standard_models_v1/models_long.csv")
historical = historical[(historical["model"] == "a") & historical["feature"].isin(["S1", "S2"])]
HIST_KEY = {
    "UNIFI_mucosal_healing": ("UNIFI", "Mucosal healing wk8"),
    "UNIFI_clinical_remission": ("UNIFI", "Clinical remission wk8"),
    "PURSUIT_clinical_response": ("PURSUIT", "Clinical response wk6"),
    "ACT1_clinical_response": ("ACT1", "Clinical response wk8"),
}
comparison_rows = []
for key, (cohort_name, endpoint_name) in HIST_KEY.items():
    block = historical[(historical["cohort"] == cohort_name) & (historical["endpoint"] == endpoint_name)]
    for feature in ["S2", "S1"]:
        current = m0[(m0["combination"] == key) & (m0["signature"] == feature)].iloc[0]
        for arm in ["drug", "placebo", "interaction"]:
            old = block[(block["feature"] == feature) & (block["arm"] == arm)].iloc[0]
            comparison_rows.append({
                "combination": key, "endpoint": current["endpoint"], "signature": feature, "estimate": arm,
                "current_M0_or": round(float(current[f"or_{arm}"]), 4),
                "current_M0_ci_low": round(float(current[f"ci_low_{arm}"]), 4),
                "current_M0_ci_high": round(float(current[f"ci_high_{arm}"]), 4),
                "current_n": int(current["n"]), "current_events": int(current["events"]),
                "historical_model_a_or": round(float(old["OR"]), 4),
                "historical_ci_low": round(float(old["CI_low"]), 4),
                "historical_ci_high": round(float(old["CI_high"]), 4),
                "historical_n": int(old["n"]), "historical_events": int(old["events"]),
                "historical_estimator": "Firth-penalized logistic regression (scripts/28_standard_models.py, model a)",
                "current_estimator": "maximum-likelihood logistic regression (M0)",
                "or_ratio_current_over_historical": round(float(current[f"or_{arm}"]) / float(old["OR"]), 4),
            })
historical_comparison = pd.DataFrame(comparison_rows)
historical_comparison.to_csv(OUT / "historical_M0_comparison.csv", index=False)

# ------------------------------------------------------ Task 3: forest figure
ypos = np.arange(len(SIGNATURES))[::-1].astype(float)
finite = m0[[f"ci_low_{a}" for a in ("drug", "placebo", "interaction")]
            + [f"ci_high_{a}" for a in ("drug", "placebo", "interaction")]].to_numpy(dtype=float)
finite = finite[np.isfinite(finite)]
limits = (0.015, 45.0)   # covers every confidence bound in the table (0.021 to 31.6)
assert float(np.nanmin(finite)) > limits[0] and float(np.nanmax(finite)) < limits[1]

fig = plt.figure(figsize=(15.6, 8.3))
grid = fig.add_gridspec(1, 4, wspace=0.09)
fig.subplots_adjust(left=0.155, right=0.988, top=0.80, bottom=0.185)
series = (
    ("drug", DRUG_COLOUR, 0.26, "o", "Drug arm"),
    ("placebo", PLACEBO_COLOUR, 0.0, "s", "Placebo arm"),
    ("interaction", INTERACTION_COLOUR, -0.26, "D", "Interaction (drug / placebo)"),
)
for index, (key, trial, column, endpoint, timing, role) in enumerate(COMBOS):
    ax = fig.add_subplot(grid[0, index])
    block = m0[m0["combination"] == key].set_index("signature").reindex(SIGNATURES)
    for prefix, colour, offset, marker, _ in series:
        for y, (_, row) in zip(ypos, block.iterrows()):
            if not np.isfinite(row[f"or_{prefix}"]):
                continue
            ax.plot([row[f"ci_low_{prefix}"], row[f"ci_high_{prefix}"]], [y + offset] * 2,
                    color=colour, lw=1.05, solid_capstyle="butt", zorder=2)
            unstable = str(row["estimation_warning"]).startswith("unstable")
            ax.plot(row[f"or_{prefix}"], y + offset, marker=marker,
                    ms=4.4 if not unstable else 4.8,
                    color="white" if unstable else colour,
                    mec=colour, mew=1.1 if unstable else 0.5, zorder=3)
    ax.axvline(1, color=INK, lw=0.9, ls="--", zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(*limits)
    ax.set_xticks([0.02, 0.1, 0.5, 1, 2, 10, 30],
                  labels=["0.02", "0.1", "0.5", "1", "2", "10", "30"])
    ax.set_ylim(-0.75, len(SIGNATURES) - 0.25)
    ax.set_yticks(ypos)
    counts = block.iloc[0]
    ax.set_title(
        PANEL_TITLE[key]
        + f"\n{ARM_LABEL[trial]}: n={int(counts['n_drug'])}, {int(counts['events_drug'])} events"
        + f"\nPlacebo: n={int(counts['n_placebo'])}, {int(counts['events_placebo'])} events",
        fontsize=7.6, loc="left", linespacing=1.5)
    ax.set_xlabel("Odds ratio per 1 SD (log scale)", fontsize=7.6)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", alpha=0.12)
    if index == 0:
        ax.set_yticklabels([DISPLAY[s] for s in SIGNATURES], fontsize=7.2)
        for tick, name in zip(ax.get_yticklabels(), SIGNATURES):
            if name in PRINCIPAL:
                tick.set_fontweight("bold")
    else:
        ax.set_yticklabels([])
handles = [plt.Line2D([], [], color=colour, marker=marker, lw=1.05, ms=4.4, mec=colour,
                      mew=0.5, label=label) for _, colour, _, marker, label in series]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.155, 0.072), ncol=3, frameon=False)
fig.suptitle(
    "Figure 4 (extended). Unadjusted within-arm associations and the unadjusted treatment interaction (M0)",
    fontsize=11.5, x=0.155, ha="left", y=0.965)
fig.text(
    0.155, 0.933,
    "M0: outcome ~ signature + arm + signature:arm, fitted separately for each cohort-endpoint combination and each of the 16 signatures;\n"
    "placebo is the reference arm and the favourable outcome is coded 1.",
    fontsize=7.6, color="#555555", ha="left", va="top", linespacing=1.4)
fig.text(
    0.004, 0.006,
    "Scores are standardized across the whole baseline population of each cohort, both arms together, so one SD has the same meaning in both arms of a cohort but differs between cohorts.\n"
    "Points are odds ratios per SD with 95% Wald confidence intervals; the dashed line marks 1. Signature order is the Step 2C hierarchy and is not a ranking; S2, S1 and Li-5 are in bold.\n"
    "Interaction = drug-arm odds ratio divided by placebo-arm odds ratio. No between-cohort or between-signature comparison was tested, and the 16 definitions overlap in genes.",
    fontsize=6.5, color="#555555", va="bottom")
fig.savefig(OUT / "Figure4_with_interactions.pdf", bbox_inches="tight")
fig.savefig(OUT / "Figure4_with_interactions.svg", bbox_inches="tight")
plt.close(fig)

# ------------------------------------------------------------------- run log
say()
say("UNIFI clinical remission, unadjusted within-arm (Task 1)")
say(f"  rows: {len(remission)}; unstable: {int((~remission['estimate_flag'].eq('stable')).sum())}; "
    f"q<0.05: {int((remission['q_value_bh_within_arm'] < 0.05).sum())}")
say()
say("M0 interaction models (Task 2)")
say(f"  models: {len(m0)} (4 cohort-endpoint combinations x {len(SIGNATURES)} signatures)")
say(f"  converged: {int(m0['converged'].sum())}/{len(m0)}; "
    f"separation: {int(m0['complete_separation_in_predictor'].sum())}; "
    f"warnings: {int((~m0['estimation_warning'].eq('none')).sum())}")
for key, block in m0.groupby("combination", sort=False):
    say(f"    {key:<26} interaction OR range {block['or_interaction'].min():.3f}-{block['or_interaction'].max():.3f}; "
        f"nominal p<0.05: {int((block['p_interaction'] < 0.05).sum())}/16; "
        f"q<0.05: {int((block['q_value_bh_interaction'] < 0.05).sum())}/16")
say()
say("Concordance of the M0 arm-specific estimates with the unadjusted fits")
say(f"  comparisons: {len(concordance)}; agreeing to a relative 1e-6: {int(concordance['agrees_to_1e6'].sum())}")
say(f"  largest relative difference: {concordance['relative_difference'].max():.3e}")
say()
say("Vector check")
for name in ["Figure4_with_interactions.svg"]:
    say(f"  raster elements in {name}: {(OUT / name).read_text().count('<image')}")

header = [
    "Phase 2, Step 5A - unadjusted treatment interaction (M0)",
    f"script   : {Path(__file__).name}",
    f"run (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
    f"python   : {platform.python_version()} ({platform.platform()})",
    f"packages : numpy {np.__version__}, pandas {pd.__version__}, statsmodels {sm.__version__}, "
    f"scipy {stats.__name__.split('.')[0]} {__import__('scipy').__version__}, matplotlib {matplotlib.__version__}",
    "inputs   : data/{UNIFI,PURSUIT,ACT1}_{expr.csv.gz,samples.csv},",
    "           phase1_step2b/verified_signature_gene_lists.csv, phase1_step2c/Figure2_source_tables/panelA_signature_overview.csv,",
    "           phase2_step4/unadjusted_arm_associations.csv, results/standard_models_v1/models_long.csv",
    "writes   : manuscript_restructure/phase2_step5a/ only; no earlier output is modified",
    "estimator: ordinary maximum likelihood throughout; no penalized or alternative estimator substituted",
    "not done : M1-M4, covariate adjustment, meta-analysis, subgroup analysis, any additional test",
    "",
]
(OUT / "run_log.txt").write_text("\n".join(header + LOG) + "\n")
print("\nwritten to", OUT)
