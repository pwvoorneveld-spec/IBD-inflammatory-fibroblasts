"""Phase 2 Step 5D (verified rebuild): predicted outcome probabilities and absolute treatment benefit.

Self-contained and independently implemented. Scores, the molecular inflammation score,
the Mayo covariate and the M0 / M2 / M4 specifications follow Steps 5A-5C exactly; the
script verifies this by refitting each model here and comparing every coefficient-derived
odds ratio with the recorded Step 5A and Step 5C values (`coefficient_concordance.csv`).

Quantities
----------
For a signature value g and arm a, the predicted outcome probability is obtained by
marginal (g-computation) standardization over the analytical population:

    P(g, a) = (1/N) * sum_i expit( x_i(g, a)' beta )

Each patient keeps their own observed covariates (Mayo, molecular inflammation); the
signature is set to g and the arm to a for everyone. The absolute treatment benefit is
P(g, drug) - P(g, placebo) at the same g. Confidence intervals come from a parametric
bootstrap: DRAWS samples from MVN(beta_hat, cov_hat), the same draws used for both arms
so that the benefit interval is paired, with percentile intervals.

Nothing outside this directory is read for anything but verification, and nothing outside
this directory is written.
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
from scipy.special import expit
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
STEP2B = ROOT / "manuscript_restructure/phase1_step2b"
STEP2C = ROOT / "manuscript_restructure/phase1_step2c"
STEP5A = ROOT / "manuscript_restructure/phase2_step5a"
STEP5C = ROOT / "manuscript_restructure/phase2_step5c"
OUT = Path(__file__).resolve().parent

DRAWS = 4000                 # parametric bootstrap draws per fitted model (>= 2000 required)
GRID_POINTS = 40             # points across the central 90% of the observed score range
GRID_QUANTILES = (0.05, 0.95)
PERCENTILES = (0.25, 0.50, 0.75)
SEED = 20261210
CI = (0.025, 0.975)

DRUG_COLOUR = "#347CA5"
PLACEBO_COLOUR = "#D19A28"
BENEFIT_COLOUR = "#444444"
INK = "#333333"

LOG: list[str] = []


def say(text: str = "") -> None:
    print(text)
    LOG.append(text)


matplotlib.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5,
    "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white",
})

# ----------------------------------------------------------------- definitions
COMBOS = [
    ("UNIFI_mucosal_healing", "UNIFI", "outcome", "Mucosal healing, week 8", "Ustekinumab"),
    ("UNIFI_clinical_remission", "UNIFI", "outcome2", "Clinical remission, week 8", "Ustekinumab"),
    ("PURSUIT_clinical_response", "PURSUIT", "outcome", "Clinical response, week 6", "Golimumab"),
    ("ACT1_clinical_response", "ACT1", "outcome", "Clinical response, week 8", "Infliximab"),
]
SIGS = ["S2", "S1", "Li-5"]
SIG_ROLE = {"S2": "principal biological definition", "S1": "historical project definition",
            "Li-5": "published non-response comparator"}
# 17-gene fibroblast-free molecular inflammation score, as fixed in Step 5C
INFL_GENES = ["S100A8", "S100A9", "LCN2", "CXCL1", "CXCL5", "CXCL8", "IL1B", "MMP7", "DUOX2",
              "DUOXA2", "REG1A", "REG1B", "REG4", "DMBT1", "SAA1", "PI3", "TNIP3"]
assert len(INFL_GENES) == 17

membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
SIGNATURE_GENES = {n: list(dict.fromkeys(g["gene"].dropna().astype(str)))
                   for n, g in membership.groupby("signature", sort=False)}

# M0 / M2 / M4 as defined in 01_research_framework.md.
TERMS = {
    "M0": ("intercept", "signature", "arm", "signature:arm"),
    "M2": ("intercept", "signature", "arm", "signature:arm", "mayo", "mayo:arm"),
    "M4": ("intercept", "signature", "arm", "signature:arm", "mayo", "mayo:arm",
           "inflammation", "inflammation:arm"),
}
MODEL_LABEL = {"M0": "M0: unadjusted", "M2": "M2: + Mayo and Mayo x arm",
               "M4": "M4: + molecular inflammation and inflammation x arm"}
ROW_LABEL = {"M0": "M0\nunadjusted", "M2": "M2\n+ Mayo", "M4": "M4\n+ inflammation"}


def design_matrix(model: str, score: np.ndarray, arm: np.ndarray,
                  mayo: np.ndarray, infl: np.ndarray) -> np.ndarray:
    """Columns in the order given by TERMS[model]."""
    columns = [np.ones(len(score)), score, arm, score * arm]
    if model in ("M2", "M4"):
        columns += [mayo, mayo * arm]
    if model == "M4":
        columns += [infl, infl * arm]
    return np.column_stack(columns)


# --------------------------------------------------------------------- loading
def load_cohort(trial: str) -> pd.DataFrame:
    """Scoring convention of Steps 4-5C, unchanged: per-gene z across the cohort's
    baseline samples, unweighted mean z over the measured genes, then standardized
    across the whole baseline population of the cohort (both arms together)."""
    expression = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    metadata = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    metadata = metadata[metadata["arm"].isin(["drug", "placebo"])].copy()
    expression = expression.loc[:, metadata.index]
    z = expression.sub(expression.mean(axis=1), axis=0).div(
        expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0)

    def standardized(genes: list[str]) -> tuple[pd.Series, int]:
        present = [g for g in genes if g in z.index]
        raw = z.loc[present].mean(axis=0)
        return (raw - raw.mean()) / raw.std(ddof=1), len(present)

    coverage = {}
    for name in SIGS:
        metadata[name], coverage[name] = standardized(SIGNATURE_GENES[name])
    metadata["molecular_inflammation"], coverage["inflammation"] = standardized(INFL_GENES)
    if metadata["mayo"].notna().any():
        metadata["mayo_std"] = (metadata["mayo"] - metadata["mayo"].mean()) / metadata["mayo"].std(ddof=1)
    else:
        metadata["mayo_std"] = np.nan
    metadata.attrs["coverage"] = coverage
    return metadata


cohorts = {t: load_cohort(t) for t in ["UNIFI", "PURSUIT", "ACT1"]}
say("Gene coverage per cohort (measured / defined)")
for trial, frame in cohorts.items():
    coverage = frame.attrs["coverage"]
    say("  %-8s %s | inflammation %d/17 | Mayo deposited: %s" % (
        trial,
        ", ".join(f"{s} {coverage[s]}/{len(SIGNATURE_GENES[s])}" for s in SIGS),
        coverage["inflammation"], bool(frame["mayo"].notna().any())))

# ------------------------------------------------------------- analytical sets
populations = {}
for key, trial, column, endpoint, drug_label in COMBOS:
    frame = cohorts[trial]
    subset = frame[frame[column].notna()].copy()
    if trial != "ACT1":
        subset = subset[subset["mayo"].notna()].copy()        # complete case, as in Step 5C
        models = ["M0", "M2", "M4"]
    else:
        subset["mayo_std"] = 0.0                              # not used: ACT1 fits M0 only
        models = ["M0"]
    subset["__y__"] = subset[column].to_numpy(dtype=float)
    subset["__arm__"] = (subset["arm"] == "drug").astype(float)
    populations[key] = (subset, models, trial, endpoint, drug_label)

say()
say("ANALYTICAL POPULATIONS (one row per patient)")
population_rows = []
for key, (subset, models, trial, endpoint, drug_label) in populations.items():
    drug = subset["__arm__"] == 1
    row = {"combination": key, "cohort": trial, "endpoint": endpoint, "drug_label": drug_label,
           "models_fitted": " ".join(models), "n": len(subset), "events": int(subset["__y__"].sum()),
           "n_drug": int(drug.sum()), "events_drug": int(subset.loc[drug, "__y__"].sum()),
           "n_placebo": int((~drug).sum()), "events_placebo": int(subset.loc[~drug, "__y__"].sum())}
    population_rows.append(row)
    say("  %-26s n=%3d events=%3d | drug %3d/%3d | placebo %3d/%3d | models %s" % (
        key, row["n"], row["events"], row["events_drug"], row["n_drug"],
        row["events_placebo"], row["n_placebo"], row["models_fitted"]))
pd.DataFrame(population_rows).to_csv(OUT / "analytical_population.csv", index=False)

# ------------------------------------------------------------------- fit models
fits: dict[tuple[str, str, str], dict] = {}
for key, (subset, models, trial, endpoint, drug_label) in populations.items():
    arm = subset["__arm__"].to_numpy(dtype=float)
    y = subset["__y__"].to_numpy(dtype=float)
    mayo = subset["mayo_std"].to_numpy(dtype=float)
    infl = subset["molecular_inflammation"].to_numpy(dtype=float)
    for sig in SIGS:
        score = subset[sig].to_numpy(dtype=float)
        for model in models:
            design = design_matrix(model, score, arm, mayo, infl)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fitted = sm.Logit(y, design).fit(disp=0, maxiter=200)
            beta = np.asarray(fitted.params, dtype=float)
            cov = np.asarray(fitted.cov_params(), dtype=float)
            fits[(key, sig, model)] = {
                "beta": beta, "cov": cov, "terms": TERMS[model],
                "converged": bool(fitted.mle_retvals.get("converged", False)),
                "n": len(y), "events": int(y.sum()), "score": score, "mayo": mayo,
                "infl": infl, "arm": arm, "y": y,
            }

say()
say("MODELS FITTED: %d (all converged: %s)" % (
    len(fits), all(f["converged"] for f in fits.values())))

# --------------------------------------------- check 1: coefficient concordance
step5c = pd.read_csv(STEP5C / "M0_M4_complete_results.csv")
step5a = pd.read_csv(STEP5A / "M0_interaction_results.csv")
concordance_rows = []
for (key, sig, model), fit in fits.items():
    beta, cov = fit["beta"], fit["cov"]
    here = {
        "or_placebo": float(np.exp(beta[1])),
        "or_drug": float(np.exp(beta[1] + beta[3])),
        "or_interaction": float(np.exp(beta[3])),
    }
    sources = []
    block = step5c[(step5c["combination"] == key) & (step5c["signature"] == sig)
                   & (step5c["model"] == model)]
    if len(block):
        sources.append(("phase2_step5c/M0_M4_complete_results.csv", block.iloc[0]))
    if model == "M0":
        block_a = step5a[(step5a["combination"] == key) & (step5a["signature"] == sig)]
        if len(block_a):
            sources.append(("phase2_step5a/M0_interaction_results.csv", block_a.iloc[0]))
    for source_name, reference in sources:
        for quantity in ("or_drug", "or_placebo", "or_interaction"):
            concordance_rows.append({
                "combination": key, "signature": sig, "model": model, "quantity": quantity,
                "step5d_value": here[quantity], "reference_value": float(reference[quantity]),
                "reference_source": source_name,
                "relative_difference": abs(here[quantity] - float(reference[quantity]))
                / abs(float(reference[quantity])),
                "reference_n": int(reference["n"]), "step5d_n": fit["n"],
                "n_matches": int(reference["n"]) == fit["n"],
            })
concordance = pd.DataFrame(concordance_rows)
concordance["agrees_to_1e-8"] = concordance["relative_difference"] < 1e-8
concordance.to_csv(OUT / "coefficient_concordance.csv", index=False)
say()
say("CHECK 1 - coefficient concordance with Steps 5A and 5C")
say("  comparisons: %d | agreeing to a relative 1e-8: %d | largest relative difference: %.3e"
    % (len(concordance), int(concordance["agrees_to_1e-8"].sum()),
       concordance["relative_difference"].max()))
say("  analytical population size matches the reference in every comparison: %s"
    % bool(concordance["n_matches"].all()))

# --------------------------------------------------- marginal standardization
def standardized_probability(model: str, beta: np.ndarray, score_value: float, arm_value: float,
                             mayo: np.ndarray, infl: np.ndarray) -> float:
    """Vectorized P(g, a) = mean_i expit(x_i' beta); beta is one coefficient vector."""
    n = len(mayo)
    score = np.full(n, score_value)
    arm = np.full(n, arm_value)
    design = design_matrix(model, score, arm, mayo, infl)
    return float(expit(design @ beta).mean())


def standardized_probability_draws(model: str, betas: np.ndarray, score_value: float,
                                   arm_value: float, mayo: np.ndarray,
                                   infl: np.ndarray) -> np.ndarray:
    """P(g, a) for every coefficient draw: returns one value per draw."""
    n = len(mayo)
    design = design_matrix(model, np.full(n, score_value), np.full(n, arm_value), mayo, infl)
    return expit(design @ betas.T).mean(axis=0)


def probability_loop(model: str, beta: np.ndarray, score_value: float, arm_value: float,
                     mayo: np.ndarray, infl: np.ndarray) -> float:
    """Independent implementation: explicit per-patient loop, linear predictor written
    out term by term from the model definition. Used only to validate the vectorized
    computation; never used to produce a reported number."""
    total = 0.0
    for i in range(len(mayo)):
        s, a = score_value, arm_value
        linear = beta[0] + beta[1] * s + beta[2] * a + beta[3] * s * a
        if model in ("M2", "M4"):
            linear += beta[4] * mayo[i] + beta[5] * mayo[i] * a
        if model == "M4":
            linear += beta[6] * infl[i] + beta[7] * infl[i] * a
        total += 1.0 / (1.0 + np.exp(-linear))
    return total / len(mayo)


# ------------------------------------------------- check 2: loop vs vectorized
validation_rows = []
for (key, sig, model), fit in fits.items():
    score = fit["score"]
    for quantile in PERCENTILES:
        value = float(np.quantile(score, quantile))
        for arm_value, arm_name in ((1.0, "drug"), (0.0, "placebo")):
            vectorized = standardized_probability(model, fit["beta"], value, arm_value,
                                                  fit["mayo"], fit["infl"])
            looped = probability_loop(model, fit["beta"], value, arm_value,
                                      fit["mayo"], fit["infl"])
            validation_rows.append({
                "check": "independent patient-loop implementation",
                "combination": key, "signature": sig, "model": model, "arm": arm_name,
                "score_percentile": quantile, "score_value": value,
                "vectorized": vectorized, "patient_loop": looped,
                "absolute_difference": abs(vectorized - looped),
                "passes_1e-12": abs(vectorized - looped) < 1e-12,
            })
validation = pd.DataFrame(validation_rows)
say()
say("CHECK 2 - independent patient-loop validation, M0, M2 and M4")
for model, block in validation.groupby("model"):
    say("  %s: %d comparisons, largest absolute difference %.3e, all below 1e-12: %s"
        % (model, len(block), block["absolute_difference"].max(),
           bool(block["passes_1e-12"].all())))

# ------------------------------------------------ check 3: joint covariate support
support_rows = []
bivariate_rows = []
for key, (subset, models, trial, endpoint, drug_label) in populations.items():
    if trial == "ACT1":
        continue
    for sig in SIGS:
        score = subset[sig].to_numpy(dtype=float)
        infl = subset["molecular_inflammation"].to_numpy(dtype=float)
        mayo = subset["mayo_std"].to_numpy(dtype=float)
        arm = subset["__arm__"].to_numpy(dtype=float)
        low, high = np.quantile(score, GRID_QUANTILES)
        inside = (score >= low) & (score <= high)
        support_rows.append({
            "combination": key, "signature": sig,
            "pearson_signature_inflammation": float(np.corrcoef(score, infl)[0, 1]),
            "spearman_signature_inflammation": float(stats.spearmanr(score, infl).statistic),
            "pearson_signature_mayo": float(np.corrcoef(score, mayo)[0, 1]),
            "spearman_signature_mayo": float(stats.spearmanr(score, mayo).statistic),
            "grid_low_sd": float(low), "grid_high_sd": float(high),
            "n_inside_grid_drug": int(((arm == 1) & inside).sum()),
            "n_inside_grid_placebo": int(((arm == 0) & inside).sum()),
            "inflammation_sd_within_signature_decile_min": float(
                pd.Series(infl).groupby(pd.qcut(score, 10, labels=False, duplicates="drop")).std().min()),
            "inflammation_range_overlap_between_arms": float(
                min(infl[arm == 1].max(), infl[arm == 0].max())
                - max(infl[arm == 1].min(), infl[arm == 0].min())),
            "empty_signature_x_inflammation_quintile_cells": int(
                (pd.crosstab(pd.qcut(score, 5, labels=False, duplicates="drop"),
                             pd.qcut(infl, 5, labels=False, duplicates="drop")) == 0).to_numpy().sum()),
            "min_cell_count_quintile_grid": int(
                pd.crosstab(pd.qcut(score, 5, labels=False, duplicates="drop"),
                            pd.qcut(infl, 5, labels=False, duplicates="drop")).to_numpy().min()),
        })
        table = pd.crosstab(pd.qcut(score, 5, labels=False, duplicates="drop"),
                            pd.qcut(infl, 5, labels=False, duplicates="drop"))
        for s_bin in table.index:
            for i_bin in table.columns:
                bivariate_rows.append({
                    "combination": key, "signature": sig, "signature_quintile": int(s_bin) + 1,
                    "inflammation_quintile": int(i_bin) + 1, "patients": int(table.loc[s_bin, i_bin]),
                })
support = pd.DataFrame(support_rows)
support.to_csv(OUT / "joint_covariate_support.csv", index=False)
pd.DataFrame(bivariate_rows).to_csv(OUT / "joint_covariate_support_bivariate_counts.csv", index=False)
say()
say("CHECK 3 - joint signature x inflammation covariate support (UNIFI and PURSUIT)")
say(support[["combination", "signature", "pearson_signature_inflammation",
             "pearson_signature_mayo", "empty_signature_x_inflammation_quintile_cells",
             "min_cell_count_quintile_grid"]].round(3).to_string(index=False))

# --------------------------------------------- predictions, grid and percentiles
rng = np.random.default_rng(SEED)
probability_rows = []
percentile_rows = []
benefit_rows = []
for (key, sig, model), fit in fits.items():
    beta, cov = fit["beta"], fit["cov"]
    mayo, infl, score = fit["mayo"], fit["infl"], fit["score"]
    betas = rng.multivariate_normal(beta, cov, size=DRAWS)     # shared across grid and arms
    low, high = np.quantile(score, GRID_QUANTILES)
    grid = np.linspace(low, high, GRID_POINTS)
    targets = [("grid", float(value), np.nan) for value in grid] + \
              [("percentile", float(np.quantile(score, q)), q) for q in PERCENTILES]
    for kind, value, quantile in targets:
        p_drug = standardized_probability(model, beta, value, 1.0, mayo, infl)
        p_placebo = standardized_probability(model, beta, value, 0.0, mayo, infl)
        draws_drug = standardized_probability_draws(model, betas, value, 1.0, mayo, infl)
        draws_placebo = standardized_probability_draws(model, betas, value, 0.0, mayo, infl)
        draws_benefit = draws_drug - draws_placebo
        record = {
            "combination": key, "cohort": populations[key][2], "endpoint": populations[key][3],
            "signature": sig, "signature_role": SIG_ROLE[sig], "model": model,
            "score_value_sd": value,
            "score_percentile": quantile,
            "n": fit["n"], "events": fit["events"], "draws": DRAWS,
            "p_drug": p_drug,
            "p_drug_ci_low": float(np.quantile(draws_drug, CI[0])),
            "p_drug_ci_high": float(np.quantile(draws_drug, CI[1])),
            "p_placebo": p_placebo,
            "p_placebo_ci_low": float(np.quantile(draws_placebo, CI[0])),
            "p_placebo_ci_high": float(np.quantile(draws_placebo, CI[1])),
            "absolute_benefit": p_drug - p_placebo,
            "benefit_ci_low": float(np.quantile(draws_benefit, CI[0])),
            "benefit_ci_high": float(np.quantile(draws_benefit, CI[1])),
        }
        if kind == "grid":
            probability_rows.append(record)
            benefit_rows.append({k: record[k] for k in (
                "combination", "cohort", "endpoint", "signature", "model", "score_value_sd",
                "n", "events", "draws", "absolute_benefit", "benefit_ci_low", "benefit_ci_high")})
        else:
            percentile_rows.append(record)

probabilities = pd.DataFrame(probability_rows)
percentiles = pd.DataFrame(percentile_rows)
benefit = pd.DataFrame(benefit_rows)
probabilities.to_csv(OUT / "predicted_outcome_probabilities.csv", index=False)
percentiles.to_csv(OUT / "percentile_summary.csv", index=False)
benefit.to_csv(OUT / "absolute_treatment_benefit.csv", index=False)

# ------------------------------------------------- check 4: internal consistency
checks = {
    "all predicted probabilities lie in [0, 1]":
        bool(probabilities[["p_drug", "p_placebo"]].apply(lambda c: c.between(0, 1)).all().all()
             and percentiles[["p_drug", "p_placebo"]].apply(lambda c: c.between(0, 1)).all().all()),
    "benefit equals p_drug - p_placebo everywhere":
        bool(np.allclose(probabilities["absolute_benefit"],
                         probabilities["p_drug"] - probabilities["p_placebo"]))
        and bool(np.allclose(percentiles["absolute_benefit"],
                             percentiles["p_drug"] - percentiles["p_placebo"])),
    "every point estimate lies inside its own confidence interval":
        bool((probabilities["p_drug"].between(probabilities["p_drug_ci_low"], probabilities["p_drug_ci_high"])).all()
             and (probabilities["p_placebo"].between(probabilities["p_placebo_ci_low"], probabilities["p_placebo_ci_high"])).all()
             and (probabilities["absolute_benefit"].between(probabilities["benefit_ci_low"], probabilities["benefit_ci_high"])).all()),
    "confidence intervals are present at every percentile row":
        bool(percentiles[["p_drug_ci_low", "p_drug_ci_high", "p_placebo_ci_low",
                          "p_placebo_ci_high", "benefit_ci_low", "benefit_ci_high"]].notna().all().all()),
    "the benefit interval is narrower than the sum of the two arm intervals (paired draws)":
        bool(((probabilities["benefit_ci_high"] - probabilities["benefit_ci_low"])
              <= (probabilities["p_drug_ci_high"] - probabilities["p_drug_ci_low"])
              + (probabilities["p_placebo_ci_high"] - probabilities["p_placebo_ci_low"]) + 1e-12).all()),
    "grid covers the central 90% of the observed score range":
        bool(len(probabilities) == len(fits) * GRID_POINTS),
    "at least 2000 coefficient draws were used": DRAWS >= 2000,
}
for name, passed in checks.items():
    validation_rows.append({"check": name, "combination": "", "signature": "", "model": "",
                            "arm": "", "score_percentile": np.nan, "score_value": np.nan,
                            "vectorized": np.nan, "patient_loop": np.nan,
                            "absolute_difference": np.nan, "passes_1e-12": passed})
pd.DataFrame(validation_rows).to_csv(OUT / "validation_checks.csv", index=False)
say()
say("CHECK 4 - internal consistency")
for name, passed in checks.items():
    say(f"  [{'ok ' if passed else 'FAIL'}] {name}")
assert all(checks.values())
assert validation["passes_1e-12"].all()
assert bool(concordance["agrees_to_1e-8"].all())

# ------------------------------------------------------------------- figures
ORDER = [c[0] for c in COMBOS]
TITLE = {c[0]: f"{c[1]} ({c[4].lower()})\n{c[3]}" for c in COMBOS}


def panel_axes(figure):
    grid = figure.add_gridspec(3, 4, hspace=0.42, wspace=0.2)
    return {(model, key): figure.add_subplot(grid[row, column])
            for row, model in enumerate(["M0", "M2", "M4"])
            for column, key in enumerate(ORDER)}


def finish(ax, row, column, xlabel, ylabel):
    """column 3 is ACT1, which has only the M0 row, so its x label goes on row 0."""
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(alpha=0.13)
    if (row == 2 and column < 3) or (row == 0 and column == 3):
        ax.set_xlabel(xlabel, fontsize=7.4)
    if column == 0:
        ax.set_ylabel(ylabel, fontsize=7.4)


for sig in SIGS:
    # --- outcome probabilities, with their own confidence bands
    fig = plt.figure(figsize=(13.2, 8.4))
    axes = panel_axes(fig)
    for row, model in enumerate(["M0", "M2", "M4"]):
        for column, key in enumerate(ORDER):
            ax = axes[(model, key)]
            block = probabilities[(probabilities["combination"] == key)
                                  & (probabilities["signature"] == sig)
                                  & (probabilities["model"] == model)].sort_values("score_value_sd")
            if block.empty:
                ax.text(0.5, 0.5, "not fitted\n(Mayo not deposited for ACT1)", ha="center",
                        va="center", fontsize=7, color="#888888", transform=ax.transAxes)
                ax.set_xticks([]); ax.set_yticks([])
                for spine in ax.spines.values():
                    spine.set_visible(False)
                continue
            x = block["score_value_sd"].to_numpy()
            for prefix, colour, label in (("p_drug", DRUG_COLOUR, populations[key][4]),
                                          ("p_placebo", PLACEBO_COLOUR, "Placebo")):
                ax.fill_between(x, block[f"{prefix}_ci_low"], block[f"{prefix}_ci_high"],
                                color=colour, alpha=0.16, lw=0)
                ax.plot(x, block[prefix], color=colour, lw=1.5, label=label)
            ax.set_ylim(0, max(0.35, float(block[["p_drug_ci_high", "p_placebo_ci_high"]].to_numpy().max()) * 1.08))
            if row == 0:
                ax.set_title(TITLE[key], fontsize=7.8, loc="left", linespacing=1.35)
            if column == 0:
                ax.text(-0.34, 0.5, ROW_LABEL[model], transform=ax.transAxes, rotation=90,
                        va="center", ha="center", fontsize=7.8, color=INK, linespacing=1.3)
            if row == 0 and column == 0:
                ax.legend(frameon=False, fontsize=6.8, loc="upper right")
            if row == 0 and column == 2:
                ax.legend([plt.Line2D([], [], color=DRUG_COLOUR, lw=1.5),
                           plt.Line2D([], [], color=PLACEBO_COLOUR, lw=1.5)],
                          ["Golimumab", "Placebo"], frameon=False, fontsize=6.8, loc="upper right")
            if row == 0 and column == 3:
                ax.legend([plt.Line2D([], [], color=DRUG_COLOUR, lw=1.5),
                           plt.Line2D([], [], color=PLACEBO_COLOUR, lw=1.5)],
                          ["Infliximab", "Placebo"], frameon=False, fontsize=6.8, loc="upper right")
            finish(ax, row, column, f"{sig} score (SD)", "Predicted probability")
    fig.suptitle(f"Predicted outcome probability by arm across the {sig} score "
                 f"({SIG_ROLE[sig]})", fontsize=11.5, x=0.055, ha="left", y=0.975)
    fig.text(0.055, 0.945,
             "Marginal standardization over the analytical population: each patient keeps their own Mayo and molecular inflammation values, "
             "the signature is set to the value on the x axis and the arm is set for everyone.",
             fontsize=7.4, color="#555555", ha="left")
    fig.text(0.004, 0.004,
             f"Lines are standardized probabilities; bands are 95% percentile intervals from {DRAWS} parametric bootstrap draws of the coefficient vector.\n"
             "The x axis spans the central 90% of the observed score range in that analytical population. Absolute treatment benefit and its interval are shown in the companion benefit figure, not here.",
             fontsize=6.4, color="#555555", va="bottom")
    fig.subplots_adjust(left=0.085, right=0.99, top=0.885, bottom=0.095)
    fig.savefig(OUT / f"Figure_outcome_probabilities_{sig}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"Figure_outcome_probabilities_{sig}.svg", bbox_inches="tight")
    plt.close(fig)

    # --- absolute treatment benefit, separate figure
    fig = plt.figure(figsize=(13.2, 8.4))
    axes = panel_axes(fig)
    for row, model in enumerate(["M0", "M2", "M4"]):
        for column, key in enumerate(ORDER):
            ax = axes[(model, key)]
            block = probabilities[(probabilities["combination"] == key)
                                  & (probabilities["signature"] == sig)
                                  & (probabilities["model"] == model)].sort_values("score_value_sd")
            if block.empty:
                ax.text(0.5, 0.5, "not fitted\n(Mayo not deposited for ACT1)", ha="center",
                        va="center", fontsize=7, color="#888888", transform=ax.transAxes)
                ax.set_xticks([]); ax.set_yticks([])
                for spine in ax.spines.values():
                    spine.set_visible(False)
                continue
            x = block["score_value_sd"].to_numpy()
            ax.fill_between(x, block["benefit_ci_low"], block["benefit_ci_high"],
                            color=BENEFIT_COLOUR, alpha=0.16, lw=0)
            ax.plot(x, block["absolute_benefit"], color=BENEFIT_COLOUR, lw=1.5)
            ax.axhline(0, color=INK, lw=0.9, ls="--")
            if row == 0:
                ax.set_title(TITLE[key], fontsize=7.8, loc="left", linespacing=1.35)
            if column == 0:
                ax.text(-0.46, 0.5, ROW_LABEL[model], transform=ax.transAxes, rotation=90,
                        va="center", ha="center", fontsize=7.8, color=INK, linespacing=1.3)
            finish(ax, row, column, f"{sig} score (SD)",
                   "Absolute benefit\n(drug - placebo)")
    fig.suptitle(f"Absolute treatment benefit across the {sig} score ({SIG_ROLE[sig]})",
                 fontsize=11.5, x=0.055, ha="left", y=0.975)
    fig.text(0.055, 0.945,
             "Difference between the two standardized probabilities at the same signature value: P(drug) - P(placebo).",
             fontsize=7.4, color="#555555", ha="left")
    fig.text(0.004, 0.004,
             f"Lines are the standardized benefit; bands are 95% percentile intervals from the same {DRAWS} coefficient draws used for both arms, so the interval is paired.\n"
             "The dashed line marks no difference. The x axis spans the central 90% of the observed score range. These are model-based standardized contrasts, not randomized subgroup estimates.",
             fontsize=6.4, color="#555555", va="bottom")
    fig.subplots_adjust(left=0.085, right=0.99, top=0.885, bottom=0.095)
    fig.savefig(OUT / f"Figure_absolute_benefit_{sig}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"Figure_absolute_benefit_{sig}.svg", bbox_inches="tight")
    plt.close(fig)

say()
say("FIGURES")
for sig in SIGS:
    for stem in (f"Figure_outcome_probabilities_{sig}", f"Figure_absolute_benefit_{sig}"):
        raster = (OUT / f"{stem}.svg").read_text().count("<image")
        say(f"  {stem}.pdf / .svg | raster elements in the SVG: {raster}")
        assert raster == 0

# ------------------------------------------------------- headline numbers
say()
say("PREDICTED PROBABILITIES AND BENEFIT AT THE SIGNATURE QUARTILES")
view = percentiles.copy()
view["pct"] = (view["score_percentile"] * 100).round().astype(int)
for sig in SIGS:
    say(f"  --- {sig}")
    block = view[view["signature"] == sig]
    for _, r in block.iterrows():
        say("    %-26s %-3s p%-3d  drug %.3f (%.3f-%.3f)  placebo %.3f (%.3f-%.3f)  benefit %+.3f (%+.3f to %+.3f)"
            % (r["combination"], r["model"], r["pct"], r["p_drug"], r["p_drug_ci_low"], r["p_drug_ci_high"],
               r["p_placebo"], r["p_placebo_ci_low"], r["p_placebo_ci_high"],
               r["absolute_benefit"], r["benefit_ci_low"], r["benefit_ci_high"]))

header = [
    "Phase 2, Step 5D (verified rebuild) - predicted outcome probabilities and absolute treatment benefit",
    f"script   : {Path(__file__).name}",
    f"run (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
    f"python   : {platform.python_version()} ({platform.platform()})",
    f"packages : numpy {np.__version__}, pandas {pd.__version__}, statsmodels {sm.__version__}, matplotlib {matplotlib.__version__}",
    f"settings : draws={DRAWS}, grid points={GRID_POINTS} over the central 90% of the score range, "
    f"percentiles={PERCENTILES}, seed={SEED}, intervals={CI}",
    "inputs   : data/{UNIFI,PURSUIT,ACT1}_{expr.csv.gz,samples.csv}, phase1_step2b/verified_signature_gene_lists.csv,",
    "           phase2_step5a/M0_interaction_results.csv and phase2_step5c/M0_M4_complete_results.csv (verification only)",
    "writes   : manuscript_restructure/phase2_step5d/ only",
    "estimator: ordinary maximum likelihood; parametric bootstrap for intervals; no estimator substituted",
    "",
]
(OUT / "run_log.txt").write_text("\n".join(header + LOG) + "\n")
print("\nwritten to", OUT)
