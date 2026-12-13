"""Reproduce UNIFI exposure-stratified observed outcomes, M0 fits and forest panels."""
from itertools import product
from pathlib import Path
import runpy
import warnings
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np
import pandas as pd
import statsmodels.api as sm

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
STEP8A = MR / "phase4_step8a"
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))
ENDPOINTS = {"outcome": ("mucosal_healing", "Mucosal healing, week 8"),
             "outcome2": ("clinical_remission", "Clinical remission, week 8")}
GROUPS = ("Unexposed", "Exposed")
FEATURES = ("S2", "OSM", "OSMR", "OSM_AXIS")
CONTRASTS = ("drug", "placebo", "interaction")
COLOUR = {"drug": "#347CA5", "placebo": "#D19A28", "interaction": "#444444"}
Z = 1.959963985
TOL = 1e-8


def load_baseline():
    locked = pd.read_csv(STEP8A / "baseline_plot_source_data.csv").set_index("sample_id")
    membership = pd.read_csv(MR / "phase3_step6a/verified_gene_membership.csv")
    genes = {name: membership.loc[membership.signature.eq(name)].sort_values("rank").gene.tolist() for name in FEATURES}
    frame, _, _ = AUDIT["compute_scores_independent"]("UNIFI", genes)
    assert len(frame) == 550 and frame.index.is_unique and frame.patient.is_unique
    assert set(frame.index) == set(locked.index)
    exposure = frame.prior_antiTNF.map({0: "Unexposed", 1: "Exposed"})
    assert exposure.value_counts().to_dict() == {"Unexposed": 269, "Exposed": 281}
    assert exposure.eq(locked.exposure_group).all()
    np.testing.assert_allclose(frame[list(FEATURES)], locked.loc[frame.index, list(FEATURES)], atol=TOL, rtol=0)
    np.testing.assert_allclose(locked[list(FEATURES)].mean(), 0, atol=TOL)
    np.testing.assert_allclose(locked[list(FEATURES)].std(ddof=1), 1, atol=TOL)
    return frame[["arm", *ENDPOINTS]].join(locked[["exposure_group", *FEATURES]])


def wilson(events, n):
    p = events / n
    factor = 1 + Z**2 / n
    mid = (p + Z**2 / (2 * n)) / factor
    half = Z * np.sqrt(p * (1 - p) / n + Z**2 / (4 * n**2)) / factor
    return max(0, mid - half), min(1, mid + half)


def observed_outcomes(baseline):
    rows, differences = [], []
    reference = pd.read_csv(STEP8A / "outcome_availability.csv").set_index(["cohort", "outcome_column", "group", "arm"])
    for (column, (_, endpoint)), group in product(ENDPOINTS.items(), GROUPS):
        arm_rows = {}
        for arm in ("drug", "placebo"):
            y = baseline.loc[baseline.exposure_group.eq(group) & baseline.arm.eq(arm), column]
            observed = y.dropna()
            assert set(observed) == {0, 1}
            events, n = int(observed.sum()), len(observed)
            counts = dict(n_baseline=len(y), n_observed=n, n_missing=y.isna().sum(), n_events=events)
            previous = reference.loc[("UNIFI", column, group, arm)]
            assert all(value == previous[key] for key, value in counts.items())
            low, high = wilson(events, n)
            arm_rows[arm] = dict(outcome_column=column, endpoint=endpoint, exposure_group=group, arm=arm,
                                **counts, proportion=events/n, ci_low=low, ci_high=high)
        drug, placebo = arm_rows["drug"], arm_rows["placebo"]
        rows.extend(arm_rows.values())
        p1, p0 = drug["proportion"], placebo["proportion"]
        rd = p1 - p0
        # Newcombe hybrid score interval for the difference between independent proportions.
        low = rd - np.hypot(p1 - drug["ci_low"], placebo["ci_high"] - p0)
        high = rd + np.hypot(drug["ci_high"] - p1, p0 - placebo["ci_low"])
        differences.append(dict(outcome_column=column, endpoint=endpoint, exposure_group=group,
                                active_events=drug["n_events"], active_n=drug["n_observed"],
                                placebo_events=placebo["n_events"], placebo_n=placebo["n_observed"],
                                risk_difference=rd, ci_low=low, ci_high=high,
                                method="Newcombe hybrid score with Wilson component intervals"))
    return pd.DataFrame(rows), pd.DataFrame(differences)


def separation(score, y):
    """Diagnose separation for one arm's intercept-plus-score model."""
    if len(np.unique(y)) == 1:
        return "Complete: only one outcome class"
    no, yes = score[y == 0], score[y == 1]
    gap = max(yes.min() - no.max(), no.min() - yes.max())
    if gap > 0:
        return "Complete"
    if gap == 0 and np.ptp(score) > 0:
        return "Quasi-complete"
    return "None detected"


def fit_m0(score, y, drug, separation_by_arm):
    design = np.column_stack([np.ones(len(y)), score, drug, score * drug])
    rank = np.linalg.matrix_rank(design)
    qc = dict(design_rank=rank, condition_number=np.linalg.cond(design), converged=False)
    if rank != design.shape[1]:
        return None, None, {**qc, "fit_status": "Rank deficient"}
    if any(status != "None detected" for status in separation_by_arm.values()):
        return None, None, {**qc, "fit_status": "No finite ML estimate: separation"}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = sm.Logit(y, design).fit(disp=False, maxiter=200)
            beta = np.asarray(model.params)
            covariance = np.asarray(model.cov_params())
    except (ValueError, np.linalg.LinAlgError, sm.tools.sm_exceptions.PerfectSeparationError) as error:
        return None, None, {**qc, "fit_status": f"ML fit failed: {error}"}
    qc["fit_warnings"] = " | ".join(str(item.message) for item in caught)
    if not model.mle_retvals["converged"] or not np.isfinite(covariance).all() or not np.isfinite(beta).all():
        return None, None, {**qc, "fit_status": "ML fit did not converge to finite estimates"}
    # Independently solve the factorized likelihood and transform the two arm fits to placebo coding.
    placebo = drug == 0
    by_arm = [AUDIT["independent_logit_irls"](y[mask], np.column_stack([np.ones(mask.sum()), score[mask]]))
              for mask in (placebo, ~placebo)]
    change_basis = np.block([[np.eye(2), np.zeros((2, 2))], [-np.eye(2), np.eye(2)]])
    independent_beta = change_basis @ np.concatenate([fit[0] for fit in by_arm])
    independent_cov = change_basis @ np.block([[by_arm[0][1], np.zeros((2, 2))],
                                                [np.zeros((2, 2)), by_arm[1][1]]]) @ change_basis.T
    np.testing.assert_allclose(beta, independent_beta, atol=TOL, rtol=TOL)
    np.testing.assert_allclose(covariance, independent_cov, atol=TOL, rtol=TOL)
    qc.update(converged=True, fit_status="OK", iterations=model.mle_retvals["iterations"],
              max_abs_score_equation=np.abs(model.model.score(beta)).max(),
              max_abs_beta_difference=np.abs(beta - independent_beta).max(),
              max_abs_covariance_difference=np.abs(covariance - independent_cov).max())
    return beta, covariance, qc


def associations(baseline):
    results, diagnostics, coefficients = [], [], []
    for (column, (_, endpoint)), group, feature in product(ENDPOINTS.items(), GROUPS, FEATURES):
        subset = baseline.loc[baseline.exposure_group.eq(group)].dropna(subset=[column])
        score, y = subset[feature].to_numpy(float), subset[column].to_numpy(float)
        assert np.isfinite(score).all() and set(y) == {0, 1}
        drug = subset.arm.eq("drug").to_numpy(int)
        counts = {arm: (int(mask.sum()), int(y[mask].sum()))
                  for arm, mask in (("drug", drug == 1), ("placebo", drug == 0))}
        sep = {arm: separation(score[drug == index], y[drug == index])
               for arm, index in (("drug", 1), ("placebo", 0))}
        context = dict(outcome_column=column, endpoint=endpoint, exposure_group=group, feature=feature,
                       model="M0", n=len(y), events=int(y.sum()), n_drug=counts["drug"][0],
                       events_drug=counts["drug"][1], n_placebo=counts["placebo"][0],
                       events_placebo=counts["placebo"][1])
        beta, covariance, qc = fit_m0(score, y, drug, sep)
        diagnostics.append({**context, "separation_drug": sep["drug"], "separation_placebo": sep["placebo"], **qc})
        if beta is not None:
            labels = ("intercept", "score", "arm", "score:arm")
            for i, j in product(range(4), repeat=2):
                coefficients.append({**context, "term_1": labels[i], "term_2": labels[j],
                                     "coefficient_term_1": beta[i], "covariance": covariance[i,j]})
        for contrast, vector in zip(CONTRASTS, np.asarray([[0,1,0,1], [0,1,0,0], [0,0,0,1]])):
            involved = ("drug", "placebo") if contrast == "interaction" else (contrast,)
            reasons = [f"{arm} has fewer than 10 events or non-events" for arm in involved
                       if min(counts[arm][1], counts[arm][0] - counts[arm][1]) < 10]
            row = {**context, "contrast": contrast, "converged": qc["converged"],
                   "fit_status": qc["fit_status"], "separation_drug": sep["drug"], "separation_placebo": sep["placebo"]}
            if beta is None:
                reasons.append("Finite ML estimate unavailable")
            else:
                log_or = vector @ beta
                se = np.sqrt(vector @ covariance @ vector)
                log_width = 2 * Z * se
                if log_width >= np.log(10):
                    reasons.append("Upper/lower confidence limit ratio ≥ 10")
                row.update(log_or=log_or, standard_error=se, odds_ratio=np.exp(log_or),
                           ci_low=np.exp(log_or-Z*se), ci_high=np.exp(log_or+Z*se), ci_width_log=log_width)
            row.update(unstable_or_sparse=bool(reasons), precision_flags="; ".join(reasons))
            results.append(row)
    assert len(results) == 48 and len(diagnostics) == 16
    return pd.DataFrame(results), pd.DataFrame(diagnostics), pd.DataFrame(coefficients)


def render(estimates):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    manifest = []
    for kind, allowed in (("arm_associations", CONTRASTS[:2]), ("interactions", CONTRASTS[2:])):
        selected = estimates.loc[estimates.contrast.isin(allowed)]
        low = min(1, selected.ci_low.min()) / 1.12
        high = max(1, selected.ci_high.max()) * 1.12
        lo_exp, hi_exp = int(np.ceil(np.log2(low))), int(np.floor(np.log2(high)))
        step = max(1, int(np.ceil((hi_exp - lo_exp) / 8)))
        ticks = 2.0 ** np.arange(int(np.ceil(lo_exp / step)) * step, hi_exp + 1, step)
        for column, (endpoint_id, endpoint) in ENDPOINTS.items():
            table = selected.loc[selected.outcome_column.eq(column)].set_index(["feature", "contrast", "exposure_group"])
            fig, ax = plt.subplots(figsize=(7.1, 4.65 if len(allowed) == 2 else 4.0))
            fig.subplots_adjust(left=.245, right=.965, top=.75, bottom=.185)
            ax.set(xscale="log", xlim=(low, high), yticks=[])
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.4g}"))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#eaeaea", linewidth=.55)
            ax.axvline(1, color="#777777", linestyle="--", linewidth=.7)
            ax.spines[["top", "left", "right"]].set_visible(False)
            axis_title = "Odds ratio" if len(allowed) == 2 else "Treatment interaction (ratio of odds ratios)"
            ax.set_xlabel(f"{axis_title} per baseline score SD with 95% CI", labelpad=8)
            transform = ax.get_yaxis_transform()
            y = 0.0
            for feature in FEATURES:
                for contrast in allowed:
                    colour = COLOUR[contrast]
                    label = {"drug": "Ustekinumab", "placebo": "Placebo", "interaction": ""}[contrast]
                    ax.text(-.032, y, f"{feature} · {label}" if label else feature, transform=transform,
                            ha="right", va="center", color=colour, weight="bold" if feature == "S2" else "normal")
                    for index, group in enumerate(GROUPS):
                        row = table.loc[(feature, contrast, group)]
                        pos = y + (-.16 if index == 0 else .16)
                        if not row.converged:
                            ax.text(.99, pos, f"{group}: estimate unavailable", transform=transform, ha="right", fontsize=7)
                            continue
                        ax.errorbar(row.odds_ratio, pos,
                                    xerr=[[row.odds_ratio-row.ci_low], [row.ci_high-row.odds_ratio]],
                                    fmt="o" if index == 0 else "D", color=colour, markersize=4,
                                    markerfacecolor="white" if index == 0 else colour, markeredgewidth=.8,
                                    elinewidth=.75, capsize=1.6)
                        if row.unstable_or_sparse:
                            ax.annotate("†", (row.ci_high, pos), xytext=(3, 0), textcoords="offset points",
                                        va="center", color=colour, fontsize=8)
                    y += .72
                y += .27
            ax.set_ylim(y-.33, -.54)
            fig.text(.055, .96, f"UNIFI · {endpoint}", fontsize=12, weight="bold", va="top")
            fig.text(.055, .901, "M0 by previous anti-TNF exposure", fontsize=9, va="top")
            handles = [Line2D([], [], marker="o", markerfacecolor="white", linestyle="none", color="#444444", label="Unexposed"),
                       Line2D([], [], marker="D", linestyle="none", color="#444444", label="Exposed")]
            fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.05,.86),
                       frameon=False, ncol=2, fontsize=8)
            fig.text(.055,.041,"† Sparse outcomes or wide confidence interval. See the numerical table for flags.", fontsize=7)
            stem = f"unifi_{endpoint_id}_by_previous_anti_tnf_{kind}"
            for extension in ("svg","pdf"):
                fig.savefig(OUT / f"{stem}.{extension}")
            plt.close(fig)
            ns = "{http://www.w3.org/2000/svg}"
            root = ET.parse(OUT / f"{stem}.svg")
            assert not root.findall(f".//{ns}image")
            labels = {"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
            assert set(GROUPS) <= labels
            manifest.append(dict(endpoint=endpoint, outcome_column=column, kind=kind, source_table="stratified_m0_estimates.csv",
                                 contrasts=";".join(allowed), axis_min=low, axis_max=high, svg=f"{stem}.svg", pdf=f"{stem}.pdf"))
    return pd.DataFrame(manifest)


def main():
    baseline = load_baseline()
    proportions, differences = observed_outcomes(baseline)
    estimates, diagnostics, coefficients = associations(baseline)
    tables = {"observed_outcome_proportions": proportions, "absolute_risk_differences": differences,
              "stratified_m0_estimates": estimates, "model_diagnostics": diagnostics, "model_coefficients_and_covariance": coefficients}
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False)
    manifest = render(pd.read_csv(OUT / "stratified_m0_estimates.csv"))
    assert len(manifest) == 4
    manifest.to_csv(OUT / "figure_source_manifest.csv", index=False)
    print("Verified 8 endpoint/arm/exposure outcome counts against Step 8A.")
    print(diagnostics.fit_status.value_counts().to_string())
    print(f"Maximum independent IRLS difference: coefficient {diagnostics.max_abs_beta_difference.max():.3g}; "
          f"covariance {diagnostics.max_abs_covariance_difference.max():.3g}.")
    print(f"Flagged {estimates.unstable_or_sparse.sum()} of 48 contrasts for sparse outcomes or wide intervals.")
    print("Exported 4 standalone SVG/PDF forest panels.")


if __name__ == "__main__":
    main()
