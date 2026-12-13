"""Reproduce the descriptive Step 7B joint models, diagnostics, and forest panels.

From project1a: .venv/bin/python -I manuscript_restructure/phase3_step7b/build_step7b.py
"""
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
from scipy.optimize import linprog
import statsmodels.api as sm

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
STEP6B = MR / "phase3_step6b"
STEP7A = MR / "phase3_step7a"
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))
OSM = ("OSM", "OSMR", "OSM_AXIS")
FEATURES = ("S2", *OSM)
CONTRASTS = ("drug", "placebo", "interaction")
STATS = ("log_or", "se", "or", "ci_low", "ci_high")
ENDPOINTS = {"UNIFI_mucosal_healing": "outcome", "UNIFI_clinical_remission": "outcome2",
             "PURSUIT_clinical_response": "outcome", "ACT1_clinical_response": "outcome"}
ADJUSTMENTS = {"M0": "J0", "M2": "J2", "M4": "J4"}
COUNTS = ("n", "events", "n_drug", "events_drug", "n_placebo", "events_placebo")
Z95 = 1.959963985
TOL = 1e-8
COLOURS = {"drug": "#347CA5", "placebo": "#D19A28", "interaction": "#444444"}


def reference_estimates():
    source = pd.read_csv(STEP6B / "comparative_outcome_models.csv")
    mask = source.signature.isin(FEATURES) & source.model.isin(ADJUSTMENTS)
    fields = [f"{stat}_{contrast}" for contrast in CONTRASTS for stat in STATS]
    reference = source.loc[mask, ["combination", "cohort", "endpoint", "drug_label",
                                 "signature", "model", *COUNTS, *fields]].copy()
    assert len(reference) == 40 and source.loc[mask, "converged"].all()
    return reference


def load_baselines():
    # Verify the locked patient-level score artifact against the Step 6A definitions.
    membership = pd.read_csv(MR / "phase3_step6a/verified_gene_membership.csv")
    genes = {}
    for feature in (*FEATURES, "INFL_NOFIB"):
        rows = membership.loc[membership.signature.eq(feature)].sort_values("rank")
        assert rows.weight_sign.eq(1).all() and rows.gene.is_unique and len(rows)
        genes[feature] = rows.gene.tolist()
    assert genes["INFL_NOFIB"] == AUDIT["INFL17"]
    assert set(genes["S2"]) & set(genes["OSM_AXIS"]) == {"IL11", "IL13RA2"}
    locked = pd.read_csv(STEP7A / "scatterplot_source_data.csv").set_index(["cohort", "sample_id"])
    baselines = {}
    for trial in ("UNIFI", "PURSUIT", "ACT1"):
        frame, _, _ = AUDIT["compute_scores_independent"](trial, genes)
        assert frame.index.is_unique and frame.patient.is_unique
        previous = locked.loc[trial]
        assert set(previous.index) == set(frame.index)
        np.testing.assert_allclose(frame[list(genes)], previous.loc[frame.index, list(genes)], atol=TOL, rtol=0)
        baselines[trial] = frame
    return baselines


def joint_design(frame, measure, model):
    arm = frame.arm.eq("drug").astype(float)
    cols = {"intercept": np.ones(len(frame)), "S2": frame.S2, measure: frame[measure], "arm": arm,
            "S2:arm": frame.S2 * arm, f"{measure}:arm": frame[measure] * arm}
    if model in ("J2", "J4"):
        cols.update(Mayo=frame.mayo_std, **{"Mayo:arm": frame.mayo_std * arm})
    if model == "J4":
        cols.update(INFL_NOFIB=frame.INFL_NOFIB, **{"INFL_NOFIB:arm": frame.INFL_NOFIB * arm})
    return pd.DataFrame(cols, index=frame.index)


def design_diagnostics(design):
    x = design.to_numpy()
    z = x[:, 1:] - x[:, 1:].mean(axis=0)
    scales = np.linalg.norm(z, axis=0)
    standardized = np.divide(z, scales, out=np.zeros_like(z), where=scales > 0)
    normalized = np.column_stack([np.ones(len(z)) / np.sqrt(len(z)), standardized])
    rank = np.linalg.matrix_rank(normalized)
    vif = np.diag(np.linalg.inv(standardized.T @ standardized)) if rank == x.shape[1] else np.full(z.shape[1], np.nan)
    output = {"design_rank": rank, "n_terms": x.shape[1], "condition_number_raw": np.linalg.cond(x),
              "condition_number_standardized": np.linalg.cond(normalized),
              "max_vif": np.max(vif)}
    return output, dict(zip(design.columns[1:], vif))


def fit_joint(design, y, full_rank):
    x = design.to_numpy()
    if not full_rank:
        return None, None, {"status": "Rank deficient", "converged": False}
    margins = x * (2 * y - 1)[:, None]
    lp = linprog(np.zeros(x.shape[1]), A_ub=-np.vstack([margins, margins.sum(axis=0)]),
                 b_ub=np.r_[np.zeros(len(y)), -1], bounds=(None, None), method="highs")
    if lp.status != 2:
        status = "Complete or quasi-complete separation" if lp.success else f"Separation diagnostic failed: {lp.message}"
        return None, None, {"status": status, "converged": False}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = sm.Logit(y, x).fit(disp=False, maxiter=200)
            beta = np.asarray(model.params)
            covariance = np.asarray(model.cov_params())
    except (np.linalg.LinAlgError, ValueError, sm.tools.sm_exceptions.PerfectSeparationError) as error:
        return None, None, {"status": f"ML fit failed: {error}", "converged": False}

    converged = bool(model.mle_retvals["converged"])
    audit = {"status": "OK" if converged else "ML fit did not converge", "converged": converged,
             "fit_warnings": " | ".join(str(item.message) for item in caught)}
    if not converged or not np.isfinite(covariance).all() or not np.isfinite(beta).all():
        if converged:
            audit.update(status="ML fit returned nonfinite estimates", converged=False)
        return None, None, audit
    independent_beta, independent_cov = AUDIT["independent_logit_irls"](y, x)
    np.testing.assert_allclose(beta, independent_beta, atol=TOL, rtol=TOL)
    np.testing.assert_allclose(covariance, independent_cov, atol=TOL, rtol=TOL)
    info = -model.model.hessian(beta)
    audit.update(
        iterations=model.mle_retvals["iterations"],
        observed_information_condition_number=np.linalg.cond(info),
        max_abs_score_equation=np.max(np.abs(model.model.score(beta))),
        max_abs_beta_difference=np.max(np.abs(beta - independent_beta)),
        max_abs_covariance_difference=np.max(np.abs(covariance - independent_cov)),
    )
    return beta, covariance, audit


def contrast_vectors(columns, feature):
    contrast = np.zeros((3, len(columns)))
    contrast[0:2, columns.get_loc(feature)] = 1
    contrast[[0, 2], columns.get_loc(f"{feature}:arm")] = 1
    return dict(zip(CONTRASTS, contrast))


def covariance_correlation(left, right, covariance):
    return float((left @ covariance @ right) / np.sqrt((left @ covariance @ left) * (right @ covariance @ right)))


def estimate_rows(reference, columns, beta, covariance, context):
    for feature, arm in product(("S2", context["osm_measure"]), CONTRASTS):
        row = {**context, "feature": feature, "contrast": arm}
        separate = reference.loc[(context["combination"], context["separate_model"], feature)]
        row.update({f"separate_{stat}": separate[f"{stat}_{arm}"] for stat in STATS})
        if beta is None:
            row.update(joint_available=False, precision_flag="Joint estimate unavailable")
            yield row
            continue
        vector = contrast_vectors(columns, feature)[arm]
        fitted = float(vector @ beta)
        se = float(np.sqrt(vector @ covariance @ vector))
        lo, hi = np.exp([fitted - Z95 * se, fitted + Z95 * se])
        joint_width = 2 * Z95 * se
        separate_width = 2 * Z95 * row["separate_se"]
        flags = []
        if joint_width >= np.log(10):
            flags.append("Upper/lower CI bound ratio ≥ 10")
        if joint_width >= 1.5 * separate_width:
            flags.append("Log-scale CI width ≥ 1.5× separate")
        row.update(joint_available=True, joint_log_or=fitted, joint_se=se, joint_or=np.exp(fitted),
                   joint_ci_low=lo, joint_ci_high=hi, delta_log_or=fitted - row["separate_log_or"],
                   separate_ci_width_or=row["separate_ci_high"] - row["separate_ci_low"],
                   joint_ci_width_or=hi - lo, separate_ci_width_log=separate_width,
                   joint_ci_width_log=joint_width, ci_width_log_ratio=joint_width / separate_width,
                   delta_ci_width_log=joint_width - separate_width, precision_flag="; ".join(flags))
        yield row


def calculate(references):
    baselines = load_baselines()
    ref = references.set_index(["combination", "model", "signature"])
    populations = pd.read_csv(STEP6B / "analytical_population.csv").set_index("combination")
    diagnostics, terms, covariances, comparisons = [], [], [], []
    for combination, endpoint_column in ENDPOINTS.items():
        known = populations.loc[combination]
        cohort = known.cohort
        frame = baselines[cohort]
        include = frame[endpoint_column].notna()
        if cohort != "ACT1":
            include &= frame.mayo.notna()
        frame = frame.loc[include]
        drug = frame.arm.eq("drug")
        y = frame[endpoint_column].to_numpy(float)
        assert set(y) == {0, 1}
        counts = dict(n=len(frame), events=int(y.sum()), n_drug=int(drug.sum()), events_drug=int(y[drug].sum()),
                      n_placebo=int((~drug).sum()), events_placebo=int(y[~drug].sum()))
        assert all(counts[key] == known[key] for key in COUNTS)
        for measure, (separate_model, model) in product(OSM, ADJUSTMENTS.items()):
            if cohort == "ACT1" and model != "J0":
                continue
            context = dict(combination=combination, cohort=cohort, endpoint=known.endpoint, drug_label=known.drug_label,
                           osm_measure=measure, separate_model=separate_model, joint_model=model, **counts)
            for feature in ("S2", measure):
                separate = ref.loc[(combination, separate_model, feature)]
                assert all(separate[key] == counts[key] for key in COUNTS)
            design = joint_design(frame, measure, model)
            diag, vifs = design_diagnostics(design)
            beta, cov, fit = fit_joint(design, y, diag["design_rank"] == diag["n_terms"])
            diag.update(
                s2_osm_pearson_all=frame.S2.corr(frame[measure]),
                s2_osm_pearson_drug=frame.loc[drug, "S2"].corr(frame.loc[drug, measure]),
                s2_osm_pearson_placebo=frame.loc[~drug, "S2"].corr(frame.loc[~drug, measure]),
            )
            if cov is not None:
                left = contrast_vectors(design.columns, "S2")
                right = contrast_vectors(design.columns, measure)
                for arm in CONTRASTS:
                    diag[f"s2_osm_coefficient_corr_{arm}"] = covariance_correlation(left[arm], right[arm], cov)
                se = np.sqrt(np.diag(cov))
                for i, j in product(range(len(beta)), repeat=2):
                    covariances.append({**context, "term_1": design.columns[i], "term_2": design.columns[j],
                                        "covariance": cov[i, j], "correlation": cov[i, j] / (se[i] * se[j])})
            for index, term in enumerate(design.columns):
                terms.append({**context, "term": term, "vif": vifs.get(term),
                              "coefficient": None if beta is None else beta[index],
                              "standard_error": None if cov is None else np.sqrt(cov[index, index])})
            rows = list(estimate_rows(ref, design.columns, beta, cov, context))
            flags = []
            if diag["max_vif"] >= 5:
                flags.append("VIF ≥ 5")
            if diag["condition_number_standardized"] >= 15:
                flags.append("Standardized condition number ≥ 15")
            if any(abs(diag.get(f"s2_osm_coefficient_corr_{arm}", 0)) >= 0.8 for arm in CONTRASTS):
                flags.append("|S2–OSM coefficient correlation| ≥ 0.8")
            diagnostics.append({**context, **diag, **fit, "collinearity_flags": "; ".join(flags),
                                "precision_flagged_contrasts": sum(bool(r["precision_flag"]) for r in rows)})
            comparisons.extend(rows)
    assert len(diagnostics) == 30 and len(comparisons) == 180
    return {"joint_model_diagnostics": pd.DataFrame(diagnostics), "joint_model_terms": pd.DataFrame(terms),
            "joint_model_covariance": pd.DataFrame(covariances), "joint_vs_separate_estimates": pd.DataFrame(comparisons)}


def verify_reference_export():
    fields = [f"{stat}_{arm}" for arm in CONTRASTS for stat in STATS]
    keys = ["combination", "model", "signature"]
    previous = pd.read_csv(STEP6B / "comparative_outcome_models.csv").set_index(keys)
    saved = pd.read_csv(OUT / "separate_model_reference.csv").set_index(keys)
    pd.testing.assert_frame_equal(saved[[*COUNTS, *fields]], previous.loc[saved.index, [*COUNTS, *fields]],
                                  check_exact=True)
    plotted = pd.read_csv(OUT / "joint_vs_separate_estimates.csv")
    keys_in_plot = pd.MultiIndex.from_frame(plotted[["combination", "separate_model", "feature"]])
    for arm in CONTRASTS:
        mask = plotted.contrast.eq(arm).to_numpy()
        np.testing.assert_allclose(plotted.loc[mask, [f"separate_{stat}" for stat in STATS]],
                                   saved.loc[keys_in_plot[mask], [f"{stat}_{arm}" for stat in STATS]], atol=TOL, rtol=0)
    print("Verified 40 copied Step 6B rows and all 180 corresponding plot reference contrasts.")


def domain(table):
    lo = min(1, table.separate_ci_low.min(), table.joint_ci_low.min()) / 1.12
    hi = max(1, table.separate_ci_high.max(), table.joint_ci_high.max()) * 1.12
    lower_exp, upper_exp = int(np.ceil(np.log2(lo))), int(np.floor(np.log2(hi)))
    step = max(1, int(np.ceil((upper_exp - lower_exp) / 8)))
    exponents = np.arange(int(np.ceil(lower_exp / step)) * step, upper_exp + 1, step)
    return (lo, hi), 2.0 ** exponents


def render(estimates):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    manifest = []
    for kind, allowed in (("arm_associations", ("drug", "placebo")), ("interactions", ("interaction",))):
        selected = estimates.loc[estimates.contrast.isin(allowed)]
        for (combination, measure), rows in selected.groupby(["combination", "osm_measure"], sort=False):
            row0 = rows.iloc[0]
            category = "UNIFI review" if row0.cohort == "UNIFI" else "Supporting"
            # Share limits within each UNIFI endpoint. Keep the full supporting intervals
            # without letting ACT1's composite intervals compress plots for other measures.
            scale_rows = selected.loc[selected.combination.eq(combination)] if row0.cohort == "UNIFI" else rows
            limits, ticks = domain(scale_rows)
            fig, ax = plt.subplots(figsize=(7.1, 4.65 if len(rows) > 4 else 3.65))
            fig.subplots_adjust(left=0.30, right=0.965, top=0.76, bottom=0.15)
            ax.set(xscale="log", xlim=limits)
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.4g}"))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#eaeaea", linewidth=0.55)
            ax.axvline(1, color="#777777", linestyle="--", linewidth=0.7)
            ax.set_yticks([])
            ax.spines[["top", "left", "right"]].set_visible(False)
            axis_title = "Odds ratio" if kind == "arm_associations" else "Treatment interaction (ratio of odds ratios)"
            ax.set_xlabel(f"{axis_title} per baseline score SD with 95% CI", labelpad=8)
            transform = ax.get_yaxis_transform()
            y = 0.0
            for (separate, joint), sub in rows.groupby(["separate_model", "joint_model"], sort=False):
                ax.text(-0.035, y, f"{separate} and {joint}", transform=transform, ha="right", va="center",
                        weight="bold", color="#333333")
                ax.axhline(y, color="#dddddd", linewidth=0.6)
                y += 0.85
                for feature in ("S2", measure):
                    for row in sub.loc[sub.feature.eq(feature)].itertuples():
                        colour = COLOURS[row.contrast]
                        label = {"drug": row.drug_label, "placebo": "Placebo", "interaction": ""}[row.contrast]
                        ax.text(-0.035, y, f"{feature} · {label}" if label else feature, transform=transform,
                                ha="right", va="center", color=colour, weight="bold" if feature == "S2" else "normal")
                        for index, version in enumerate(("separate", "joint")):
                            if index and not row.joint_available:
                                ax.text(0.99, y + 0.15, "Joint estimate unavailable", transform=transform,
                                        ha="right", va="center", fontsize=7)
                                continue
                            odds, lo, hi = (getattr(row, f"{version}_{field}") for field in ("or", "ci_low", "ci_high"))
                            ax.errorbar(odds, y + (-0.15 if index == 0 else 0.15), xerr=[[odds - lo], [hi - odds]],
                                        fmt="o" if index == 0 else "D", color=colour, markersize=3.5,
                                        markerfacecolor="white" if index == 0 else colour, markeredgewidth=0.7,
                                        elinewidth=0.75, capsize=1.6)
                        y += 0.69
                    y += 0.17
                y += 0.2
            ax.set_ylim(y - 0.1, -0.5)
            fig.text(0.065, 0.955, f"{row0.cohort} · {row0.endpoint}", weight="bold", fontsize=12, va="top")
            subtitle = "Active treatment and placebo" if kind == "arm_associations" else "Treatment interactions"
            fig.text(0.065, 0.90, f"S2 and {measure}  |  {subtitle}  |  {row0.events} events / {row0.n}",
                     fontsize=9, va="top")
            handles = [Line2D([], [], marker="o", markerfacecolor="white", linestyle="none", color="#444444",
                              label="Separate model"),
                       Line2D([], [], marker="D", linestyle="none", color="#444444", label="Joint model")]
            fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.057, 0.86),
                       frameon=False, ncol=2, fontsize=8)
            stem = f"{combination.lower()}_s2_and_{measure.lower()}_{kind}"
            for extension in ("svg", "pdf"):
                fig.savefig(OUT / f"{stem}.{extension}")
            plt.close(fig)
            ns = "{http://www.w3.org/2000/svg}"
            root = ET.parse(OUT / f"{stem}.svg")
            assert not root.findall(f".//{ns}image")
            labels = {"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
            assert {"Separate model", "Joint model"} <= labels
            manifest.append(dict(review_tier=category, combination=combination, osm_measure=measure, kind=kind,
                                 contrasts=";".join(allowed), source_table="joint_vs_separate_estimates.csv",
                                 axis_min=limits[0], axis_max=limits[1],
                                 svg=f"{stem}.svg", pdf=f"{stem}.pdf"))
    assert len(manifest) == 24
    pd.DataFrame(manifest).to_csv(OUT / "figure_source_manifest.csv", index=False)


def main():
    references = reference_estimates()
    tables = calculate(references)
    tables["separate_model_reference"] = references
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False, float_format="%.17g")
    verify_reference_export()
    render(pd.read_csv(OUT / "joint_vs_separate_estimates.csv"))
    d = tables["joint_model_diagnostics"]
    print(d.status.value_counts().to_string())
    print(f"Maximum independent IRLS differences: beta {d.max_abs_beta_difference.max():.3g}; "
          f"covariance {d.max_abs_covariance_difference.max():.3g}")
    print("24 standalone editable SVG panels and matching PDFs exported.")


if __name__ == "__main__":
    main()
