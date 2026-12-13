"""Fit approved Step 6B models and rebuild the standalone manuscript panels.

Run from project1a with .venv/bin/python -I manuscript_restructure/phase3_step6b/build_step6b.py
"""
from __future__ import annotations

import runpy
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linprog
import statsmodels.api as sm

OUT = Path(__file__).resolve().parent
MR = OUT.parent
STEP6A = MR / "phase3_step6a"
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))
COMBINATIONS = {
    "UNIFI_mucosal_healing": "outcome",
    "UNIFI_clinical_remission": "outcome2",
    "PURSUIT_clinical_response": "outcome",
    "ACT1_clinical_response": "outcome",
}
MODELS = ("M0", "M1", "M2", "M3", "M4")
CONTRASTS = ("drug", "placebo", "interaction")
COLOURS = {"drug": "#347CA5", "placebo": "#D19A28", "interaction": "#444444"}
Z95 = 1.959963985
TOL = 1e-8


def load_inventory():
    inventory = pd.read_csv(OUT / "approved_signature_inventory.csv")
    verified = pd.read_csv(STEP6A / "verified_gene_membership.csv")
    assert inventory.plot_order.tolist() == list(range(1, 23))
    assert inventory.signature.is_unique
    genes = {}
    for row in inventory.itertuples():
        definition = verified.loc[verified.signature.eq(row.signature)].sort_values("rank")
        genes[row.signature] = row.gene_membership.split(";")
        assert definition.gene.tolist() == genes[row.signature]
        assert definition.weight_sign.eq(1).all() and len(definition) == row.n_genes
    assert genes["INFL_NOFIB"] == AUDIT["INFL17"]
    return inventory, genes


def fit(y, drug, score, mayo, inflammation, model):
    columns = [np.ones(len(y)), score, drug, score * drug]
    columns.extend([mayo, mayo * drug, inflammation, inflammation * drug][:MODELS.index(model)])
    design = np.column_stack(columns)
    assert np.isfinite(design).all() and np.linalg.matrix_rank(design) == design.shape[1]
    margins = design * (2 * y - 1)[:, None]
    # A nonnegative separator with at least one positive margin implies no finite ML estimate.
    separator = linprog(np.zeros(design.shape[1]), A_ub=-np.vstack([margins, margins.sum(axis=0)]),
                        b_ub=np.r_[np.zeros(len(y)), -1], bounds=(None, None), method="highs")
    assert separator.status in {0, 2}, separator.message
    if separator.success:
        return {"converged": False, "status": "Separated: no finite ML estimate"}, None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = sm.Logit(y, design).fit(disp=False, maxiter=200)
    assert result.mle_retvals["converged"], [str(item.message) for item in caught]
    beta = np.asarray(result.params)
    covariance = np.asarray(result.cov_params())
    independent_beta, independent_cov = AUDIT["independent_logit_irls"](y, design)
    np.testing.assert_allclose(beta, independent_beta, atol=TOL, rtol=TOL)
    np.testing.assert_allclose(covariance, independent_cov, atol=TOL, rtol=TOL)
    independent_delta = max(np.max(np.abs(beta - independent_beta)),
                            np.max(np.abs(covariance - independent_cov)))
    row = {"converged": True, "status": "OK", "warning": " | ".join(str(item.message) for item in caught)}
    contrasts = np.eye(len(beta))[[1, 1, 3]]
    contrasts[0, 3] = 1
    for name, vector in zip(CONTRASTS, contrasts):
        estimate = vector @ beta
        se = np.sqrt(vector @ covariance @ vector)
        assert np.isfinite(se) and se > 0
        row.update({
            f"log_or_{name}": estimate,
            f"se_{name}": se,
            f"or_{name}": np.exp(estimate),
            f"ci_low_{name}": np.exp(estimate - Z95 * se),
            f"ci_high_{name}": np.exp(estimate + Z95 * se),
        })
    row["p_interaction"] = float(2 * stats.norm.sf(abs(row["log_or_interaction"] / row["se_interaction"])))
    assert np.isclose(row["or_drug"] / row["or_placebo"], row["or_interaction"])
    return row, independent_delta


def calculate(inventory, genes):
    prior_pop = pd.read_csv(MR / "phase2_step5d/analytical_population.csv").set_index("combination")
    coverage = pd.read_csv(STEP6A / "platform_coverage.csv").set_index(["cohort", "signature"])
    populations, results, errors = [], [], []
    cohort_frames = {}
    for trial in prior_pop.cohort.unique():
        frame, zscores, _ = AUDIT["compute_scores_independent"](trial, genes)
        assert frame.index.is_unique and frame.patient.is_unique
        assert frame.arm.isin(["drug", "placebo"]).all()
        assert frame[["outcome"]].dropna().isin([0, 1]).all().all()
        np.testing.assert_allclose(frame[list(genes)].mean(), 0, atol=TOL)
        np.testing.assert_allclose(frame[list(genes)].std(ddof=1), 1, atol=TOL)
        np.testing.assert_allclose(frame["INFL_NOFIB"], frame["INFL17"], atol=TOL, rtol=0)
        for signature, gene_list in genes.items():
            measured = [gene for gene in gene_list if gene in zscores.index]
            scored = [gene for gene in measured if zscores.loc[gene].notna().all()]
            record = coverage.loc[(trial, signature)]
            assert record.n_mapped == len(measured) and record.scored_genes.split(";") == scored
        cohort_frames[trial] = frame
    for combination, endpoint_column in COMBINATIONS.items():
        previous = prior_pop.loc[combination]
        trial = previous.cohort
        frame = cohort_frames[trial]
        included = frame[endpoint_column].notna()
        if trial != "ACT1":
            included &= frame.mayo.notna()
        frame = frame.loc[included]
        y = frame[endpoint_column].to_numpy(float)
        drug = frame.arm.eq("drug").to_numpy(float)
        mayo = frame.mayo_std.to_numpy(float)
        infl = frame.INFL_NOFIB.to_numpy(float)
        population = {
            "combination": combination, "cohort": trial, "endpoint": previous.endpoint,
            "drug_label": previous.drug_label, "n": len(y), "events": int(y.sum()),
            "n_drug": int(drug.sum()), "events_drug": int(y[drug == 1].sum()),
            "n_placebo": int((1 - drug).sum()), "events_placebo": int(y[drug == 0].sum()),
        }
        assert set(y) == {0, 1}
        for field in ("n", "events", "n_drug", "events_drug", "n_placebo", "events_placebo"):
            assert population[field] == previous[field], (combination, field)
        populations.append(population)
        for entry in inventory.itertuples():
            name = entry.signature
            score = frame[name].to_numpy(float)
            allowed = MODELS[:1] if trial == "ACT1" else MODELS[:3] if name == "INFL_NOFIB" else MODELS
            for model in allowed:
                estimates, error = fit(y, drug, score, mayo, infl, model)
                results.append({**population, "signature": name, "plot_order": entry.plot_order,
                                "display_name": entry.display_name, "model": model,
                                "n_genes_defined": len(genes[name]),
                                "n_genes_measured": coverage.loc[(trial, name), "n_scored"],
                                **estimates})
                if error is not None:
                    errors.append(error)

    table = pd.DataFrame(results)
    assert len(table) == 346 and not table.duplicated(["combination", "signature", "model"]).any()
    table["q_interaction_bh"] = np.nan
    for _, family in table.loc[table.converged].groupby(["combination", "model"]):
        p = family.p_interaction.to_numpy()
        q = stats.false_discovery_control(p, method="bh")
        np.testing.assert_allclose(q, AUDIT["bh_manual"](p), atol=TOL, rtol=0)
        table.loc[family.index, "q_interaction_bh"] = q
    print(f"Finite ML estimates and independent IRLS agreement: {len(errors)}/{len(table)}; "
          f"largest coefficient/covariance difference {max(errors):.3g}")
    return table, pd.DataFrame(populations)


def historical_concordance(table):
    step5a = pd.read_csv(MR / "phase2_step5a/M0_interaction_results.csv").assign(model="M0")
    step5c = pd.read_csv(MR / "phase2_step5c/M0_M4_complete_results.csv")
    fibroblasts = ["S2", "S1", "Li-5", "Fibroblast_identity_25"]
    keys = ["combination", "signature", "model"]
    fields = [f"{stat}_{contrast}" for contrast in CONTRASTS
              for stat in ("log_or", "se", "or", "ci_low", "ci_high")] + ["p_interaction"]
    checks = []
    for name, previous, count in (("Step 5A", step5a, 16), ("Step 5C", step5c, 60)):
        previous = previous.loc[previous.signature.isin(fibroblasts)]
        assert len(previous) == count
        matched = table.merge(previous, on=keys, suffixes=("", "_ref"), validate="one_to_one")
        assert len(matched) == count and matched.converged.all()
        assert (matched.n == matched.n_ref).all() and (matched.events == matched.events_ref).all()
        for row in matched.to_dict("records"):
            diffs = [abs(row[field] - row[f"{field}_ref"]) for field in fields]
            assert max(diffs) < TOL, row
            checks.append({**{key: row[key] for key in keys}, "reference": name,
                           "n_statistics": len(fields), "max_abs_difference": max(diffs)})
    checks = pd.DataFrame(checks)
    print(f"Historical fibroblast concordance: {len(checks)} rows; maximum absolute difference "
          f"{checks.max_abs_difference.max():.3g}")
    return checks


def axis_domain(table, contrasts):
    lows = [table[f"ci_low_{name}"].min() for name in contrasts]
    highs = [table[f"ci_high_{name}"].max() for name in contrasts]
    limits = (min(1, *lows) / 1.13, max(1, *highs) * 1.13)
    # Choose compact powers of two to prevent crowded labels while retaining the same scales.
    exponent = np.arange(np.ceil(np.log2(limits[0])), np.floor(np.log2(limits[1])) + 1)
    if len(exponent) > 10:
        exponent = exponent[exponent % 2 == 0]
    return limits, 2.0 ** exponent


def forest(rows, inventory, combination, plot_type, tier, domain):
    association = plot_type == "arm_associations"
    contrasts = ("drug", "placebo") if association else ("interaction",)
    groups = list(inventory.groupby("biological_group", sort=False))
    figsize = (9.5, 11.8) if association else (8.7, 8.5)
    fig, ax = plt.subplots(figsize=figsize)
    fig.subplots_adjust(left=0.46 if association else 0.39, right=0.968, top=0.872, bottom=0.065)
    ax.set_xscale("log")
    ax.set_xlim(domain[0])
    ax.xaxis.set_major_locator(FixedLocator(domain[1]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.4g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_yticks([])
    ax.set_axisbelow(True)
    ax.grid(axis="x", linewidth=0.5, color="#eaeaea")
    ax.axvline(1, color="#777777", linewidth=0.7, linestyle="--")
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.set_xlabel(("Within-arm odds ratio" if association else "Treatment interaction (ratio of odds ratios)")
                  + " per 1 SD with 95% CI", labelpad=8)
    lookup = rows.set_index(["signature", "model"])
    model_ids = [model for model in MODELS if model in rows.model.unique()]
    markers = dict(M0="o", M1="o", M2="s", M3="D", M4="D")
    positions = dict(zip(model_ids, np.linspace(-0.2, 0.2, len(model_ids)))) if len(model_ids) > 1 else {model_ids[0]: 0}
    label_transform = ax.get_yaxis_transform()
    y = 0.0
    active = rows.drug_label.iloc[0]
    for group, members in groups:
        ax.text(-0.04, y, group, transform=label_transform, ha="right", va="center",
                fontsize=8.0, weight="bold", color="#333333")
        ax.axhline(y, color="#dedede", linewidth=0.55, zorder=0)
        y += 0.82
        for member in members.itertuples():
            for i, contrast in enumerate(contrasts):
                if i == 0:
                    ax.text(-0.045 if not association else -0.245, y + (0.36 if association else 0),
                            member.display_name, ha="right", va="center", transform=label_transform,
                            weight="bold" if member.signature == "S2" else "normal", fontsize=7.6)
                colour = COLOURS[contrast]
                if association:
                    ax.text(-0.027, y, active if contrast == "drug" else "Placebo",
                            ha="right", va="center", transform=label_transform, color=colour, fontsize=6.9)
                for model in model_ids:
                    key = (member.signature, model)
                    if key not in lookup.index:
                        continue
                    estimate = lookup.loc[key]
                    if not estimate.converged:
                        ax.text(0.99, y + positions[model], f"{model} unavailable",
                                transform=label_transform, va="center", ha="right", color=colour, fontsize=6)
                        continue
                    odds = estimate[f"or_{contrast}"]
                    low, high = estimate[f"ci_low_{contrast}"], estimate[f"ci_high_{contrast}"]
                    ax.errorbar(odds, y + positions[model], xerr=[[odds - low], [high - odds]],
                                fmt=markers[model], color=colour, markersize=3.0, elinewidth=0.7,
                                markeredgewidth=0.65, markerfacecolor="white" if model in ("M0", "M1") else colour,
                                capsize=1.6)
                y += 0.72 if association else 0.9
            y += 0.26 if association else 0.17
        y += 0.33
    ax.set_ylim(y - 0.16, -0.52)
    header = f"{rows.cohort.iloc[0]} · {rows.endpoint.iloc[0]}"
    fig.text(0.055, 0.961, header, size=13, weight="bold", va="top")
    desc = "Active treatment and placebo associations" if association else "Treatment interactions"
    fig.text(0.055, 0.932, f"{desc}  |  {int(rows.events.iloc[0])} events / {int(rows.n.iloc[0])} participants",
             size=9, va="top")
    handles = [Line2D([], [], marker=markers[model], color="#444444", ls="none",
                      markerfacecolor="white" if model in ("M0", "M1") else "#444444", ms=4, label=model)
               for model in model_ids]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.05, 0.91),
               frameon=False, ncol=len(handles), handletextpad=0.3, fontsize=8)
    if rows.cohort.iloc[0] != "ACT1":
        label = "INFL_NOFIB stops at M2." if tier == "intermediate" else "INFL_NOFIB is shown for M0. Adjusted estimates are in the supplementary panel."
        fig.text(0.055, 0.023, label, size=7, color="#444444")
    if tier == "intermediate":
        fig.text(0.35, 0.900, "Intermediate adjustments", size=8, va="top", color="#444444")
    stem = f"{combination.lower()}_{plot_type}_{tier}"
    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}")
    plt.close(fig)
    svg = ET.parse(OUT / f"{stem}.svg")
    namespace = "{http://www.w3.org/2000/svg}"
    assert not svg.findall(f".//{namespace}image")
    labels = {"".join(node.itertext()).strip() for node in svg.findall(f".//{namespace}text")}
    assert set(inventory.display_name) <= labels
    return stem


def generate_figures(results, inventory):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    manifest = []
    for plot_type, contrasts in (("arm_associations", ("drug", "placebo")), ("interactions", ("interaction",))):
        for tier, models in (("principal", ("M0", "M4")), ("intermediate", ("M1", "M2", "M3"))):
            selected = results.loc[results.model.isin(models)]
            domain = axis_domain(selected, contrasts)
            for combination, rows in selected.groupby("combination", sort=False):
                stem = forest(rows, inventory, combination, plot_type, tier, domain)
                manifest.append(dict(panel=stem, tier=tier, combination=combination,
                                     contrasts=";".join(contrasts), models=";".join(rows.model.unique()),
                                     source_table="comparative_outcome_models.csv", svg=f"{stem}.svg", pdf=f"{stem}.pdf"))
    assert len(manifest) == 14
    pd.DataFrame(manifest).to_csv(OUT / "figure_source_manifest.csv", index=False)


def main():
    inventory, genes = load_inventory()
    estimates, population = calculate(inventory, genes)
    historical = historical_concordance(estimates)
    estimates.to_csv(OUT / "comparative_outcome_models.csv", index=False)
    population.to_csv(OUT / "analytical_population.csv", index=False)
    historical.to_csv(OUT / "fibroblast_result_concordance.csv", index=False)
    generate_figures(pd.read_csv(OUT / "comparative_outcome_models.csv"), inventory)
    print("14 standalone SVG/PDF panels validated for editable SVG text and absence of embedded rasters.")
    print("Model rows by endpoint and adjustment:")
    print(estimates.groupby(["combination", "model"]).size().unstack(fill_value=0).to_string())
    print(estimates.status.value_counts().to_string())


if __name__ == "__main__":
    main()
