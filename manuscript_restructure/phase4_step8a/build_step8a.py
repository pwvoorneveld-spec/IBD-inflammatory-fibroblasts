"""Audit prior anti-TNF metadata and export descriptive Step 8A comparisons.

From project1a: .venv/bin/python -I manuscript_restructure/phase4_step8a/build_step8a.py
"""
from pathlib import Path
import runpy
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))
COHORTS = {
    "UNIFI": ("GSE206285", 550, "https://sites.duke.edu/gijournalclub/files/2019/10/nejmoa1900750.pdf"),
    "PURSUIT": ("GSE92415", 87, "https://onlinelibrary.wiley.com/doi/abs/10.1111/apt.13291"),
    "ACT1": ("GSE23597", 44, "https://naspghan.org/files/documents/pdfs/training/curriculum-resources/ibd/ACT_1_and_2.pdf"),
}
ENDPOINTS = {
    "UNIFI": [("outcome", "Mucosal healing, week 8", "mucosal healing at week 8", {"Y": 1, "N": 0}),
              ("outcome2", "Clinical remission, week 8", "clinical remission at week 8", {"Y": 1, "N": 0})],
    "PURSUIT": [("outcome", "Clinical response, week 6", "wk6response", {"Yes": 1, "No": 0})],
    "ACT1": [("outcome", "Clinical response, week 8", "wk8 response", {"Yes": 1, "No": 0}),
             ("outcome2", "Clinical response, week 30", "wk30 response", {"Yes": 1, "No": 0})],
}
SCORES = {
    "S2": "Inflammatory fibroblasts (S2)", "S1": "Inflammatory fibroblasts (S1)",
    "Li-5": "Li-5 fibroblast score", "OSM": "OSM ligand", "OSMR": "OSMR receptor",
    "OSM_AXIS": "Composite OSM-axis score", "Fibroblast_identity_25": "Generic fibroblasts",
    "INFL_NOFIB": "Revised 17-gene inflammation score",
    "EPITHELIAL_DIFFERENTIATION": "Epithelial differentiation",
}
GROUPS = {"Unexposed": "#347CA5", "Exposed": "#D19A28"}
TOL = 1e-10


def audit_metadata():
    rows, outcomes, baseline, baselines = [], [], [], {}
    for trial, (accession, n_expected, protocol) in COHORTS.items():
        frame = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
        frame = frame.loc[frame.arm.isin(["drug", "placebo"])].copy()
        assert len(frame) == n_expected and frame.index.is_unique and frame.patient.is_unique
        raw = AUDIT["read_geo_series_metadata"](ROOT / f"raw/{accession}_series_matrix.txt.gz").loc[frame.index]
        assert not any(any(term in name.lower() for term in ("prior", "history", "failure", "previous"))
                       for name in raw.columns)
        if trial == "UNIFI":
            source = "raw/GSE206285_additional_sample_metadata.tsv.gz"
            add = pd.read_csv(ROOT / source, sep="\t").set_index("Accession").loc[frame.index]
            history = add["Field[Anti_TNF_history]"]
            assert set(history) == {"Y", "N"} and history.notna().all()
            np.testing.assert_array_equal(history.map({"Y": 1, "N": 0}), frame.prior_antiTNF)
            np.testing.assert_array_equal(pd.to_numeric(add["Field[Mayo_score]"]), frame.mayo)
            frame["exposure_group"] = history.map({"Y": "Exposed", "N": "Unexposed"})
            field = "Field[Anti_TNF_history]"
            coding = "Y = exposed; N = unexposed"
            available_classes = ("Anti-TNF class flag only. Full-trial eligibility includes TNF antagonists and "
                                 "vedolizumab; individual agents and other classes are absent from this release.")
        else:
            assert frame.prior_antiTNF.eq(0).all()
            frame["exposure_group"] = "Unknown in deposited patient metadata"
            source = f"raw/{accession}_series_matrix.txt.gz; scripts/01_load.py"
            field = "No deposited patient-level prior anti-TNF field"
            coding = "Loader default 0; prior anti-TNF excluded by trial eligibility"
            available_classes = ("No linked previous treatment classes. Trial eligibility refers to "
                                 "corticosteroids and thiopurines" +
                                 (" and 5-aminosalicylates." if trial == "PURSUIT" else "."))
            if trial == "PURSUIT":
                np.testing.assert_array_equal(pd.to_numeric(raw["mayo score"]), frame.mayo)
            else:
                assert frame.mayo.isna().all()
        counts = frame.exposure_group.value_counts()
        rows.append({
            "cohort": trial, "accession": accession, "n_baseline_randomized": len(frame),
            "exposure_source": source, "exposure_field": field, "coding": coding,
            "n_exposed_recorded": counts.get("Exposed", 0), "n_unexposed_recorded": counts.get("Unexposed", 0),
            "n_unknown_in_deposit": len(frame) if trial != "UNIFI" else 0,
            "n_unexposed_by_eligibility_only": len(frame) if trial != "UNIFI" else 0,
            "n_failure_status_documented": 0, "can_distinguish_exposure_from_failure": "No linked failure label",
            "previous_treatment_classes": available_classes, "trial_eligibility_reference": protocol,
            "n_mayo_available": frame.mayo.notna().sum(),
            "n_crp_available": frame.CRP.notna().sum(),
            "n_calprotectin_available": frame.Calprotectin.notna().sum(),
            "n_lamina_propria_neutrophil_grade_available": frame.Neutrophils_LP.notna().sum(),
            "n_epithelial_neutrophil_grade_available": frame.Neutrophils_Epithelium.notna().sum(),
            "n_disease_duration_available": frame.Disease_duration.notna().sum(),
            "eligible_for_exposure_comparison": set(frame.exposure_group) == set(GROUPS),
        })
        grouped = [("All randomized baseline patients", frame)]
        if trial == "UNIFI":
            grouped += list(frame.groupby("exposure_group", sort=False))
        for group, subset in grouped:
            for field_name in ("mayo", "CRP", "Calprotectin", "Disease_duration",
                               "Neutrophils_LP", "Neutrophils_Epithelium"):
                baseline.append({"cohort": trial, "group": group, "field": field_name,
                                 **describe(subset[field_name])})
        for column, endpoint, raw_column, mapping in ENDPOINTS[trial]:
            np.testing.assert_array_equal(raw[raw_column].map(mapping).astype(float), frame[column].astype(float))
            for group, subset in grouped:
                for arm, arm_subset in subset.groupby("arm", sort=False):
                    y = arm_subset[column]
                    outcomes.append({"cohort": trial, "endpoint": endpoint, "outcome_column": column, "group": group,
                                     "arm": arm, "n_baseline": len(y), "n_observed": y.notna().sum(),
                                     "n_missing": y.isna().sum(), "n_events": int(y.sum())})
        baselines[trial] = frame
    return baselines, pd.DataFrame(rows), pd.DataFrame(baseline), pd.DataFrame(outcomes)


def describe(values):
    observed = values.dropna()
    return dict(n_group=len(values), n_observed=len(observed), n_missing=values.isna().sum(),
                q1=observed.quantile(.25), median=observed.median(), q3=observed.quantile(.75))


def recover_scores(frame):
    membership = pd.read_csv(MR / "phase3_step6a/verified_gene_membership.csv")
    genes = {}
    for score in SCORES:
        rows = membership.loc[membership.signature.eq(score)].sort_values("rank")
        assert rows.weight_sign.eq(1).all() and rows.gene.is_unique and len(rows)
        genes[score] = rows.gene.tolist()
    # Frozen historical S3 is included only for validation against script 18.
    genes["historical_S3"] = membership.loc[membership.signature.eq("S3")].sort_values("rank").gene.tolist()
    verified, _, z = AUDIT["compute_scores_independent"]("UNIFI", genes)
    assert verified.index.equals(frame.index)
    coverage = pd.read_csv(MR / "phase3_step6a/platform_coverage.csv")
    for score in SCORES:
        actual = coverage.loc[coverage.cohort.eq("UNIFI") & coverage.signature.eq(score), "scored_genes"].item()
        assert [g for g in genes[score] if g in z.index and z.loc[g].notna().all()] == actual.split(";")
    locked = pd.read_csv(MR / "phase3_step7a/scatterplot_source_data.csv").set_index(["cohort", "sample_id"]).loc["UNIFI"]
    assert set(locked.index) == set(frame.index)
    columns = [score for score in SCORES if score in locked]
    np.testing.assert_allclose(locked.loc[frame.index, columns], verified[columns], atol=TOL, rtol=0)
    np.testing.assert_allclose(verified[list(SCORES)].mean(), 0, atol=TOL)
    np.testing.assert_allclose(verified[list(SCORES)].std(ddof=1), 1, atol=TOL)
    legacy = pd.read_csv(ROOT / "data/scores.csv", index_col=0).loc[frame.index]
    checks = []
    for score, old in {"S1": "INFLAMMATORY_FIBROBLAST", "OSM_AXIS": "OSM_AXIS",
                       "EPITHELIAL_DIFFERENTIATION": "EPITHELIAL_DIFFERENTIATION"}.items():
        old_values = legacy[old]
        expected = (old_values - old_values.mean()) / old_values.std(ddof=1)
        error = (verified[score] - expected).abs().max()
        assert error < TOL
        checks.append({"check": f"{score} standardized historical patient scores", "reference": "data/scores.csv",
                       "items_compared": len(expected), "max_abs_difference": error})
    historic = pd.read_csv(ROOT / "results/fibroblast_characteristics_v1/score_associations.csv")
    prior_s3 = historic.loc[historic.model.eq("score ~ prior anti-TNF (unadjusted)") & historic.cohort.eq("UNIFI")]
    s3_marginal = verified.groupby(frame.exposure_group).historical_S3.mean()
    error = abs(s3_marginal["Exposed"] - s3_marginal["Unexposed"] - prior_s3.beta_SD.item())
    assert error < TOL and prior_s3.n.item() == len(frame)
    checks.append({"check": "Historical S3 unadjusted mean difference from group means",
                   "reference": "results/fibroblast_characteristics_v1/score_associations.csv",
                   "items_compared": 1, "max_abs_difference": error})
    return frame[["exposure_group", "mayo"]].join(verified[list(SCORES)]), checks


def verify_historical_population(frame):
    historic = pd.read_csv(ROOT / "results/unifi_prior_tnf.csv")
    assert len(historic) == 32 and not historic.duplicated(["outcome", "score"]).any()
    checks = []
    for column in ("outcome", "outcome2"):
        for group, prefix in (("Exposed", "exp"), ("Unexposed", "naive")):
            sub = frame.loc[frame.exposure_group.eq(group)].dropna(subset=[column, "mayo"])
            selected = historic.loc[historic.outcome.eq(column)]
            for suffix, value in (("n", len(sub)), ("resp_drug", int(sub.loc[sub.arm.eq("drug"), column].sum())),
                                  ("resp_pbo", int(sub.loc[sub.arm.eq("placebo"), column].sum()))):
                assert selected[f"{prefix}_{suffix}"].eq(value).all()
                checks.append({"outcome_column": column, "exposure_group": group, "metric": suffix,
                               "reconstructed_value": value, "reference_value": selected[f"{prefix}_{suffix}"].iloc[0],
                               "historical_score_rows_checked": len(selected), "source": "results/unifi_prior_tnf.csv"})
    return pd.DataFrame(checks)


def render(points, summary):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    limit = float(np.ceil(np.max(np.abs(points[list(SCORES)].to_numpy())) * 2 + 0.5) / 2)
    manifest = []
    for name in (*SCORES, "mayo"):
        title = SCORES.get(name, "Recorded baseline Mayo")
        values = summary.loc[summary.measure.eq(name)].set_index("exposure_group")
        fig, ax = plt.subplots(figsize=(3.85, 3.75))
        fig.subplots_adjust(left=0.16, right=0.95, bottom=0.18, top=0.87)
        rng = np.random.default_rng(20261211)
        labels = []
        for x, (group, colour) in enumerate(GROUPS.items()):
            v = points.loc[points.exposure_group.eq(group), name].dropna()
            jitter = rng.uniform(-0.23, 0.23, len(v))
            ax.scatter(x + jitter, v, s=8, color=colour, alpha=0.33, linewidth=0, rasterized=False)
            row = values.loc[group]
            ax.errorbar(x, row["median"], yerr=[[row["median"] - row.q1], [row.q3 - row["median"]]],
                        color="#333333", fmt="D", markersize=4, markerfacecolor="white",
                        markeredgewidth=0.9, elinewidth=1.35, capsize=5, zorder=5)
            labels.append(f"{group}\nn = {len(v)}")
        ax.set(xlim=(-0.48, 1.48), ylim=(4.5, 12.5) if name == "mayo" else (-limit, limit),
               ylabel="Mayo score (points)" if name == "mayo" else "Baseline-cohort score (SD)",
               xlabel="Previous anti-TNF exposure")
        ax.set_xticks([0, 1], labels)
        ax.tick_params(axis="x", length=0, pad=5)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#eaeaea", linewidth=0.6)
        if name != "mayo":
            ax.axhline(0, color="#a6a6a6", linewidth=0.65)
        ax.set_title(f"UNIFI  |  {title}", loc="left", fontsize=9, pad=10)
        ax.spines[["top", "right"]].set_visible(False)
        stem = f"unifi_{name.lower()}_by_previous_anti_tnf"
        for extension in ("svg", "pdf"):
            fig.savefig(OUT / f"{stem}.{extension}")
        plt.close(fig)
        ns = "{http://www.w3.org/2000/svg}"
        root = ET.parse(OUT / f"{stem}.svg")
        assert not root.findall(f".//{ns}image")
        labels_in_svg = {"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
        assert {"Exposed", "Unexposed", "Previous anti-TNF exposure"} <= labels_in_svg
        manifest.append({"cohort": "UNIFI", "measure": name,
                         "priority": "Principal" if name == "S2" else "Fibroblast/OSM review" if name in tuple(SCORES)[:6] else "Context",
                         "source_table": "baseline_plot_source_data.csv", "summary_table": "baseline_score_distributions.csv",
                         "svg": f"{stem}.svg", "pdf": f"{stem}.pdf"})
    return pd.DataFrame(manifest)


def main():
    baselines, inventory, severity, outcomes = audit_metadata()
    points, scores_qc = recover_scores(baselines["UNIFI"])
    points = points.rename_axis("sample_id").reset_index().assign(cohort="UNIFI")
    summaries, differences = [], []
    for name in (*SCORES, "mayo"):
        groups = {g: describe(points.loc[points.exposure_group.eq(g), name]) for g in GROUPS}
        for group, stats in groups.items():
            summaries.append({"cohort": "UNIFI", "measure": name, "exposure_group": group, **stats})
        differences.append({"cohort": "UNIFI", "measure": name,
                            "unexposed_median": groups["Unexposed"]["median"], "exposed_median": groups["Exposed"]["median"],
                            "median_difference_exposed_minus_unexposed": groups["Exposed"]["median"] - groups["Unexposed"]["median"],
                            "unit": "Mayo points" if name == "mayo" else "Baseline-cohort score SD"})
    tables = {"metadata_inventory": inventory, "baseline_metadata_availability": severity,
              "outcome_availability": outcomes, "baseline_plot_source_data": points,
              "baseline_score_distributions": pd.DataFrame(summaries), "baseline_median_differences": pd.DataFrame(differences),
              "historical_population_concordance": verify_historical_population(baselines["UNIFI"]),
              "historical_score_concordance": pd.DataFrame(scores_qc)}
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False)
    manifest = render(pd.read_csv(OUT / "baseline_plot_source_data.csv"),
                      pd.read_csv(OUT / "baseline_score_distributions.csv"))
    assert len(manifest) == 10
    manifest.to_csv(OUT / "figure_source_manifest.csv", index=False)
    print("UNIFI recorded exposure counts:", points.exposure_group.value_counts().to_dict())
    print("Verified raw exposure, Mayo and endpoint fields and all 32 historical outcome-model population rows.")
    print("Verified Step 7A and applicable historical scores; reproduced the historical S3 mean difference from group means.")
    print("Exported 10 standalone SVGs with editable text and vector elements, plus matching PDFs.")


if __name__ == "__main__":
    main()
