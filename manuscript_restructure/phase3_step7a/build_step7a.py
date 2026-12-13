"""Reproduce the descriptive Step 7A tables and standalone scatter panels.

From project1a: .venv/bin/python -I manuscript_restructure/phase3_step7a/build_step7a.py
"""
from itertools import combinations
from pathlib import Path
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
STEP6A = OUT.parent / "phase3_step6a"
COHORTS = {
    "UNIFI": {"drug": 364, "placebo": 186},
    "PURSUIT": {"drug": 59, "placebo": 28},
    "ACT1": {"drug": 31, "placebo": 13},
}
NAMES = ("S2", "S1", "Li-5", "OSM", "OSMR", "OSM_AXIS", "Fibroblast_identity_25", "INFL_NOFIB")
OSM_MEASURES = ("OSM", "OSMR", "OSM_AXIS")
SCATTERS = (("OSM", "S2"), ("OSMR", "S2"), ("OSM_AXIS", "S2"), ("OSM", "OSMR"))
LABELS = {"OSM": "OSM ligand", "OSMR": "OSMR receptor", "OSM_AXIS": "Composite OSM-axis score",
          "S2": "Inflammatory fibroblast score (S2)"}
TOL = 1e-10


def score_set(z, genes):
    # Step 2 and Step 6A score the measured genes, with no platform-specific replacements.
    present = [gene for gene in genes if gene in z.index]
    assert present and z.loc[present].notna().all().all()
    return z.loc[present].mean(), present


def load_scores(cohort, genes, coverage):
    meta = pd.read_csv(ROOT / f"data/{cohort}_samples.csv", index_col=0, usecols=[0, 3])
    meta = meta.loc[meta.arm.isin(["drug", "placebo"])]
    ids = meta.index
    assert ids.is_unique and meta.arm.value_counts().to_dict() == COHORTS[cohort]
    expression = pd.read_csv(ROOT / f"data/{cohort}_expr.csv.gz", index_col=0).loc[:, ids]
    assert expression.index.is_unique and expression.columns.equals(ids)
    sd = expression.std(axis=1, ddof=1).replace(0, np.nan)
    z = expression.sub(expression.mean(axis=1), axis=0).div(sd, axis=0)
    scores = pd.DataFrame(index=ids)
    for name in NAMES:
        raw, present = score_set(z, genes[name])
        assert present == coverage.loc[(cohort, name), "scored_genes"].split(";")
        scores[name] = (raw - raw.mean()) / raw.std(ddof=1)
    assert np.isfinite(scores.to_numpy()).all()
    np.testing.assert_allclose(scores.mean(), 0, atol=TOL)
    np.testing.assert_allclose(scores.std(ddof=1), 1, atol=TOL)
    return scores, z


def rho(x, y):
    """Spearman coefficient only, with average ranks for ties."""
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])


def partial_rho(x, y, adjustment):
    """Pearson correlation of residuals from two linear regressions of ranks."""
    adjust_ranks = rankdata(adjustment)
    design = np.column_stack([np.ones(len(adjustment)), adjust_ranks])
    ranked = np.column_stack([rankdata(x), rankdata(y)])
    residuals = ranked - design @ np.linalg.lstsq(design, ranked, rcond=None)[0]
    return float(np.corrcoef(residuals.T)[0, 1])


def build_tables():
    membership = pd.read_csv(STEP6A / "verified_gene_membership.csv")
    genes = {}
    for name in NAMES:
        rows = membership.loc[membership.signature.eq(name)].sort_values("rank")
        assert len(rows) and rows.gene.is_unique and rows.weight_sign.eq(1).all()
        genes[name] = rows.gene.tolist()
    coverage = pd.read_csv(STEP6A / "platform_coverage.csv").set_index(["cohort", "signature"])
    prior = pd.read_csv(STEP6A / "signature_correlations.csv").set_index(["cohort", "signature_1", "signature_2"])
    point_tables, recovered, sensitivities, partials = [], [], [], []
    max_delta = 0.0
    for cohort in COHORTS:
        scores, z = load_scores(cohort, genes, coverage)
        point_tables.append(scores.rename_axis("sample_id").reset_index().assign(cohort=cohort))
        for left, right in combinations(NAMES, 2):
            previous = prior.loc[(cohort, left, right)]
            assert previous.n_samples == len(scores)
            delta = abs(previous.spearman_rho - rho(scores[left], scores[right]))
            assert delta < TOL, (cohort, left, right, delta)
            max_delta = max(max_delta, delta)
            recovered.append((cohort, left, right, len(scores), previous.spearman_rho))

        for reference in ("S2", "S1", "Li-5"):
            shared = set(genes["OSM_AXIS"]) & set(genes[reference])
            assert shared == {"IL11", "IL13RA2"}
            reduced_osm = [g for g in genes["OSM_AXIS"] if g not in shared]
            reduced_fib = [g for g in genes[reference] if g not in shared]
            osm, measured_osm = score_set(z, reduced_osm)
            fib, measured_fib = score_set(z, reduced_fib)
            assert not (set(measured_osm) & set(measured_fib))
            full = prior.loc[(cohort, "OSM_AXIS", reference), "spearman_rho"]
            reduced = rho(osm, fib)
            sensitivities.append({
                "cohort": cohort, "fibroblast_signature": reference, "n_samples": len(scores),
                "shared_genes_removed_from_both": ";".join(sorted(shared)),
                "osm_axis_genes_defined_remaining": len(reduced_osm),
                "fibroblast_genes_defined_remaining": len(reduced_fib),
                "osm_axis_genes_scored_remaining": len(measured_osm),
                "fibroblast_genes_scored_remaining": len(measured_fib),
                "osm_axis_genes_scored": ";".join(measured_osm),
                "fibroblast_genes_scored": ";".join(measured_fib),
                "full_score_rho": full, "shared_gene_removed_rho": reduced, "change_in_rho": reduced - full,
            })

        for measure in OSM_MEASURES:
            a = prior.loc[(cohort, measure, "S2"), "spearman_rho"]
            b = prior.loc[(cohort, measure, "INFL_NOFIB"), "spearman_rho"]
            c = prior.loc[(cohort, "S2", "INFL_NOFIB"), "spearman_rho"]
            partial = partial_rho(scores[measure], scores.S2, scores.INFL_NOFIB)
            np.testing.assert_allclose(partial, (a - b * c) / np.sqrt((1 - b*b) * (1 - c*c)),
                                       atol=TOL, rtol=0)
            partials.append((cohort, measure, "S2", "INFL_NOFIB", len(scores), a, b, c, partial))
    print(f"Recovered {len(recovered)} Step 6A correlations; largest reconstruction difference {max_delta:.3g}.")
    print("Validated 9 shared-gene comparisons and 9 partial rank correlations.")
    return {
        "scatterplot_source_data": pd.concat(point_tables, ignore_index=True)[["cohort", "sample_id", *NAMES]],
        "existing_score_correlations": pd.DataFrame(recovered, columns=[
            "cohort", "signature_1", "signature_2", "n_samples", "spearman_rho"]),
        "shared_gene_sensitivity": pd.DataFrame(sensitivities),
        "inflammation_partial_correlations": pd.DataFrame(partials, columns=[
            "cohort", "osm_measure", "fibroblast_signature", "adjustment_score", "n_samples",
            "osm_s2_rho", "osm_inflammation_rho", "s2_inflammation_rho", "partial_spearman_rho"]),
    }


def render(points, recovered):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                         "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.facecolor": "white"})
    lookup = recovered.set_index(["cohort", "signature_1", "signature_2"])
    values = points[["OSM", "OSMR", "OSM_AXIS", "S2"]].to_numpy()
    limit = float(np.ceil(np.max(np.abs(values)) * 2 + 0.5) / 2)
    step = 2 if limit <= 6 else 3
    tick_span = int(limit / step) * step
    ticks = np.arange(-tick_span, tick_span + 1, step)
    manifest = []
    for cohort in COHORTS:
        data = points.loc[points.cohort.eq(cohort)]
        for x_name, y_name in SCATTERS:
            ordered = sorted((x_name, y_name), key=NAMES.index)
            statistic = lookup.loc[(cohort, *ordered), "spearman_rho"]
            fig, ax = plt.subplots(figsize=(3.8, 3.8))
            fig.subplots_adjust(left=0.16, right=0.96, bottom=0.145, top=0.9)
            ax.set(xlim=(-limit, limit), ylim=(-limit, limit), xticks=ticks, yticks=ticks,
                   xlabel=f"{LABELS[x_name]} (SD)", ylabel=f"{LABELS[y_name]} (SD)", aspect="equal")
            ax.set_axisbelow(True)
            ax.grid(color="#e7e7e7", linewidth=0.55)
            ax.axvline(0, color="#aaa9a5", linewidth=0.6)
            ax.axhline(0, color="#aaa9a5", linewidth=0.6)
            ax.scatter(data[x_name], data[y_name], marker="o", s=10, color="#347CA5",
                       alpha=0.55, linewidth=0, rasterized=False)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_title(f"{cohort}  |  n = {len(data)}  |  Spearman ρ = {statistic:.2f}", loc="left", fontsize=9, pad=9)
            stem = f"{cohort.lower()}_{x_name.lower()}_versus_{y_name.lower()}"
            for extension in ("svg", "pdf"):
                fig.savefig(OUT / f"{stem}.{extension}")
            plt.close(fig)
            ns = "{http://www.w3.org/2000/svg}"
            root = ET.parse(OUT / f"{stem}.svg")
            assert not root.findall(f".//{ns}image")
            labels = {"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
            assert {f"{LABELS[x_name]} (SD)", f"{LABELS[y_name]} (SD)"} <= labels
            manifest.append({"cohort": cohort, "x_score": x_name, "y_score": y_name, "axis_min_sd": -limit,
                             "axis_max_sd": limit, "source_table": "scatterplot_source_data.csv",
                             "statistic_source": "existing_score_correlations.csv",
                             "svg": f"{stem}.svg", "pdf": f"{stem}.pdf"})
    pd.DataFrame(manifest).to_csv(OUT / "figure_source_manifest.csv", index=False)
    print(f"Exported {len(manifest)} standalone editable SVG/PDF scatter panels with common limits ±{limit:g} SD.")


def main():
    tables = build_tables()
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False)
    render(pd.read_csv(OUT / "scatterplot_source_data.csv"),
           pd.read_csv(OUT / "existing_score_correlations.csv"))


if __name__ == "__main__":
    main()
