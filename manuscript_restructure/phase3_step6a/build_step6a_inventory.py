"""Rebuild Step 6A from local sources without running historical analysis scripts.

Run with project1a/.venv/bin/python -I build_step6a_inventory.py (any cwd).
"""
from __future__ import annotations

import ast
import json
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import squareform

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
STEP2B = OUT.parent / "phase1_step2b"
TRIALS = {
    "UNIFI": ("GSE206285", "GPL13158", 364, 186),
    "PURSUIT": ("GSE92415", "GPL13158", 59, 28),
    "ACT1": ("GSE23597", "GPL570", 31, 13),
}
MEAN_Z = "Unweighted mean of measured within-baseline gene z-scores"
TOL = 1e-10


@dataclass
class Programme:
    genes: list[str]
    rationale: str
    provenance: str
    original_method: str
    outcome_contribution: str
    family: str
    historical_name: str
    weights: dict[str, int]


def literal_assignments(path):
    """Read top-level literal definitions without executing legacy scripts."""
    values = {}
    for node in ast.parse((ROOT / path).read_text()).body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    try:
                        values[target.id] = ast.literal_eval(node.value)
                    except (ValueError, TypeError):
                        pass
    return values


def recover():
    programmes = {}

    def add(name, genes, rationale, provenance, outcomes, family, *,
            method=MEAN_Z, historical_name=None, weights=None):
        assert name not in programmes
        assert len(genes) == len(set(genes)), name
        programmes[name] = Programme(
            genes, rationale, provenance, method, outcomes, family,
            historical_name or name, weights or {},
        )

    v1 = {k: v for k, v in json.loads((ROOT / "scripts/gene_sets.json").read_text()).items()
          if not k.startswith("_")}
    historical = pd.read_csv(RESULTS / "interaction_models_all.csv", usecols=["score"])
    assert set(v1) <= set(historical["score"])
    rationale = {
        "INFLAMMATION": "Broad mucosal inflammation and epithelial injury or antimicrobial response",
        "EPITHELIAL_DIFFERENTIATION": "Differentiated epithelial transport and metabolism",
        "TNF_RESPONSE": "TNF and NF-kB response",
        "IL23_TH17": "IL-23 and type 17 immune signalling",
        "TH1_IL12": "IL-12 and type 1 signalling",
        "OSM_AXIS": "OSM ligand, OSMR receptor and related cytokine or stromal transcripts",
        "TREM1": "Single-gene myeloid activation comparator",
        "NEUTROPHIL": "Neutrophil marker programme",
        "IL1_AXIS": "IL-1 ligands, receptors and antagonist",
        "INTEGRIN_TRAFFICKING": "Leukocyte trafficking and adhesion",
        "PLASMA_CELL": "Plasma-cell differentiation and secretory identity",
        "IFN_TYPE1": "Type I interferon-stimulated transcripts",
        "JAK_STAT": "Broad project JAK/STAT signalling and feedback",
        "STROMAL_ECM": "Stromal extracellular matrix and remodelling",
        "TH2_EOSINOPHIL": "Type 2 immunity and eosinophil-associated transcripts",
    }
    mechanism = "scripts/gene_sets.json; scripts/02_scores.py"
    uncertainty = "Uncertain. Local list is labelled literature-informed and fixed before outcome analysis; selection history and gene-level citations unavailable."
    for name, why in rationale.items():
        source = mechanism
        if name == "TREM1":
            source += "; Gaujoux 2019 / Andrade 2026 response-marker context recorded in scripts/26_signature_benchmark.py"
        add(name, v1[name], why, source, uncertainty, "v1 mechanism")
    add("INFL_NOFIB", [g for g in v1["INFLAMMATION"] if g not in {"MMP1", "MMP3", "CHI3L1"}],
        "Broad molecular inflammation with three fibroblast-associated genes removed",
        "scripts/26_signature_benchmark.py; adopted in Steps 3–5D",
        "Three exclusions were based on fibroblast overlap. Parent v1 selection history is incomplete.",
        "Inflammation reference")

    membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
    markers = json.loads((DATA / "reference/sc_ref_markers.json").read_text())
    for row in pd.read_csv(STEP2B / "literature_signature_inventory.csv").itertuples():
        genes = membership.loc[membership.signature.eq(row.signature)].sort_values("rank").gene.tolist()
        add(row.signature, genes, row.biological_rationale_and_construction,
            f"{row.publication_or_origin}; {row.source_location}",
            row.treatment_response_used_for_selection, "Step 2B",
            method=row.original_scoring_method,
            historical_name={"S1": "INFLAMMATORY_FIBROBLAST / S1_v1_IAF",
                             "S2": "S2_atlas_top25", "S3": "S3_core32",
                             "Li-5": "LIW5 / Li W-5"}.get(row.signature))
    assert programmes["S1"].genes == v1["INFLAMMATORY_FIBROBLAST"]
    assert programmes["S2"].genes == markers["Inflammatory fibroblast"][:25]
    assert programmes["Fibroblast_identity_25"].genes == markers["Fibroblast"][:25]

    atlas_columns = {}
    for cell, genes in markers.items():
        column = "cell_" + cell.replace("/", "_").replace(" ", "_")
        name = {"Fibroblast": "Fibroblast_identity_25", "Inflammatory fibroblast": "S2",
                "Inflammatory monocyte/macrophage": "INFLAMMATORY_MONOCYTE_MACROPHAGE"}.get(cell, column)
        atlas_columns[cell] = (name, column)
        if name in programmes:
            continue
        add(name, genes[:25], f"GSE214695 marker proxy for {cell}",
            f"data/reference/sc_ref_markers.json [{cell}]; scripts/07_cells.py; scripts/28_standard_models.py for fixed monocyte list",
            "No. External atlas cell-group expression ranking.",
            "Atlas cell type", method="Mean gene z over the first 25 measured atlas markers in script 07. Script 28 fixed the first 25 for monocyte/macrophage.",
            historical_name=f"{name} / {column}" if name != column else column)

    benchmark = "scripts/26_signature_benchmark.py"
    add("OSM", ["OSM"], "Oncostatin M ligand transcript",
        f"{benchmark}; West et al. 2017 context in historical literature inventory",
        "Single-gene candidate motivated by previous response literature.", "Benchmark")
    add("OSMR", ["OSMR"], "Oncostatin M receptor transcript",
        "scripts/jak/agentA_04_round3.py; scripts/jak/agentB_common.py; local West/Verstockt literature record",
        "Single-gene mechanistic candidate and previously studied response marker.", "Benchmark")
    add("IL13RA2", ["IL13RA2"], "Fibroblast-associated receptor and historical nonresponse marker",
        f"{benchmark}; local Yau / Verstockt provenance",
        "Single-gene candidate motivated by previous response literature.", "Benchmark")
    add("ETRO_CTRL", ["ITGAE", "GZMA"], "Etrolizumab biomarker comparator",
        f"{benchmark}; Tew et al. 2016 as cited there",
        "Treatment-response evidence motivated the pair. Project mean-z score is an adaptation.", "Benchmark",
        method="Historical project mean-z pair. No published two-gene equal-weight score documented.")
    top3 = pd.read_csv(RESULTS / "signature_benchmark_v1/top3_vs_S1.csv",
                       usecols=["selected_in", "top3"]).drop_duplicates()
    for cohort, genes in top3.itertuples(index=False, name=None):
        name = "TOP3_UNIFI" if cohort == "UNIFI ustekinumab arm" else "TOP3_antiTNF_drug_only"
        add(name, genes.split(","), "Historical three-gene fibroblast-class competitor",
            f"{benchmark}; results/signature_benchmark_v1/top3_vs_S1.csv ({cohort})",
            f"Yes. Selected using treatment outcomes in {cohort}.", "Exploratory outcome-built")

    hallmark = {}
    for line in (OUT / "historical_hallmark_source.gmt").read_text().splitlines():
        name, _, *genes = line.split("\t")
        hallmark[name.removeprefix("HALLMARK_").removesuffix("_RESPONSE")] = genes
    il6 = hallmark["IL6_JAK_STAT3_SIGNALING"]
    ifna = hallmark["INTERFERON_ALPHA"]
    ifng = hallmark["INTERFERON_GAMMA"]
    ifn = set(ifng) | set(ifna)
    iaf = set().union(*(programmes[name].genes for name in ("S1", "S2", "S3")))

    a_path = "scripts/jak/agentA_common.py"
    a = literal_assignments(a_path)
    a_sets = {k: a[k] for k in ("GP130_LIG", "GP130_REC", "STAT3_TGT", "STAT1_CUR", "STAT4_TH1")}
    a_sets["STAT3_CUR"] = a_sets["GP130_LIG"] + a_sets["GP130_REC"] + a_sets["STAT3_TGT"]
    for name, target, exclude in (
        ("H_STAT3_noIFN", il6, ifn | iaf | set(a_sets["STAT1_CUR"])),
        ("H_IFNG_noSTAT3", ifng, iaf | set(a_sets["STAT3_CUR"]) | set(il6)),
        ("H_IFNA_noSTAT3", ifna, iaf | set(a_sets["STAT3_CUR"]) | set(il6)),
        ("H_STAT5", hallmark["IL2_STAT5_SIGNALING"],
         iaf | set(a_sets["STAT3_CUR"]) | set(a_sets["STAT1_CUR"]) | set(il6) | ifn),
    ):
        a_sets[name] = [g for g in target if g not in exclude]
    a_sets["FIB_BULK"] = [g for g in markers["Fibroblast"] if g not in iaf][:25]
    a_sets["GP130_LIG_noIL6"] = [g for g in a_sets["GP130_LIG"] if g != "IL6"]
    a_sets["SWITCH"] = literal_assignments("scripts/jak/agentA_05_round4.py")["SW"]
    logged_subsets = (RESULTS / "jak_stat_v1/agentA/r3_log.txt").read_text().splitlines()[0]
    subsets = ast.literal_eval(logged_subsets.removeprefix("Subsets: "))
    for name, (count, genes) in subsets.items():
        assert count == len(genes)
        a_sets[name] = genes

    b_path = "scripts/jak/agentB_common.py"
    overlap = set(il6) & ifn
    b_raw = {**literal_assignments(b_path)["_raw"],
             "H_IL6_JAK_STAT3": [g for g in il6 if g not in overlap],
             "H_IFNG": [g for g in ifng if g not in overlap],
             "H_IFNA": [g for g in ifna if g not in overlap],
             "H_TNFA_NFKB": hallmark["TNFA_SIGNALING_VIA_NFKB"]}
    b_sets = {k: [g for g in genes if g not in iaf] for k, genes in b_raw.items()}

    c_path = "scripts/jak/agentC_02_analysis.py"
    c = literal_assignments(c_path)
    lr = re.compile(r"^(IL\d|CSF|CXCL|CXCR|CCL|CCR|TNF|IFN|OSM|LIF|CNTF|CRLF|EBI3|TLR|CD\d|LTB|TGFB|ACVR|PDGF|FAS)")
    iaf_all = set(markers["Inflammatory fibroblast"]) | iaf
    stat3h = [g for g in il6 if not lr.match(g)]
    stat1h = [g for g in ifng if g in ifna and not lr.match(g)]
    stat3 = set(c["STAT3_CORE"]) | set(stat3h)

    def clean(genes, exclude=()):
        return [g for g in dict.fromkeys(genes) if g not in iaf_all and g not in exclude]

    c_sets = {
        "GP130_R": c["GP130_R"],
        "STAT3_CORE": clean(c["STAT3_CORE"]),
        "STAT3_HALL": clean(stat3h),
        "STAT1_CORE": clean(c["STAT1_CORE"], stat3),
        "STAT1_HALL": clean(stat1h, stat3),
        "STAT56": clean(c["STAT56"], stat3),
        "TNF_NFKB": clean([g for g in v1["TNF_RESPONSE"] if g != "TNF"],
                          stat3 | set(c["STAT1_CORE"]) | set(stat1h)),
        "STRESS_IEG": c["STRESS"],
    }
    saved_c = json.loads((RESULTS / "jak_stat_v1/agentC/gene_sets_agentC.json").read_text())
    for name, saved_genes in saved_c.items():
        assert [g for g in c_sets[name] if g in saved_genes] == saved_genes, name
    c_followup = "scripts/jak/agentC_04_taurus.py"
    c_sets["EPI_IL22_RESP"] = literal_assignments(c_followup)["EPI_IL22"]
    c_sets["INF_NS"] = [g for g in programmes["INFL_NOFIB"].genes
                        if g not in {"REG1A", "REG1B", "REG4", "LCN2", "DMBT1", "DUOX2", "DUOXA2", "SAA1"}]
    labels = {
        "GP130_LIG": "IL-6 family ligands", "GP130_LIGANDS": "IL-6 family ligands",
        "GP130_LIG_noIL6": "IL-6 family ligand sensitivity score with IL6 excluded",
        "GP130_REC": "IL-6 family receptors", "GP130_RECEPTORS": "IL-6 family receptors",
        "GP130_R": "IL-6 family receptors", "STAT3_TGT": "Curated STAT3 targets",
        "STAT3_TARGETS": "Expanded STAT3 targets", "STAT3_CORE": "Curated STAT3 activity",
        "STAT3_CUR": "Composite IL-6 family ligands, receptors and STAT3 targets",
        "H_STAT3_noIFN": "Hallmark IL6/JAK/STAT3 with IFN and IAF overlaps removed",
        "H_IL6_JAK_STAT3": "Hallmark IL6/JAK/STAT3 with shared IFN and IAF genes removed",
        "H_STAT5": "Hallmark IL2/STAT5 with STAT3, IFN and IAF overlaps removed",
        "STAT1_CUR": "Curated STAT1 and IFN-gamma programme",
        "STAT1_IFNG": "Expanded STAT1 and IFN-gamma programme",
        "STAT1_CORE": "Curated STAT1 targets with IAF and STAT3 exclusions",
        "STAT1_HALL": "Filtered Hallmark IFN-alpha and IFN-gamma intersection",
        "STAT3_HALL": "Hallmark IL6/JAK/STAT3 filtered for ligand/receptor and IAF genes",
        "STAT4_TH1": "Compact IL-12/STAT4/type 1 programme",
        "STAT56": "Compact STAT5/6 programme",
        "H_IFNG_noSTAT3": "Hallmark IFN-gamma with STAT3 and IAF overlaps removed",
        "H_IFNA_noSTAT3": "Hallmark IFN-alpha with STAT3 and IAF overlaps removed",
        "H_IFNG": "Hallmark IFN-gamma with shared IL6/JAK/STAT3 and IAF genes removed",
        "H_IFNA": "Hallmark IFN-alpha with shared IL6/JAK/STAT3 and IAF genes removed",
        "H_TNFA_NFKB": "Hallmark TNF signalling via NF-kB with IAF genes removed",
        "ISG_TYPE1": "Expanded type I interferon-stimulated programme",
        "NFKB_IL1": "IL-1/TNF and NF-kB-responsive transcripts",
        "TNF_NFKB": "Filtered v1 TNF response with ligand, IAF and STAT overlaps removed",
        "AP1_MAPK": "Early AP-1/MAPK response", "STRESS_IEG": "Stress and immediate early genes",
        "FIB_BULK": "Generic atlas fibroblast markers excluding the S1/S2/S3 union",
        "SWITCH": "Signed OSMR–IL11RA receptor contrast",
        "EPI_IL22_RESP": "Oxford epithelial IL-22 response sensitivity programme",
        "INF_NS": "Oxford inflammation covariate with IAF and epithelial STAT3-associated genes removed",
    }
    aliases = {"GP130_RECEPTORS": "GP130_REC", "GP130_R": "GP130_REC", "GP130_LIGANDS": "GP130_LIG"}
    for sets, path in ((a_sets, a_path), (b_sets, b_path), (c_sets, c_path)):
        for name, genes in sets.items():
            why = labels.get(name, "Atlas-expression partition of the historical IFN-gamma or STAT3 Hallmark programme")
            source = path
            if name in {"SWITCH", "GP130_LIG_noIL6"}:
                source = "scripts/jak/agentA_05_round4.py" if name == "SWITCH" else "scripts/jak/agentA_03_round2.py"
            if name in subsets:
                source = "scripts/jak/agentA_04_round3.py; results/jak_stat_v1/agentA/r3_log.txt"
            if name in {"EPI_IL22_RESP", "INF_NS"}:
                source = c_followup
            if name in aliases and programmes[aliases[name]].genes == genes:
                original = programmes[aliases[name]]
                original.historical_name += f" / {name}"
                original.provenance += f"; {source} ({name})"
                if name == "GP130_R":
                    original.original_method += "; Oxford adaptation used compartment-specific pseudobulk"
                continue
            method = MEAN_Z if path != c_path else "Mean gene z against compartment-specific pretreatment Oxford pseudobulk"
            weights = {"IL11RA": -1} if name == "SWITCH" else None
            if weights:
                method = "(z(OSMR) − z(IL11RA)) / 2"
            construction = "No response-label selection documented for original pathway membership."
            if name in {"SWITCH", "GP130_LIG_noIL6"}:
                construction = "Follow-up definition motivated by prior exploratory analyses. Outcome independence is not established."
            add(name, genes, why, source, construction, "JAK/STAT follow-up", method=method, weights=weights)
    programmes["TH2_EOSINOPHIL"].historical_name += " / STAT6_TH2"
    for name, context in {
        "Telesco_golimumab_signature": "Telesco et al. golimumab response",
        "Chen_NMF_endotypes": "Chen et al. transcriptional NMF endotypes",
        "Argmann_bMIS": "Argmann et al. molecular inflammation score",
        "Pavlidis_IL22": "Pavlidis et al. IL-22-associated programme",
    }.items():
        add(name, [], context, f"{benchmark}, historical unavailable-list record",
            "Construction and outcome contribution not verified from available local definitions.",
            "Unavailable from local records", method="Not recovered")
    assert len(programmes["INFL_NOFIB"].genes) == 17
    return programmes, markers, atlas_columns


def calculate_scores(programmes, markers, atlas_columns):
    coverage, comparisons = [], []
    scores, used = {}, {}
    old_cov = pd.read_csv(RESULTS / "gene_set_coverage.csv", keep_default_na=False)
    historical_columns = {"", "trial", "arm", *old_cov["set"]}
    historical = pd.read_csv(DATA / "scores.csv", index_col=0,
                             usecols=lambda name: name == "Unnamed: 0" or name in historical_columns)
    marker_columns = {column for _, column in atlas_columns.values()}
    cell_refs = {top: pd.read_csv(DATA / name, index_col=0,
                                 usecols=lambda name: name == "Unnamed: 0" or name in marker_columns)
                 for top, name in
                 ((25, "cell_scores.csv"), (10, "cell_scores_top10.csv"))}
    ext = pd.read_csv(STEP2B / "extended_score_correlations.csv")
    severity = pd.read_csv(OUT.parent / "phase1_step3/nonoverlap_severity_correlations.csv",
                           usecols=["cohort", "signature", "target_score", "full_score_rho", "n"])
    targets = {"INFL_NOFIB_17": "INFL_NOFIB", "INFLAMMATION_20": "INFLAMMATION",
               "EPITHELIAL_DIFFERENTIATION_10": "EPITHELIAL_DIFFERENTIATION"}
    jak = pd.read_csv(RESULTS / "jak_stat_v1/agentA/r1_H1_partial_correlations.csv",
                      usecols=["cohort", "iaf", "pathway", "n", "n_genes", "r_raw"])

    for cohort, (accession, platform, drug_n, placebo_n) in TRIALS.items():
        meta = pd.read_csv(DATA / f"{cohort}_samples.csv", index_col=0, usecols=[0, 1, 3])
        meta = meta.loc[meta.arm.isin(["drug", "placebo"])]
        ids = meta.index
        assert ids.is_unique and meta.trial.eq(cohort).all()
        assert meta.arm.value_counts().to_dict() == {"drug": drug_n, "placebo": placebo_n}
        assert set(ids) == set(historical.index[historical.trial.eq(cohort) &
                                                   historical.arm.isin(["drug", "placebo"])])
        expression = pd.read_csv(DATA / f"{cohort}_expr.csv.gz", index_col=0).loc[:, ids]
        assert expression.index.is_unique and expression.columns.equals(ids)
        assert np.isfinite(expression.to_numpy()).all()
        mean, sd = expression.mean(axis=1), expression.std(axis=1, ddof=1)
        z = expression.sub(mean, axis=0).div(sd.replace(0, np.nan), axis=0)
        z_valid = z.loc[sd.gt(0)]
        np.testing.assert_allclose(z_valid.mean(axis=1), 0, atol=TOL)
        np.testing.assert_allclose(z_valid.std(axis=1, ddof=1), 1, atol=TOL)
        panel, used[cohort] = {}, {}

        def compare(name, source, column, actual, expected, genes, metric, status="matched"):
            delta = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
            if status == "matched":
                assert np.isfinite(delta) and delta <= TOL, (cohort, name, source, column, delta)
            comparisons.append({
                "cohort": cohort, "signature": name, "reference": source, "reference_feature": column,
                "metric": metric, "status": status, "n_samples": len(ids),
                "max_abs_difference": delta, "comparison_genes": ";".join(genes),
            })

        for name, programme in programmes.items():
            genes = programme.genes
            if not genes:
                continue
            mapped = [g for g in genes if g in expression.index]
            active = [g for g in mapped if g in z_valid.index]
            assert active and (not programme.weights or active == genes), (cohort, name)
            used[cohort][name] = active
            weights = [programme.weights.get(g, 1) for g in active]
            raw = z_valid.loc[active].mul(weights, axis=0).mean(axis=0)
            std = (raw - raw.mean()) / raw.std(ddof=1)
            assert np.isfinite(std).all(), (cohort, name)
            np.testing.assert_allclose([std.mean(), std.std(ddof=1)], [0, 1], atol=TOL)
            panel[name] = std
            missing = [g for g in genes if g not in mapped]
            coverage.append({
                "cohort": cohort, "accession": accession, "platform": platform,
                "signature": name, "n_defined": len(genes), "n_mapped": len(mapped),
                "n_scored": len(active), "coverage_fraction": len(mapped) / len(genes),
                "missing_genes": ";".join(missing),
                "zero_variance_genes": ";".join(g for g in mapped if g not in active),
                "scored_genes": ";".join(active),
            })
            legacy = "INFLAMMATORY_FIBROBLAST" if name == "S1" else name
            if legacy in historical.columns:
                reference = old_cov.loc[old_cov.trial.eq(cohort) & old_cov["set"].eq(legacy)].iloc[0]
                assert reference.n_found == len(mapped) and set(filter(None, reference.missing.split(","))) == set(missing)
                compare(name, "data/scores.csv", legacy, raw, historical.loc[ids, legacy], active, "raw mean-z")

        scores[cohort] = pd.DataFrame(panel, index=ids)
        for cell, (name, column) in atlas_columns.items():
            for top, ref in cell_refs.items():
                genes = [g for g in markers[cell] if g in z.index][:top]
                legacy = z.loc[genes].mean()
                suffix = "" if top == 25 else "_top10"
                source = f"data/cell_scores{suffix}.csv"
                compare(name, source, column, legacy, ref.loc[ids, column], genes, "historical raw mean-z")
                if top == 25 and programmes[name].genes[:25] != genes:
                    fixed = z.loc[used[cohort][name]].mean()
                    compare(name, source, column, fixed, ref.loc[ids, column],
                            used[cohort][name], "raw mean-z", "different fixed vs measured-first membership")

        corr = scores[cohort].corr(method="spearman")
        for r in ext.loc[ext.cohort.eq(cohort)].itertuples():
            assert r.n_complete_scores == len(ids)
            compare(r.signature_1, "phase1_step2b/extended_score_correlations.csv", r.signature_2,
                    corr.loc[r.signature_1, r.signature_2], r.spearman_rho, [], "Spearman rho")
        for r in severity.loc[severity.cohort.eq(cohort)].itertuples():
            assert r.target_score in targets
            compare(r.signature, "phase1_step3/nonoverlap_severity_correlations.csv", r.target_score,
                    corr.loc[r.signature, targets[r.target_score]], r.full_score_rho, [], "Full-score Spearman rho")
        legacy_s2_genes = [g for g in markers["Inflammatory fibroblast"] if g in z.index][:25]
        legacy_s2 = z.loc[legacy_s2_genes].mean()
        for r in jak.loc[jak.cohort.eq(cohort)].itertuples():
            name = "TH2_EOSINOPHIL" if r.pathway == "STAT6_TH2" else r.pathway
            assert r.n == len(ids) and r.n_genes == len(used[cohort][name])
            iaf_score = legacy_s2 if r.iaf == "S2" else scores[cohort][r.iaf]
            compare(r.iaf, "results/jak_stat_v1/agentA/r1_H1_partial_correlations.csv", r.pathway,
                    iaf_score.corr(scores[cohort][name]), r.r_raw,
                    legacy_s2_genes if r.iaf == "S2" else [],
                    "historical unadjusted Pearson r")
        print(f"{cohort}: {len(ids)} baseline randomized UC biopsies ({drug_n} drug, {placebo_n} placebo)")
    return scores, used, pd.DataFrame(coverage), pd.DataFrame(comparisons)


def correlation_matrices(scores):
    names = scores["UNIFI"].columns
    matrices = {cohort: frame.corr(method="spearman") for cohort, frame in scores.items()}
    for matrix in matrices.values():
        np.testing.assert_allclose(matrix, matrix.T, atol=TOL)
        np.testing.assert_allclose(np.diag(matrix), 1, atol=TOL)
        assert np.isfinite(matrix.to_numpy()).all()
    distance = np.clip(1 - matrices["UNIFI"].to_numpy(), 0, 2)
    np.fill_diagonal(distance, 0)
    tree = linkage(squareform(distance), method="average", optimal_ordering=True)
    order = names[leaves_list(tree)].tolist()
    rows = []
    for cohort, matrix in matrices.items():
        for i, j in product(range(len(order)), repeat=2):
            left, right = order[i], order[j]
            rows.append((cohort, left, right, i + 1, j + 1, len(scores[cohort]), matrix.loc[left, right]))
    return tree, order, pd.DataFrame(rows, columns=[
        "cohort", "signature_1", "signature_2", "unifi_order_1", "unifi_order_2",
        "n_samples", "spearman_rho",
    ])


def render_panels(tree, order, correlations):
    """Read the same ordered numerical data delivered alongside the figures."""
    targets = {"S2", "S1", "Li-5", "Fibroblast_identity_25", "INFL_NOFIB"}
    names = correlations.loc[correlations.cohort.eq("UNIFI"), "signature_1"].drop_duplicates().tolist()
    color_map = LinearSegmentedColormap.from_list("manuscript", ["#2a78d6", "#ffffff", "#eb6834"])
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none",
                         "pdf.fonttype": 42, "axes.linewidth": 0.6})
    n = len(order)
    side = max(11, n * 0.205 + 4)
    for cohort in [*TRIALS, "combined"]:
        selected = list(TRIALS) if cohort == "combined" else [cohort]
        panel_size = side - 4
        width = 3.1 + (panel_size + 0.45) * len(selected) + 0.9
        height = side
        fig = plt.figure(figsize=(width, height))

        for index, name in enumerate(selected):
            x = 3.1 + index * (panel_size + 0.45)
            ax = fig.add_axes([x / width, 3.05 / height, panel_size / width, panel_size / height])
            frame = correlations.loc[correlations.cohort.eq(name)]
            matrix = frame.pivot(index="signature_1", columns="signature_2", values="spearman_rho").loc[order, order]
            image = ax.pcolormesh(matrix, cmap=color_map, vmin=-1, vmax=1, shading="flat",
                                  antialiased=False, rasterized=False)
            ax.invert_yaxis()
            ax.set_xticks(np.arange(n) + 0.5, order, rotation=90, fontsize=6)
            if index == 0:
                ax.set_yticks(np.arange(n) + 0.5, order, fontsize=6)
            else:
                ax.set_yticks([])
            ax.tick_params(length=0, pad=2)
            for label in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
                if label.get_text() in targets:
                    label.set_fontweight("bold")
            da = fig.add_axes([x / width, (3.09 + panel_size) / height, panel_size / width, 0.46 / height])
            da.set_title(f"{name}  (n = {frame.n_samples.iloc[0]})", loc="left", fontsize=10)
            dendrogram(tree, ax=da, no_labels=True, color_threshold=0, above_threshold_color="#52514e")
            for line in da.collections:
                line.set_linewidth(0.6)
            da.set_axis_off()

        bar = fig.add_axes([(width - 0.85) / width, 4 / height, 0.11 / width, 1.7 / height])
        cb = fig.colorbar(image, cax=bar, ticks=[-1, -0.5, 0, 0.5, 1])
        cb.solids.set_rasterized(False)
        cb.ax.tick_params(labelsize=7, length=2, width=0.6)
        cb.set_label("Spearman ρ", fontsize=8)
        fig.text(3.1 / width, 0.20 / height, "Average-linkage order from UNIFI (distance = 1 − ρ).", fontsize=7)
        filename = "Figure_molecular_concordance" if cohort == "combined" else f"molecular_signature_concordance_{cohort.lower()}"
        for extension in ("svg", "pdf"):
            fig.savefig(OUT / f"{filename}.{extension}")
        plt.close(fig)
        svg = ET.parse(OUT / f"{filename}.svg")
        assert not svg.findall(".//{http://www.w3.org/2000/svg}image")
        labels = {node.text for node in svg.findall(".//{http://www.w3.org/2000/svg}text")}
        assert set(names) <= labels


def main():
    programmes, markers, atlas_columns = recover()
    scores, used, coverage, comparisons = calculate_scores(programmes, markers, atlas_columns)
    tree, order, correlations = correlation_matrices(scores)
    memberships, inventory, overlap = [], [], []
    references = ["S2", "S1", "Li-5", "Fibroblast_identity_25", "INFL_NOFIB"]
    for name, programme in programmes.items():
        genes = programme.genes
        inventory.append({
            "signature": name, "historical_exact_name_or_alias": programme.historical_name,
            "status": "Scored" if genes else "Exact gene list unavailable",
            "family": programme.family, "n_genes": len(genes) or None, "gene_membership": ";".join(genes),
            "biological_rationale": programme.rationale, "provenance": programme.provenance,
            "original_scoring_method": programme.original_method,
            "outcome_contribution_to_construction": programme.outcome_contribution,
            "step6a_scoring_method": ("Signed contrast, then standardized" if programme.weights else
                                      f"{MEAN_Z}, then standardized") if genes else "",
            **{f"{cohort}_mapped_of_defined": (
                f"{coverage.loc[coverage.cohort.eq(cohort) & coverage.signature.eq(name), 'n_mapped'].iloc[0]}/{len(genes)}"
                if genes else "") for cohort in TRIALS},
        })
        memberships.extend((name, i, gene, programme.weights.get(gene, 1), programme.provenance)
                           for i, gene in enumerate(genes, 1))
        if not genes:
            continue
        for comparator in references:
            for cohort, sets in [("defined", {name: genes, comparator: programmes[comparator].genes}),
                                 *used.items()]:
                left, right = set(sets[name]), set(sets[comparator])
                shared = sorted(left & right)
                overlap.append((cohort, name, comparator, len(left), len(right), len(shared),
                                len(shared) / len(left | right), ";".join(shared)))
    tables = {
        "molecular_signature_inventory": pd.DataFrame(inventory),
        "verified_gene_membership": pd.DataFrame(memberships, columns=["signature", "rank", "gene", "weight_sign", "provenance"]),
        "platform_coverage": coverage,
        "signature_gene_overlap": pd.DataFrame(overlap, columns=[
            "cohort_or_definition", "signature", "reference_signature", "n_genes", "n_reference_genes",
            "n_shared", "jaccard", "shared_genes"]),
        "signature_correlations": correlations,
        "signature_score_concordance": comparisons,
    }
    for name, table in tables.items():
        table.to_csv(OUT / f"{name}.csv", index=False)
    render_panels(tree, order, pd.read_csv(OUT / "signature_correlations.csv"))
    passed = comparisons.loc[comparisons.status.eq("matched")]
    print(f"{len(order)} scored programmes. {len(passed)} matching historical checks, "
          f"largest absolute difference {passed.max_abs_difference.max():.3g}.")
    print(f"{len(comparisons) - len(passed)} fixed versus measured-first marker comparisons documented separately.")
    print("Assertions passed for score normalization, historical concordance and SVG vector/text structure.")


if __name__ == "__main__":
    main()
