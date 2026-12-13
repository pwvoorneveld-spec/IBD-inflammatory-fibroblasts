"""Reusable automated validation test suite for Steps 1-5D critical calculations.

Run from repository root or project1a:
    pytest project1a/manuscript_restructure/technical_audit/test_audit_suite.py -v

Read-only with respect to all upstream raw/, data/, scripts/, and manuscript_restructure/phase* files.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import special, stats

from run_technical_audit import (
    ARIJS5,
    INFL17,
    INFL20,
    LI5,
    MR,
    ROOT,
    Z95,
    bh_manual,
    compute_scores_independent,
    independent_logit_irls,
    read_geo_series_metadata,
)


@pytest.fixture(scope="module")
def signature_genes() -> dict[str, list[str]]:
    df = pd.read_csv(MR / "phase1_step2b/verified_signature_gene_lists.csv")
    return {
        name: list(dict.fromkeys(grp["gene"].astype(str)))
        for name, grp in df.groupby("signature", sort=False)
    }


@pytest.fixture(scope="module")
def cohorts(signature_genes: dict[str, list[str]]) -> dict[str, pd.DataFrame]:
    return {
        trial: compute_scores_independent(trial, signature_genes)[0]
        for trial in ("UNIFI", "PURSUIT", "ACT1")
    }


def test_data_integrity_alignment_and_independence() -> None:
    gsms: dict[str, set[str]] = {}
    patients: dict[str, set[str]] = {}
    expected_counts = {
        "UNIFI": {"drug": 364, "placebo": 186, "out_obs": 542, "events": 83},
        "PURSUIT": {"drug": 59, "placebo": 28, "out_obs": 87, "events": 43},
        "ACT1": {"drug": 31, "placebo": 13, "out_obs": 44, "events": 29},
    }
    for trial, exp in expected_counts.items():
        sm = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
        with gzip.open(ROOT / f"data/{trial}_expr.csv.gz", "rt") as handle:
            expr_cols = handle.readline().rstrip("\n").split(",")[1:]
        assert list(sm.index) == expr_cols
        rand = sm[sm["arm"].isin(["drug", "placebo"])]
        assert rand["patient"].nunique() == len(rand)
        assert int((rand["arm"] == "drug").sum()) == exp["drug"]
        assert int((rand["arm"] == "placebo").sum()) == exp["placebo"]
        assert int(rand["outcome"].notna().sum()) == exp["out_obs"]
        assert int(rand["outcome"].sum()) == exp["events"]
        gsms[trial] = set(sm.index)
        patients[trial] = set(sm["patient"].astype(str))

    assert len(gsms["UNIFI"] & gsms["PURSUIT"]) == 0
    assert len(gsms["UNIFI"] & gsms["ACT1"]) == 0
    assert len(gsms["PURSUIT"] & gsms["ACT1"]) == 0
    assert len(patients["UNIFI"] & patients["PURSUIT"]) == 0
    assert len(patients["UNIFI"] & patients["ACT1"]) == 0
    assert len(patients["PURSUIT"] & patients["ACT1"]) == 0


def test_raw_geo_reconciliation_all_three_trials() -> None:
    unifi_raw = read_geo_series_metadata(ROOT / "raw/GSE206285_series_matrix.txt.gz")
    unifi_sm = pd.read_csv(ROOT / "data/UNIFI_samples.csv", index_col=0)
    u_rand = unifi_sm[unifi_sm["arm"].isin(["drug", "placebo"])]
    assert (
        u_rand["outcome"].map({1: "Y", 0: "N"}).fillna("NA").to_numpy()
        == unifi_raw.loc[u_rand.index, "mucosal healing at week 8"].fillna("NA").to_numpy()
    ).all()
    assert (
        u_rand["outcome2"].map({1: "Y", 0: "N"}).fillna("NA").to_numpy()
        == unifi_raw.loc[u_rand.index, "clinical remission at week 8"].fillna("NA").to_numpy()
    ).all()

    pursuit_raw = read_geo_series_metadata(ROOT / "raw/GSE92415_series_matrix.txt.gz")
    pursuit_sm = pd.read_csv(ROOT / "data/PURSUIT_samples.csv", index_col=0)
    p_rand = pursuit_sm[pursuit_sm["arm"].isin(["drug", "placebo"])]
    assert (pursuit_raw.loc[p_rand.index, "visit"] == "Week 0").all()
    assert (
        p_rand["outcome"].map({1: "Yes", 0: "No"}).fillna("NA").to_numpy()
        == pursuit_raw.loc[p_rand.index, "wk6response"].fillna("NA").to_numpy()
    ).all()

    act1_raw = read_geo_series_metadata(ROOT / "raw/GSE23597_series_matrix.txt.gz")
    act1_sm = pd.read_csv(ROOT / "data/ACT1_samples.csv", index_col=0)
    a_rand = act1_sm[act1_sm["arm"].isin(["drug", "placebo"])]
    assert (act1_raw.loc[a_rand.index, "time"] == "W0").all()
    assert (
        a_rand["outcome"].map({1: "Yes", 0: "No"}).fillna("NA").to_numpy()
        == act1_raw.loc[a_rand.index, "wk8 response"].fillna("NA").to_numpy()
    ).all()


def test_signature_definitions_and_platform_coverage(
    signature_genes: dict[str, list[str]],
) -> None:
    gene_sets = json.loads((ROOT / "scripts/gene_sets.json").read_text())
    sc_markers = json.loads((ROOT / "data/reference/sc_ref_markers.json").read_text())
    iaf_core = json.loads((ROOT / "data/reference/iaf_core_markers.json").read_text())

    assert signature_genes["S1"] == gene_sets["INFLAMMATORY_FIBROBLAST"]
    assert signature_genes["S2"] == sc_markers["Inflammatory fibroblast"][:25]
    assert signature_genes["S3"] == iaf_core
    assert signature_genes["Li-5"] == LI5
    assert signature_genes["Arijs-5"] == ARIJS5
    assert gene_sets["INFLAMMATION"] == INFL20
    assert set(signature_genes["S1"]).isdisjoint(INFL17)
    assert set(signature_genes["S2"]).isdisjoint(INFL17)
    assert set(signature_genes["Li-5"]).isdisjoint(INFL17)

    for trial in ("UNIFI", "PURSUIT", "ACT1"):
        rand, ex_r, _ = compute_scores_independent(trial, signature_genes)
        assert sum(g in ex_r.index for g in signature_genes["S2"]) == 24
        assert "AC093772.1" not in ex_r.index
        assert sum(g in ex_r.index for g in INFL17) == 16
        assert "SAA1" not in ex_r.index
        assert abs(float(rand["S2"].mean())) < 1e-12
        assert abs(float(rand["S2"].std(ddof=1)) - 1.0) < 1e-12


def test_step3_severity_correlations_and_bh(cohorts: dict[str, pd.DataFrame]) -> None:
    s3 = pd.read_csv(MR / "phase1_step3/signature_severity_correlations.csv")
    for trial in ("UNIFI", "PURSUIT", "ACT1"):
        d = cohorts[trial]
        for sig in ("S2", "S1", "Li-5"):
            pair = pd.concat([d[f"{sig}_raw_mean_z"], d["INFL17"]], axis=1).dropna()
            rho, pv = stats.spearmanr(pair.iloc[:, 0], pair.iloc[:, 1])
            se_z = np.sqrt((1 + rho**2 / 2) / (len(pair) - 3))
            ci_l = float(np.tanh(np.arctanh(rho) - Z95 * se_z))
            ci_h = float(np.tanh(np.arctanh(rho) + Z95 * se_z))
            ref = s3[
                (s3["cohort"] == trial)
                & (s3["signature"] == sig)
                & (s3["severity_measure"] == "Molecular_inflammation_17")
            ].iloc[0]
            assert abs(rho - float(ref["rho"])) < 1e-12
            assert abs(ci_l - float(ref["ci_low"])) < 1e-12
            assert abs(ci_h - float(ref["ci_high"])) < 1e-12
            assert abs(pv - float(ref["p_value"])) < 1e-12

    for _, idx in s3.groupby(["cohort", "test_family"]).groups.items():
        sub = s3.loc[idx]
        valid = sub["p_value"].notna()
        if valid.any():
            q_ind = bh_manual(sub.loc[valid, "p_value"].to_numpy())
            assert np.allclose(q_ind, sub.loc[valid, "fdr_bh"].to_numpy(), atol=1e-12)


@pytest.mark.parametrize("sig", ["S2", "S1", "Li-5"])
def test_step4_and_step5a_independent_irls(
    cohorts: dict[str, pd.DataFrame], sig: str
) -> None:
    s4 = pd.read_csv(MR / "phase2_step4/unadjusted_arm_associations.csv")
    s5a = pd.read_csv(MR / "phase2_step5a/M0_interaction_results.csv")
    combos = [
        ("UNIFI_mucosal_healing", "UNIFI", "outcome"),
        ("UNIFI_clinical_remission", "UNIFI", "outcome2"),
        ("PURSUIT_clinical_response", "PURSUIT", "outcome"),
        ("ACT1_clinical_response", "ACT1", "outcome"),
    ]
    for key, trial, col in combos:
        sub = cohorts[trial][cohorts[trial][col].notna()]
        y = sub[col].to_numpy(float)
        drug = (sub["arm"] == "drug").to_numpy(float)
        sc = sub[sig].to_numpy(float)
        beta, cov = independent_logit_irls(y, np.column_stack([np.ones(len(y)), sc, drug, sc * drug]))
        se = np.sqrt(np.diag(cov))
        bp, sep = beta[1], se[1]
        bd = beta[1] + beta[3]
        sed = float(np.sqrt(cov[1, 1] + cov[3, 3] + 2 * cov[1, 3]))
        bi, sei = beta[3], se[3]
        ref5a = s5a[(s5a["combination"] == key) & (s5a["signature"] == sig)].iloc[0]
        assert np.isclose(np.exp(bp), ref5a["or_placebo"], rtol=1e-8)
        assert np.isclose(np.exp(bd), ref5a["or_drug"], rtol=1e-8)
        assert np.isclose(np.exp(bi), ref5a["or_interaction"], rtol=1e-8)
        assert np.isclose(np.exp(bi - Z95 * sei), ref5a["ci_low_interaction"], rtol=1e-8)
        assert np.isclose(np.exp(bi + Z95 * sei), ref5a["ci_high_interaction"], rtol=1e-8)

        if key != "UNIFI_clinical_remission":
            for arm_name, b_arm, se_arm in [("drug", bd, sed), ("placebo", bp, sep)]:
                ref4 = s4[(s4["cohort"] == trial) & (s4["arm"] == arm_name) & (s4["signature"] == sig)].iloc[0]
                assert np.isclose(np.exp(b_arm), ref4["odds_ratio"], rtol=1e-8)
                assert np.isclose(np.exp(b_arm - Z95 * se_arm), ref4["ci_low"], rtol=1e-8)


@pytest.mark.parametrize("sig", ["S2", "S1", "Li-5"])
def test_step5b_and_step5c_m1_through_m4_independent_irls(
    cohorts: dict[str, pd.DataFrame], sig: str
) -> None:
    s5b = pd.read_csv(MR / "phase2_step5b/M1_M2_adjusted_results.csv")
    s5c = pd.read_csv(MR / "phase2_step5c/M0_M4_complete_results.csv")
    for key, trial, col in [
        ("UNIFI_mucosal_healing", "UNIFI", "outcome"),
        ("UNIFI_clinical_remission", "UNIFI", "outcome2"),
        ("PURSUIT_clinical_response", "PURSUIT", "outcome"),
    ]:
        sub = cohorts[trial][cohorts[trial][col].notna() & cohorts[trial]["mayo"].notna()]
        y = sub[col].to_numpy(float)
        drug = (sub["arm"] == "drug").to_numpy(float)
        mayo = sub["mayo_std"].to_numpy(float)
        infl = sub["INFL17"].to_numpy(float)
        sc = sub[sig].to_numpy(float)
        for model in ("M1", "M2", "M3", "M4"):
            cols = [np.ones(len(y)), sc, drug, sc * drug, mayo]
            if model in ("M2", "M3", "M4"):
                cols.append(mayo * drug)
            if model in ("M3", "M4"):
                cols.append(infl)
            if model == "M4":
                cols.append(infl * drug)
            beta, cov = independent_logit_irls(y, np.column_stack(cols))
            se = np.sqrt(np.diag(cov))
            bp, bd, bi = beta[1], beta[1] + beta[3], beta[3]
            sei = se[3]
            ref = s5c[(s5c["combination"] == key) & (s5c["signature"] == sig) & (s5c["model"] == model)].iloc[0]
            assert np.isclose(np.exp(bp), ref["or_placebo"], rtol=1e-8)
            assert np.isclose(np.exp(bd), ref["or_drug"], rtol=1e-8)
            assert np.isclose(np.exp(bi), ref["or_interaction"], rtol=1e-8)
            assert np.isclose(np.exp(bi - Z95 * sei), ref["ci_low_interaction"], rtol=1e-8)
            if model in ("M1", "M2"):
                ref_b = s5b[(s5b["combination"] == key) & (s5b["signature"] == sig) & (s5b["model"] == model)].iloc[0]
                assert np.isclose(ref_b["or_interaction"], ref["or_interaction"], atol=1e-12)


def test_step5d_validation_evidence_and_marginal_standardization(
    cohorts: dict[str, pd.DataFrame],
) -> None:
    cc = pd.read_csv(MR / "phase2_step5d/coefficient_concordance.csv")
    vc = pd.read_csv(MR / "phase2_step5d/validation_checks.csv")
    ps = pd.read_csv(MR / "phase2_step5d/percentile_summary.csv")
    assert bool(cc["agrees_to_1e-8"].all())
    assert bool(cc["n_matches"].all())
    assert bool(vc["passes_1e-12"].all())
    assert len(ps) == 90

    sub = cohorts["UNIFI"][cohorts["UNIFI"]["outcome"].notna() & cohorts["UNIFI"]["mayo"].notna()]
    y = sub["outcome"].to_numpy(float)
    drug = (sub["arm"] == "drug").to_numpy(float)
    mayo = sub["mayo_std"].to_numpy(float)
    infl = sub["INFL17"].to_numpy(float)
    sc = sub["S2"].to_numpy(float)
    beta, _ = independent_logit_irls(
        y, np.column_stack([np.ones(len(y)), sc, drug, sc * drug, mayo, mayo * drug, infl, infl * drug])
    )
    g50 = float(np.quantile(sc, 0.50))
    p_drug = float(special.expit(beta[0] + beta[1] * g50 + beta[2] + beta[3] * g50 + (beta[4] + beta[5]) * mayo + (beta[6] + beta[7]) * infl).mean())
    p_plac = float(special.expit(beta[0] + beta[1] * g50 + beta[4] * mayo + beta[6] * infl).mean())
    row = ps[(ps["combination"] == "UNIFI_mucosal_healing") & (ps["signature"] == "S2") & (ps["model"] == "M4") & (ps["score_percentile"] == 0.50)].iloc[0]
    assert abs(p_drug - row["p_drug"]) < 1e-10
    assert abs(p_plac - row["p_placebo"]) < 1e-10


def test_regression_step2_unique_components_randomized_only(
    signature_genes: dict[str, list[str]],
) -> None:
    s2 = pd.read_csv(MR / "phase1_step2/overlap_and_score_concordance.csv")
    s2b = pd.read_csv(MR / "phase1_step2b/extended_score_correlations.csv")
    s2c = pd.read_csv(MR / "phase1_step2c/Figure2_source_tables/panelE_shared_gene_sensitivity.csv")
    for trial in ("UNIFI", "PURSUIT", "ACT1"):
        _, _, z = compute_scores_independent(trial, signature_genes)
        for a, b in [("S1", "S2"), ("S2", "Li-5"), ("S1", "Li-5"), ("S2", "S3")]:
            shared = set(signature_genes[a]) & set(signature_genes[b])
            g1 = [g for g in signature_genes[a] if g not in shared and g in z.index]
            g2 = [g for g in signature_genes[b] if g not in shared and g in z.index]
            rho_u = float(stats.spearmanr(z.loc[g1].mean(axis=0), z.loc[g2].mean(axis=0)).statistic)
            r2 = float(s2[(s2["cohort"] == trial) & (s2["signature_1"] == a) & (s2["signature_2"] == b)].iloc[0]["spearman_unique_components"])
            r2b = float(s2b[(s2b["cohort"] == trial) & (s2b["signature_1"] == a) & (s2b["signature_2"] == b)].iloc[0]["spearman_rho_unique_components"])
            r2c = float(s2c[(s2c["cohort"] == trial) & (s2c["signature_1"] == a) & (s2c["signature_2"] == b)].iloc[0]["spearman_rho_unique_components"])
            assert abs(rho_u - r2) < 1e-12
            assert abs(rho_u - r2b) < 1e-12
            assert abs(rho_u - r2c) < 1e-12


def test_regression_step5c_supp_infl20_randomized_only(
    cohorts: dict[str, pd.DataFrame],
) -> None:
    abcd = pd.read_csv(MR / "phase2_step5c_supplementary/targeted_models_ABCD.csv")
    supp_corr = pd.read_csv(MR / "phase2_step5c_supplementary/score_correlations.csv")
    for trial in ("UNIFI", "PURSUIT"):
        for fib in ("S2", "S1"):
            rho_exp = float(stats.spearmanr(cohorts[trial][fib], cohorts[trial]["INFL20"]).statistic)
            row_c = supp_corr[(supp_corr["cohort"] == trial) & (supp_corr["fibroblast"] == fib) & (supp_corr["inflammation"] == "infl20")].iloc[0]
            assert abs(rho_exp - float(row_c["spearman_rho"])) < 1e-12

    for key, col in [("UNIFI_mucosal_healing", "outcome"), ("UNIFI_clinical_remission", "outcome2")]:
        sub = cohorts["UNIFI"][cohorts["UNIFI"][col].notna() & cohorts["UNIFI"]["mayo"].notna()]
        y = sub[col].to_numpy(float)
        drug = (sub["arm"] == "drug").to_numpy(float)
        infl = sub["INFL20"].to_numpy(float)
        beta, _ = independent_logit_irls(y, np.column_stack([np.ones(len(y)), infl, drug, infl * drug]))
        ref = abcd[(abcd["combination"] == key) & (abcd["fibroblast"] == "S2") & (abcd["inflammation"] == "infl20") & (abcd["model"] == "A")].iloc[0]
        assert np.isclose(np.exp(beta[1]), ref["infl_or_placebo"], rtol=1e-8)
        assert np.isclose(np.exp(beta[1] + beta[3]), ref["infl_or_drug"], rtol=1e-8)
        assert np.isclose(np.exp(beta[3]), ref["infl_interaction_or"], rtol=1e-8)
