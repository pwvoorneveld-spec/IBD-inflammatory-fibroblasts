"""Phase 2 Step 5B: clinical severity adjustment (M0, M1, M2).

M0: outcome ~ signature + arm + signature:arm
M1: M0 + baseline Mayo
M2: M1 + Mayo x arm

Mayo available in UNIFI and PURSUIT; ACT1 has no deposited Mayo, so only M0
applies there (reproduced for reference). Ordinary maximum likelihood throughout.
"""
from __future__ import annotations

import platform, warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
STEP2B = ROOT / "manuscript_restructure/phase1_step2b"
STEP2C = ROOT / "manuscript_restructure/phase1_step2c"
OUT = Path(__file__).resolve().parent

LOG = []
def say(t=""):
    print(t); LOG.append(t)

COMBOS = [
    ("UNIFI_mucosal_healing", "UNIFI", "outcome", "Mucosal healing, week 8", "principal"),
    ("UNIFI_clinical_remission", "UNIFI", "outcome2", "Clinical remission, week 8", "secondary"),
    ("PURSUIT_clinical_response", "PURSUIT", "outcome", "Clinical response, week 6", "principal"),
    ("ACT1_clinical_response", "ACT1", "outcome", "Clinical response, week 8", "principal"),
]
ARM_LABEL = {"UNIFI": "Ustekinumab", "PURSUIT": "Golimumab", "ACT1": "Infliximab"}
overview = pd.read_csv(STEP2C / "Figure2_source_tables/panelA_signature_overview.csv")
HIERARCHY = ["S2", "S1", "S3", "IL11", "Arijs-5", "Li-5", "Fibroblast_identity_25",
             "Friedrich_M4", "Friedrich_M5"]
SIGNATURES = HIERARCHY + [s for s in overview["signature"] if s not in HIERARCHY]
DISPLAY = dict(zip(overview["signature"], overview["display_name"]))
assert len(SIGNATURES) == 16
membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
SIGNATURE_GENES = {n: list(dict.fromkeys(g["gene"].dropna().astype(str))) for n, g in membership.groupby("signature", sort=False)}

def load_cohort(trial):
    expr = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    meta = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    meta = meta[meta["arm"].isin(["drug", "placebo"])].copy()
    expr = expr.loc[:, meta.index]
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    measured = {}
    for name in SIGNATURES:
        present = [g for g in SIGNATURE_GENES[name] if g in z.index]
        measured[name] = len(present)
        raw = z.loc[present].mean(axis=0)
        meta[name] = (raw - raw.mean()) / raw.std(ddof=1)
    return meta, measured

cohorts, coverage = {}, {}
for t in ["UNIFI", "PURSUIT", "ACT1"]:
    cohorts[t], coverage[t] = load_cohort(t)

def fit_model(y, score, drug, mayo, model):
    # model in {M0,M1,M2}
    cols = [np.ones(len(y)), score, drug, score*drug]
    if model in ("M1", "M2"):
        cols += [mayo]
    if model == "M2":
        cols += [mayo*drug]
    design = np.column_stack(cols)
    row = {"n": len(y), "events": int(y.sum()), "n_drug": int(drug.sum()),
           "events_drug": int(y[drug==1].sum()), "n_placebo": int((drug==0).sum()),
           "events_placebo": int(y[drug==0].sum()), "model": model}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = sm.Logit(y, design).fit(disp=0, maxiter=200)
        beta = np.asarray(m.params, float); cov = np.asarray(m.cov_params(), float); se = np.sqrt(np.diag(cov))
        # indices: 0 const,1 score,2 drug,3 interaction, then mayo, mayo*drug
        b_placebo, se_placebo = beta[1], se[1]
        b_drug = beta[1] + beta[3]
        se_drug = float(np.sqrt(cov[1,1]+cov[3,3]+2*cov[1,3]))
        b_int, se_int = beta[3], se[3]
        row.update({"converged": bool(m.mle_retvals.get("converged", False)),
                    "log_or_drug": b_drug, "se_drug": se_drug, "or_drug": float(np.exp(b_drug)),
                    "ci_low_drug": float(np.exp(b_drug-1.959963985*se_drug)),
                    "ci_high_drug": float(np.exp(b_drug+1.959963985*se_drug)),
                    "log_or_placebo": b_placebo, "se_placebo": se_placebo,
                    "or_placebo": float(np.exp(b_placebo)),
                    "ci_low_placebo": float(np.exp(b_placebo-1.959963985*se_placebo)),
                    "ci_high_placebo": float(np.exp(b_placebo+1.959963985*se_placebo)),
                    "log_or_interaction": b_int, "se_interaction": se_int,
                    "or_interaction": float(np.exp(b_int)),
                    "ci_low_interaction": float(np.exp(b_int-1.959963985*se_int)),
                    "ci_high_interaction": float(np.exp(b_int+1.959963985*se_int)),
                    "p_interaction": float(2*stats.norm.sf(abs(b_int/se_int)))})
        if model in ("M1","M2"):
            idx_mayo = 4
            row.update({"log_or_mayo": float(beta[idx_mayo]), "se_mayo": float(se[idx_mayo]),
                        "or_mayo": float(np.exp(beta[idx_mayo])),
                        "p_mayo": float(2*stats.norm.sf(abs(beta[idx_mayo]/se[idx_mayo])))})
        if model == "M2":
            idx = 5
            row.update({"log_or_mayo_x_arm": float(beta[idx]), "se_mayo_x_arm": float(se[idx]),
                        "or_mayo_x_arm": float(np.exp(beta[idx])),
                        "p_mayo_x_arm": float(2*stats.norm.sf(abs(beta[idx]/se[idx])))})
    except Exception as e:
        row.update({"converged": False, "error": f"{type(e).__name__}: {e}"})
    return row

rows = []
for key, trial, column, endpoint, role in COMBOS:
    data = cohorts[trial]
    subset = data[data[column].notna()]
    y = subset[column].to_numpy(float)
    drug = (subset["arm"]=="drug").to_numpy(float)
    mayo = subset["mayo"].to_numpy(float) if "mayo" in subset else None
    has_mayo = mayo is not None and np.isfinite(mayo).all() and (trial != "ACT1")
    models = ["M0"] if not has_mayo else ["M0", "M1", "M2"]
    for name in SIGNATURES:
        for model in models:
            r = fit_model(y, subset[name].to_numpy(float), drug, mayo if mayo is not None else np.zeros(len(y)), model)
            r.update({"combination": key, "cohort": trial, "drug_label": ARM_LABEL[trial],
                      "endpoint": endpoint, "endpoint_role": role, "signature": name,
                      "display_name": DISPLAY[name],
                      "n_genes_measured": coverage[trial][name],
                      "scale": "odds ratio per 1 SD (whole-cohort standardization)",
                      "mayo_available": bool(has_mayo)})
            rows.append(r)

df = pd.DataFrame(rows)
df.to_csv(OUT / "M1_M2_adjusted_results.csv", index=False)

# BH within combination x model for interaction
df["q_interaction_bh"] = np.nan
for (combo, model), idx in df.groupby(["combination", "model"]).groups.items():
    p = df.loc[idx, "p_interaction"]
    usable = p.notna()
    df.loc[p.index[usable], "q_interaction_bh"] = stats.false_discovery_control(p[usable].to_numpy(), method="bh")

df.to_csv(OUT / "M1_M2_adjusted_results.csv", index=False)

say(f"rows: {len(df)}")
say(df.groupby(['cohort','model']).size().to_string())
(OUT / "run_log.txt").write_text("\n".join(LOG) + "\n")
print("written", OUT)
