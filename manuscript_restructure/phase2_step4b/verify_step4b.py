"""Step 4B: technical reconciliation of the UNIFI endpoint and of historical vs current S1/S2 results.

Read-only with respect to every earlier output. Reads raw/GSE206285*, data/UNIFI_*,
results/interaction_models_all.csv and results/standard_models_v1/models_long.csv,
and writes only into manuscript_restructure/phase2_step4b/.

No endpoint is changed, no signature is selected and no hypothesis test is added. The
only models fitted here are reconstructions of specifications that already exist, used
to attribute the difference between the historical and the current estimates.
"""

from __future__ import annotations

import gzip
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
LOG: list[str] = []


def say(text: str = "") -> None:
    print(text)
    LOG.append(text)


# --------------------------------------------------------- raw GEO metadata --
def read_series_metadata(path: Path) -> pd.DataFrame:
    meta: dict[str, list[str]] = {}
    char: list[list[str]] = []
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0][8:]
                if key == "characteristics_ch1":
                    char.append(parts[1:])
                else:
                    meta.setdefault(key, parts[1:])
    n = len(meta["geo_accession"])
    frame = pd.DataFrame({k: v for k, v in meta.items() if len(v) == n}, index=meta["geo_accession"])
    for block in char:
        pairs = [x.split(":", 1) for x in block]
        for key in {p[0].strip() for p in pairs if len(p) == 2}:
            column = pd.Series(
                [p[1].strip() if len(p) == 2 and p[0].strip() == key else np.nan for p in pairs],
                index=frame.index,
            )
            frame[key] = frame[key].fillna(column) if key in frame else column
    return frame


series = read_series_metadata(ROOT / "raw/GSE206285_series_matrix.txt.gz")
additional = pd.read_csv(ROOT / "raw/GSE206285_additional_sample_metadata.tsv.gz", sep="\t").set_index("Accession")
harmonised = pd.read_csv(ROOT / "data/UNIFI_samples.csv", index_col=0)

say("GSE206285 samples: %d (UC %d, healthy %d)" % (
    len(series),
    int((series["diagnosis"] == "ulcerative colitis").sum()),
    int((series["diagnosis"] == "healthy control").sum()),
))
say("unique donor ids: %d; duplicated: %d" % (series["donor id"].nunique(), int(series["donor id"].duplicated().sum())))
say("all samples at visit %s" % sorted(series["visit"].unique()))
say("deposited characteristics fields: %s" % sorted(
    {"diagnosis", "donor id", "tissue", "treatment", "visit", "mucosal healing at week 8", "clinical remission at week 8"}
))
say("additional metadata fields: %s" % [c.replace("Field[", "").replace("]", "") for c in additional.columns])

# ------------------------------------------------------- linkage verification --
checks = {
    "additional metadata rows match series samples":
        len(additional) == len(series) and additional.index.isin(series.index).all(),
    "one row per patient, no duplicated donor id":
        series["donor id"].duplicated().sum() == 0,
    "harmonised mucosal healing identical to deposited field":
        (harmonised["outcome"].map({1: "Y", 0: "N"}).fillna("NA")
         == series.loc[harmonised.index, "mucosal healing at week 8"].fillna("NA")).all(),
    "harmonised clinical remission identical to deposited field":
        (harmonised["outcome2"].map({1: "Y", 0: "N"}).fillna("NA")
         == series.loc[harmonised.index, "clinical remission at week 8"].fillna("NA")).all(),
    "harmonised patient id identical to deposited donor id":
        (harmonised["patient"].fillna("") == series.loc[harmonised.index, "donor id"].fillna("")).all(),
    "harmonised arm identical to deposited treatment field":
        (harmonised["arm"].to_numpy() == np.where(
            series.loc[harmonised.index, "treatment"].str.startswith("Placebo", na=False), "placebo",
            np.where(series.loc[harmonised.index, "diagnosis"] == "healthy control", "healthy", "drug"))).all(),
    "harmonised Mayo identical to deposited Mayo_score":
        np.allclose(pd.to_numeric(harmonised["mayo"], errors="coerce").fillna(-9),
                    pd.to_numeric(additional.loc[harmonised.index, "Field[Mayo_score]"], errors="coerce").fillna(-9)),
    "harmonised prior anti-TNF identical to deposited Anti_TNF_history":
        (harmonised["prior_antiTNF"].map({1: "Y", 0: "N"}).fillna("NA")
         == additional.loc[harmonised.index, "Field[Anti_TNF_history]"].fillna("NA")).all(),
}
say()
say("LINKAGE AND ALLOCATION CHECKS")
for name, ok in checks.items():
    say(f"  [{'ok ' if ok else 'FAIL'}] {name}")
assert all(checks.values())

# ------------------------------------------------------- endpoint inventory --
uc = series[series["diagnosis"] == "ulcerative colitis"].copy()
uc["arm"] = np.where(uc["treatment"].str.startswith("Placebo"), "placebo", "drug")
uc["dose"] = np.where(
    uc["treatment"].str.startswith("Placebo"), "placebo",
    np.where(uc["treatment"].str.contains("130 mg"), "ustekinumab 130 mg", "ustekinumab 6 mg/kg"),
)

DEPOSITED = {
    "Mucosal healing, week 8": "mucosal healing at week 8",
    "Clinical remission, week 8": "clinical remission at week 8",
}
UNAVAILABLE = [
    "Clinical response, week 8",
    "Endoscopic improvement, week 8",
    "Endoscopic remission / normalization, week 8",
    "Histological improvement, week 8",
    "Histological remission, week 8",
    "Histo-endoscopic mucosal healing, week 8",
]

rows = []
for label, column in DEPOSITED.items():
    for group_name, group_key in [("arm", "arm"), ("dose", "dose")]:
        for key, block in uc.groupby(group_key):
            values = block[column]
            events = int((values == "Y").sum())
            non_events = int((values == "N").sum())
            missing = int(values.isna().sum())
            rows.append({
                "outcome": label,
                "availability": "deposited in GSE206285 characteristics",
                "metadata_column": column,
                "deposited_definition": "not given in the GEO record",
                "coding": "Y / N / NA",
                "time_point": "week 8",
                "grouping": group_name,
                "group": key,
                "events": events,
                "non_events": non_events,
                "missing": missing,
                "n_with_outcome": events + non_events,
                "event_percent": round(100 * events / (events + non_events), 1),
            })
for label in UNAVAILABLE:
    rows.append({
        "outcome": label,
        "availability": "not deposited",
        "metadata_column": "",
        "deposited_definition": "",
        "coding": "",
        "time_point": "week 8",
        "grouping": "",
        "group": "",
        "events": np.nan, "non_events": np.nan, "missing": np.nan,
        "n_with_outcome": np.nan, "event_percent": np.nan,
    })
inventory = pd.DataFrame(rows)
inventory.to_csv(OUT / "unifi_endpoint_inventory.csv", index=False)

say()
say("DEPOSITED WEEK-8 OUTCOMES")
say(inventory[inventory["grouping"] == "arm"][
    ["outcome", "group", "events", "non_events", "missing", "n_with_outcome", "event_percent"]
].to_string(index=False))
say()
say("BY DOSE")
say(inventory[inventory["grouping"] == "dose"][
    ["outcome", "group", "events", "non_events", "missing", "n_with_outcome", "event_percent"]
].to_string(index=False))

cross = pd.crosstab(
    uc["mucosal healing at week 8"].fillna("missing"),
    uc["clinical remission at week 8"].fillna("missing"),
)
cross.to_csv(OUT / "unifi_outcome_crosstab.csv")
say()
say("CROSS-TABULATION OF THE TWO DEPOSITED LABELS (UC patients)")
say(cross.to_string())

severity = uc.join(harmonised[["mayo"]]).groupby(["arm", "mucosal healing at week 8"])["mayo"].agg(["count", "mean", "median"]).round(2)
severity2 = uc.join(harmonised[["mayo"]]).groupby(["arm", "clinical remission at week 8"])["mayo"].agg(["count", "mean", "median"]).round(2)
say()
say("BASELINE MAYO BY DEPOSITED LABEL (descriptive, no test)")
say(severity.to_string())
say(severity2.to_string())

# ------------------------------- historical vs current reconciliation (S1/S2) --
sets = json.load(open(ROOT / "scripts/gene_sets.json"))
s1_historical = sets["INFLAMMATORY_FIBROBLAST"]
s1_current = sorted(
    pd.read_csv(ROOT / "manuscript_restructure/phase1_step2b/verified_signature_gene_lists.csv")
    .query("signature == 'S1'")["gene"].tolist()
)
say()
say("S1 GENE MEMBERSHIP")
say("  historical scripts/gene_sets.json INFLAMMATORY_FIBROBLAST: %s" % sorted(s1_historical))
say("  current Step 2B / Step 4 S1                              : %s" % s1_current)
say("  identical: %s" % (sorted(s1_historical) == s1_current))

expression = pd.read_csv(ROOT / "data/UNIFI_expr.csv.gz", index_col=0)
metadata = pd.read_csv(ROOT / "data/UNIFI_samples.csv", index_col=0)
metadata = metadata[metadata["arm"].isin(["drug", "placebo"])]
expression = expression[metadata.index]
z = expression.sub(expression.mean(axis=1), axis=0).div(expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
raw_score = z.loc[[g for g in s1_historical if g in z.index]].mean(axis=0)
observed = metadata["outcome"].notna()
metadata["S1_std_550"] = (raw_score - raw_score.mean()) / raw_score.std(ddof=1)
metadata["S1_std_542"] = (raw_score - raw_score[observed].mean()) / raw_score[observed].std(ddof=1)
complete = metadata[observed].copy()


def ml_arm(frame: pd.DataFrame, column: str) -> tuple[float, float, float]:
    design = sm.add_constant(frame[column].to_numpy())
    y = frame["outcome"].to_numpy(dtype=float)
    fitted = sm.Logit(y, design).fit(disp=0)
    b, se = fitted.params[1], fitted.bse[1]
    return float(np.exp(b)), float(np.exp(b - 1.96 * se)), float(np.exp(b + 1.96 * se))


firth_source = open(ROOT / "scripts/03_models.py").read()
exec("def firth" + firth_source.split("def firth")[1].split("def fit")[0])  # noqa: S102 - reuse of the project implementation

bridge = []
for column, label in [("S1_std_550", "standardized over all 550 baseline patients (Step 4)"),
                      ("S1_std_542", "standardized over the 542 complete cases (historical)")]:
    for arm in ["drug", "placebo"]:
        odds, low, high = ml_arm(complete[complete["arm"] == arm], column)
        bridge.append({"step": f"maximum likelihood, separate arms, {label}", "arm": arm,
                       "OR_per_SD": round(odds, 3), "CI_low": round(low, 3), "CI_high": round(high, 3)})

frame = complete.copy()
frame["arm_numeric"] = (frame["arm"] == "drug").astype(float)
score = frame["S1_std_542"].to_numpy()
design = np.column_stack([np.ones(len(frame)), score, frame["arm_numeric"].to_numpy(), score * frame["arm_numeric"].to_numpy()])
y = frame["outcome"].to_numpy(dtype=float)
beta, covariance = firth(design, y)  # noqa: F821 - defined by the exec above
se = np.sqrt(np.diag(covariance))
beta_drug = beta[1] + beta[3]
se_drug = float(np.sqrt(covariance[1, 1] + covariance[3, 3] + 2 * covariance[1, 3]))
for arm, b_value, s_value in [("placebo", beta[1], se[1]), ("drug", beta_drug, se_drug), ("interaction", beta[3], se[3])]:
    bridge.append({"step": "Firth, joint model with arm interaction, no covariates (historical model a)", "arm": arm,
                   "OR_per_SD": round(float(np.exp(b_value)), 3),
                   "CI_low": round(float(np.exp(b_value - 1.96 * s_value)), 3),
                   "CI_high": round(float(np.exp(b_value + 1.96 * s_value)), 3)})
bridge_frame = pd.DataFrame(bridge)
bridge_frame.to_csv(OUT / "s1_specification_bridge.csv", index=False)
say()
say("S1 SPECIFICATION BRIDGE, UNIFI week-8 mucosal healing")
say(bridge_frame.to_string(index=False))

# -------------------------------------- recorded historical estimates, as saved --
historical = pd.read_csv(ROOT / "results/standard_models_v1/models_long.csv")
historical = historical[(historical["cohort"] == "UNIFI")
                        & (historical["endpoint"] == "Mucosal healing wk8")
                        & (historical["feature"].isin(["S1", "S2"]))]
forest = pd.read_csv(ROOT / "results/interaction_models_all.csv")
forest = forest[(forest["trial"] == "UNIFI") & (forest["outcome"] == "outcome")
                & (forest["score"].isin(["INFLAMMATORY_FIBROBLAST", "OSM_AXIS"]))]

current = pd.read_csv(ROOT / "manuscript_restructure/phase2_step4/unadjusted_arm_associations.csv")
current = current[(current["cohort"] == "UNIFI") & (current["signature"].isin(["S1", "S2"]))]

comparison = []
for _, row in current.iterrows():
    comparison.append({
        "analysis": "Step 4 (current)", "specification": "unadjusted, separate model per arm, maximum likelihood",
        "feature": row["signature"], "arm": row["arm"], "n": row["n"], "events": row["events"],
        "OR_per_SD": round(row["odds_ratio"], 3), "CI_low": round(row["ci_low"], 3), "CI_high": round(row["ci_high"], 3),
        "p": round(row["p_value"], 4), "source": "manuscript_restructure/phase2_step4/unadjusted_arm_associations.csv",
    })
spec_label = {"a": "Firth, feature + arm + feature x arm (no covariates)",
              "b": "model a + Mayo + Mayo x arm",
              "c": "model b + 17-gene inflammation score + its arm interaction"}
for _, row in historical.iterrows():
    comparison.append({
        "analysis": f"standard_models_v1 model {row['model']} (historical)", "specification": spec_label[row["model"]],
        "feature": row["feature"], "arm": row["arm"], "n": row["n"], "events": row["events"],
        "OR_per_SD": round(row["OR"], 3), "CI_low": round(row["CI_low"], 3), "CI_high": round(row["CI_high"], 3),
        "p": round(row["p"], 4) if pd.notna(row["p"]) else np.nan,
        "source": "results/standard_models_v1/models_long.csv",
    })
name_map = {"INFLAMMATORY_FIBROBLAST": "S1 (as INFLAMMATORY_FIBROBLAST)", "OSM_AXIS": "OSM_AXIS"}
for _, row in forest.iterrows():
    spec = ("Firth, feature + arm + feature x arm + Mayo + prior anti-TNF"
            + (" + 20-gene inflammation + its arm interaction" if row["adjusted"] else ""))
    for arm, b_value, s_value in [("placebo", row["b_placebo"], row["se_placebo"]),
                                  ("drug", row["b_drug"], row["se_drug"]),
                                  ("interaction", row["b_int"], row["se_int"])]:
        comparison.append({
            "analysis": "forest_placebo_vs_drug.png (historical)" if row["adjusted"] else "interaction_models_all, unadjusted-for-inflammation variant",
            "specification": spec, "feature": name_map[row["score"]], "arm": arm,
            "n": row["n"], "events": row["events"],
            "OR_per_SD": round(float(np.exp(b_value)), 3),
            "CI_low": round(float(np.exp(b_value - 1.96 * s_value)), 3),
            "CI_high": round(float(np.exp(b_value + 1.96 * s_value)), 3),
            "p": round(float(row[f"p_{'int' if arm == 'interaction' else arm}"]), 4),
            "source": "results/interaction_models_all.csv",
        })
comparison_frame = pd.DataFrame(comparison)
comparison_frame.to_csv(OUT / "historical_vs_current_comparison.csv", index=False)
say()
say("HISTORICAL VERSUS CURRENT ESTIMATES (UNIFI, week-8 mucosal healing)")
say(comparison_frame[["analysis", "feature", "arm", "n", "events", "OR_per_SD", "CI_low", "CI_high"]].to_string(index=False))

# ------------------------------------------------------------------- run log --
header = [
    "Phase 2, Step 4B - UNIFI endpoint and historical result reconciliation",
    f"script   : {Path(__file__).name}",
    f"run (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
    f"python   : {platform.python_version()} ({platform.platform()})",
    f"packages : numpy {np.__version__}, pandas {pd.__version__}, statsmodels {sm.__version__}",
    "inputs   : raw/GSE206285_series_matrix.txt.gz, raw/GSE206285_additional_sample_metadata.tsv.gz,",
    "           data/UNIFI_samples.csv, data/UNIFI_expr.csv.gz, scripts/gene_sets.json,",
    "           scripts/03_models.py (Firth implementation, reused), results/interaction_models_all.csv,",
    "           results/standard_models_v1/models_long.csv,",
    "           manuscript_restructure/phase1_step2b/verified_signature_gene_lists.csv,",
    "           manuscript_restructure/phase2_step4/unadjusted_arm_associations.csv",
    "writes   : manuscript_restructure/phase2_step4b/ only; no earlier output is modified",
    "",
]
(OUT / "run_log.txt").write_text("\n".join(header + LOG) + "\n")
print("\nwritten to", OUT)
