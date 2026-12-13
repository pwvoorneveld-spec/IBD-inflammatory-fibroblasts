"""Load GEO series matrices, map probes to genes, extract baseline UC samples + clinical metadata."""
import gzip, re, sys, numpy as np, pandas as pd
RAW = sys.argv[1] if len(sys.argv) > 1 else "raw"; OUT = sys.argv[2] if len(sys.argv) > 2 else "data"

def read_series(path):
    meta = {}; char = []; rows = []; in_tab = False; header = None
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"): in_tab = True; continue
            if line.startswith("!series_matrix_table_end"): break
            if in_tab:
                parts = line.rstrip("\n").split("\t")
                if header is None: header = [p.strip('"') for p in parts]; continue
                rows.append(parts)
            elif line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0][8:]
                if key == "characteristics_ch1": char.append(parts[1:])
                else: meta.setdefault(key, parts[1:])
    expr = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows], columns=header[1:]).apply(pd.to_numeric, errors="coerce")
    sm = pd.DataFrame({k: v for k, v in meta.items() if len(v) == expr.shape[1]}, index=expr.columns)
    for c in char:
        vals = [x.split(":", 1) for x in c]
        keys = {v[0].strip().lower() for v in vals if len(v) == 2}
        for k in keys:
            new = pd.Series([v[1].strip() if len(v) == 2 and v[0].strip().lower() == k else np.nan for v in vals], index=sm.index)
            sm[k] = sm[k].fillna(new) if k in sm else new
    return expr, sm

def annot(path):
    with gzip.open(path, "rt", errors="replace") as f:
        lines = [l for l in f if not l.startswith(("!", "#", "^"))]
    from io import StringIO
    a = pd.read_csv(StringIO("".join(lines)), sep="\t", dtype=str)
    a = a[["ID", "Gene symbol"]].dropna()
    a = a[~a["Gene symbol"].str.contains("///")]
    return a.set_index("ID")["Gene symbol"]

def collapse(expr, amap):
    e = expr.loc[expr.index.intersection(amap.index)].copy()
    # GCOS/MAS5 intensities (non-log series) are log2-transformed with a floor of 16
    if np.nanmax(e.values) > 50: e = np.log2(e.clip(lower=16))  # ensure log2 scale
    e["gene"] = amap.loc[e.index].values
    # keep probe with highest mean expression per gene
    e["m"] = e.drop(columns="gene").mean(axis=1)
    e = e.sort_values("m", ascending=False).drop_duplicates("gene").set_index("gene").drop(columns="m")
    return e

amap13158 = annot(f"{RAW}/GPL13158.annot.gz"); amap570 = annot(f"{RAW}/GPL570.annot.gz")

# ---- UNIFI
e, s = read_series(f"{RAW}/GSE206285_series_matrix.txt.gz")
s["trial"] = "UNIFI"; s["drug"] = "ustekinumab"
s["arm"] = np.where(s["treatment"].str.contains("Placebo", na=False), "placebo", np.where(s["diagnosis"] == "healthy control", "healthy", "drug"))
s["outcome"] = s["mucosal healing at week 8"].map({"Y": 1, "N": 0})
s["outcome2"] = s["clinical remission at week 8"].map({"Y": 1, "N": 0})
s["outcome_name"] = "mucosal healing wk8"
add = pd.read_csv(f"{RAW}/GSE206285_additional_sample_metadata.tsv.gz", sep="\t").set_index("Accession")
add.columns = [c.replace("Field[", "").replace("]", "") for c in add.columns]
s = s.join(add, on="geo_accession")
s["mayo"] = pd.to_numeric(s["Mayo_score"], errors="coerce")
s["prior_antiTNF"] = s["Anti_TNF_history"].map({"Y": 1, "N": 0})
s["patient"] = s["donor id"]
uni = (collapse(e, amap13158), s)

# ---- PURSUIT
e, s = read_series(f"{RAW}/GSE92415_series_matrix.txt.gz")
s = s[s["visit"] == "Week 0"].copy() if "visit" in s else s
s["trial"] = "PURSUIT"; s["drug"] = "golimumab"
s["arm"] = s["treatment"].map({"golimumab": "drug", "Placebo": "placebo"})
s["outcome"] = s["wk6response"].map({"Yes": 1, "No": 0}); s["outcome2"] = np.nan
s["outcome_name"] = "clinical response wk6"
s["mayo"] = pd.to_numeric(s["mayo score"], errors="coerce"); s["prior_antiTNF"] = 0; s["patient"] = s["subject"]
e_all, s_all = read_series(f"{RAW}/GSE92415_series_matrix.txt.gz")
hc = s_all[s_all["disease"] == "Healthy"].copy(); hc["trial"] = "PURSUIT"; hc["arm"] = "healthy"; hc["drug"] = "golimumab"
s = pd.concat([s, hc]); pur = (collapse(e_all, amap13158)[s.index], s)

# ---- ACT1
e, s = read_series(f"{RAW}/GSE23597_series_matrix.txt.gz")
s = s[s["time"] == "W0"].copy()
s = s[~s["subject"].duplicated(keep="first")]  # P13 has a technical-replicate array at W0
s["trial"] = "ACT1"; s["drug"] = "infliximab"
s["arm"] = np.where(s["dose"] == "placebo", "placebo", "drug")
s["outcome"] = s["wk8 response"].map({"Yes": 1, "No": 0}); s["outcome2"] = s["wk30 response"].map({"Yes": 1, "No": 0})
s["outcome_name"] = "clinical response wk8"
s["mayo"] = np.nan; s["prior_antiTNF"] = 0; s["patient"] = s["subject"]
act = (collapse(e, amap570)[s.index], s)

keep = ["trial", "drug", "arm", "outcome", "outcome2", "outcome_name", "mayo", "prior_antiTNF", "patient", "CRP", "Calprotectin", "Disease_duration", "Neutrophils_LP", "Neutrophils_Epithelium", "title"]
for name, (ex, sm) in {"UNIFI": uni, "PURSUIT": pur, "ACT1": act}.items():
    ex = ex[sm.index]
    sm = sm.reindex(columns=keep)
    ex.to_csv(f"{OUT}/{name}_expr.csv.gz"); sm.to_csv(f"{OUT}/{name}_samples.csv")
    print(name, ex.shape, sm["arm"].value_counts().to_dict(), "outcome by arm:", sm.groupby("arm")["outcome"].agg(["sum", "count"]).to_dict(), "range", round(float(np.nanmin(ex.values)),2), round(float(np.nanmax(ex.values)),2))
