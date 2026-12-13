"""Single-arm validation: association of pre-specified scores with response in drug-treated UC cohorts (no placebo).
Adjusted for INFLAMMATION. Tests whether drug-arm associations from RCTs replicate (esp. TH2_EOSINOPHIL, OSM_AXIS for anti-TNF)."""
import json, re, sys, numpy as np, pandas as pd
sys.argv = ["x", "raw", "data"]; exec(open("scripts/01_load.py").read().split("amap13158 = annot")[0])
from scipy import stats
exec(open("scripts/03_models.py").read().split("def fit")[0].split("sc = pd.read_csv")[0])  # imports + sets
exec("def firth" + open("scripts/03_models.py").read().split("def firth")[1].split("def fit")[0])
sets = {k: v for k, v in json.load(open("scripts/gene_sets.json")).items() if not k.startswith("_")}
a570 = annot("raw/GPL570.annot.gz"); a6244 = annot("raw/GPL6244.annot.gz")

cohorts = []
# PROgECT golimumab (GSE212849): week-0, mucosal healing wk6
e, s = read_series("raw/GSE212849_series_matrix.txt.gz"); s["y"] = s["mucosal healing at week 6"].map({"Y": 1, "N": 0})
cohorts.append(("PROgECT golimumab (MH wk6)", "anti-TNF", collapse(e, a570), s))
# Leuven infliximab UC (GSE16879): UC, before first IFX
e, s = read_series("raw/GSE16879_series_matrix.txt.gz")
s = s[(s["disease"] == "UC") & s["before or after first infliximab treatment"].str.startswith("Before", na=False)].copy()
s["y"] = s["response to infliximab"].map({"Yes": 1, "No": 0})
cohorts.append(("Leuven infliximab UC (GSE16879)", "anti-TNF", collapse(e, a570), s))
# GSE12251 removed (v1.1): its 23 arrays are identical (r = 1.000) to ACT1 (GSE23597) week-0 arrays,
# so it is not an independent cohort.
# GSE73661: W0 samples; response from follow-up sample title (R/NR)
e, s = read_series("raw/GSE73661_series_matrix.txt.gz")
s["pid"] = s["study individual number"]
fu = s[~s["week (w)"].isin(["W0", "CO"])].copy()
fu["resp"] = fu["title"].str.extract(r"UC (NR|R) ")[0].map({"R": 1, "NR": 0})
first_fu = fu.dropna(subset=["resp"]).sort_values("week (w)").groupby("pid")["resp"].first()
base = s[s["week (w)"] == "W0"].copy(); base["y"] = base["pid"].map(first_fu)
ex73 = collapse(e, a6244)
for lab, pat in [("GEMINI/Leuven vedolizumab (GSE73661)", "vdz"), ("Leuven infliximab (GSE73661)", "IFX")]:
    b = base[base["induction therapy_maintenance therapy"].str.startswith(pat if pat == "IFX" else "vdz_vdz", na=False) | (base["induction therapy_maintenance therapy"].str.startswith("vdz", na=False) if pat == "vdz" else False)]
    cohorts.append((lab, "anti-integrin" if pat == "vdz" else "anti-TNF", ex73, b.copy()))

rows = []
for name, cls, ex, sm in cohorts:
    sm = sm.dropna(subset=["y"]); ex = ex[sm.index]
    z = ex.sub(ex.mean(axis=1), axis=0).div(ex.std(axis=1).replace(0, np.nan), axis=0)
    sc = pd.DataFrame({k: z.loc[[g for g in v if g in z.index]].mean() for k, v in sets.items()})
    zz = lambda v: (v - v.mean()) / v.std()
    for k in sets:
        X = [np.ones(len(sc)), zz(sc[k]).values]
        if k != "INFLAMMATION": X.append(zz(sc["INFLAMMATION"]).values)
        X = np.column_stack(X); y = sm["y"].values.astype(float)
        b, cov = firth(X, y); se = np.sqrt(cov[1, 1])
        rows.append(dict(cohort=name, cls=cls, n=len(y), responders=int(y.sum()), score=k, OR=np.exp(b[1]), lo=np.exp(b[1]-1.96*se), hi=np.exp(b[1]+1.96*se), p=2*stats.norm.sf(abs(b[1]/se)), b=b[1], se=se))
V = pd.DataFrame(rows); V.to_csv("results/singlearm_validation.csv", index=False)
print(V.groupby("cohort")[["n","responders"]].first().to_string())
# pooled anti-TNF single-arm
pool = []
for k in sets:
    d = V[(V.cls == "anti-TNF") & (V.score == k) & (V.cohort != "Leuven infliximab (GSE73661)")]  # avoid possible patient overlap with GSE16879 (both Leuven IFX); keep conservative
    w = 1 / d.se**2; b = (w * d.b).sum() / w.sum(); se = np.sqrt(1 / w.sum())
    pool.append(dict(score=k, pooled_OR=np.exp(b), p=2*stats.norm.sf(abs(b/se)), k=len(d)))
P = pd.DataFrame(pool)
print("\nPooled anti-TNF single-arm (PROgECT, GSE16879), adjusted for inflammation:")
print(P.round(3).to_string(index=False))
print("\nVedolizumab (GSE73661):"); print(V[V.cls=="anti-integrin"][["score","n","responders","OR","p"]].round(3).to_string(index=False))
