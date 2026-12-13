"""Cell-type features from the GSE214695 single-cell reference (built by 07a_build_reference.py), then the same
placebo-anchored models as 03_models.py and the single-arm validation of 04_singlearm.py.

Cell estimate per sample = marker score (MCP-counter-like): within-trial mean z of the top-25 reference markers present
on the array. Sensitivity: top-10 markers. (Plain NNLS deconvolution on the reference signature was tried and rejected:
on microarrays the probe background swamps markers of less abundant cells, giving zero T/B cells in almost all samples.)
QC: marker coherence (mean pairwise correlation of each cell type's markers in the bulk data – low coherence = the
markers do not track one cell population and that cell type is unreliable); healthy vs UC; UNIFI neutrophil estimates vs
histological neutrophil grades; correlation with the v1 mechanism scores.
Outputs: data/cell_scores.csv, data/cell_scores_top10.csv, results/cell_qc.txt, results/cell_interaction_models_all.csv,
         results/cell_summary_primary.csv, results/cell_singlearm_validation.csv"""
import json, sys, io, contextlib, numpy as np, pandas as pd
from scipy import stats

REF = "data/reference"
sig = pd.read_csv(f"{REF}/sc_ref_signature.csv.gz", index_col=0)
markers = json.load(open(f"{REF}/sc_ref_markers.json"))
CELLS = list(markers)
tag = {c: "cell_" + c.replace("/", "_").replace(" ", "_") for c in CELLS}

def marker_scores(ex, ref_cols, top=25):
    """ex: log2 genes x samples. z per gene over ref_cols (UC patients), mean z of top markers on the array."""
    mu = ex[ref_cols].mean(axis=1); sd = ex[ref_cols].std(axis=1).replace(0, np.nan)
    z = ex.sub(mu, axis=0).div(sd, axis=0)
    out, n = {}, {}
    for c in CELLS:
        g = [x for x in markers[c] if x in z.index][:top]; n[c] = len(g)
        out[tag[c]] = z.loc[g].mean(axis=0)
    return pd.DataFrame(out), n

def coherence(ex, cols_):
    """mean pairwise Pearson r among each cell type's top-25 markers (UC patients)."""
    out = {}
    for c in CELLS:
        g = [x for x in markers[c] if x in ex.index][:25]
        r = np.corrcoef(ex.loc[g, cols_].values); out[c] = r[np.triu_indices_from(r, 1)].mean()
    return out

# ---------- RCTs ----------
sc = pd.read_csv("data/scores.csv", index_col=0)
qc = io.StringIO(); rows_s, rows_p, coh = [], [], {}
for t in ["UNIFI", "PURSUIT", "ACT1"]:
    ex = pd.read_csv(f"data/{t}_expr.csv.gz", index_col=0)
    m = sc[sc.trial == t]; uc = m.index[m.arm.isin(["drug", "placebo"])]
    ms, n = marker_scores(ex, uc); pp, _ = marker_scores(ex, uc, top=10); coh[t] = coherence(ex, uc)
    print(f"{t}: markers found per cell type (of 25): min {min(n.values())} ({min(n, key=n.get)})", file=qc)
    rows_s.append(m.join(ms)); rows_p.append(m.join(pp))
CS = pd.concat(rows_s); CP = pd.concat(rows_p)
CS.to_csv("data/cell_scores.csv"); CP.to_csv("data/cell_scores_top10.csv")
cols = [tag[c] for c in CELLS]
ucm = CS.arm.isin(["drug", "placebo"])
print("\nMarker coherence (mean pairwise r of top-25 markers, UC patients; < 0.15 = unreliable):", file=qc)
print(pd.DataFrame(coh).round(2).to_string(), file=qc)
print("\nMean marker score healthy minus UC (UNIFI, PURSUIT; in UC-SD units; >0 = higher in healthy):", file=qc)
print(pd.DataFrame({t: (lambda u: u[~u.arm.isin(["drug", "placebo"])][cols].mean() - u[u.arm.isin(["drug", "placebo"])][cols].mean())(CS[CS.trial == t])
                    for t in ["UNIFI", "PURSUIT"]}).set_axis(CELLS).round(2).to_string(), file=qc)
print("\nUNIFI: Spearman with histological neutrophils (lamina propria / epithelium) and INFLAMMATION score:", file=qc)
v = CS[(CS.trial == "UNIFI") & ucm]; vp = CP.loc[v.index]
for c in ["Neutrophil", "Inflammatory monocyte/macrophage", "Inflammatory fibroblast", "Inflammatory colonocyte", "Plasma cell", "Colonocyte"]:
    print(f"  {c:34s} marker: LP {stats.spearmanr(v[tag[c]], v.Neutrophils_LP, nan_policy='omit')[0]:.2f}  epi {stats.spearmanr(v[tag[c]], v.Neutrophils_Epithelium, nan_policy='omit')[0]:.2f}  infl {stats.spearmanr(v[tag[c]], v.INFLAMMATION)[0]:.2f}"
          , file=qc)
print("\nCorrelation of cell marker scores with v1 mechanism scores (UNIFI UC, Spearman):", file=qc)
mech = ["OSM_AXIS", "INFLAMMATORY_FIBROBLAST", "NEUTROPHIL", "TREM1", "IL1_AXIS", "EPITHELIAL_DIFFERENTIATION"]
print(v[cols + mech].corr(method="spearman").loc[cols, mech].set_axis(CELLS).round(2).to_string(), file=qc)

# ---------- models (same as 03_models.py) ----------
src = open("scripts/03_models.py").read()
exec("def firth" + src.split("def firth")[1].split("res = []")[0])  # firth() and fit()
spec = {"UNIFI": (["mayo", "prior_antiTNF"], ["outcome", "outcome2"]), "PURSUIT": (["mayo"], ["outcome"]), "ACT1": ([], ["outcome", "outcome2"])}
res = []
for est, D_ in [("marker", CS), ("top10", CP)]:
    for t, (covs, outs) in spec.items():
        df = D_[(D_.trial == t) & D_.arm.isin(["drug", "placebo"])]
        for o in outs:
            for adj in [True, False]:
                for c in cols:
                    r = fit(df, c, covs, outcome=o, adjust_infl=adj); r.update(estimate=est, trial=t, outcome=o, score=c, adjusted=adj); res.append(r)
R = pd.DataFrame(res)
for k in ["placebo", "drug", "int"]:
    R[f"p_{k}"] = 2 * stats.norm.sf(np.abs(R[f"b_{k}"] / R[f"se_{k}"])); R[f"OR_{k}"] = np.exp(R[f"b_{k}"])
R.to_csv("results/cell_interaction_models_all.csv", index=False)

def meta(b1, s1, b2, s2):
    w1, w2 = 1 / s1**2, 1 / s2**2; b = (w1 * b1 + w2 * b2) / (w1 + w2); se = np.sqrt(1 / (w1 + w2))
    return b, se, stats.chi2.sf(w1 * (b1 - b)**2 + w2 * (b2 - b)**2, 1)
summ = []
for est in ["marker", "top10"]:
    for adj in [True, False]:
        P_ = R[(R.estimate == est) & (R.adjusted == adj) & (R.outcome == "outcome")].set_index(["score", "trial"])
        for c in cols:
            u_, a_, p_ = P_.loc[(c, "UNIFI")], P_.loc[(c, "ACT1")], P_.loc[(c, "PURSUIT")]
            bT, seT, het = meta(a_.b_int, a_.se_int, p_.b_int, p_.se_int)
            bTd, seTd, _ = meta(a_.b_drug, a_.se_drug, p_.b_drug, p_.se_drug)
            bTp, seTp, _ = meta(a_.b_placebo, a_.se_placebo, p_.b_placebo, p_.se_placebo)
            summ.append(dict(estimate=est, adjusted=adj, cell=CELLS[cols.index(c)],
                UST_placebo_OR=np.exp(u_.b_placebo), UST_placebo_p=u_.p_placebo, UST_drug_OR=np.exp(u_.b_drug), UST_drug_p=u_.p_drug,
                UST_int_OR=np.exp(u_.b_int), UST_int_p=u_.p_int,
                TNF_placebo_OR=np.exp(bTp), TNF_drug_OR=np.exp(bTd), TNF_drug_p=2 * stats.norm.sf(abs(bTd / seTd)),
                TNF_int_OR=np.exp(bT), TNF_int_p=2 * stats.norm.sf(abs(bT / seT)), TNF_het_p=het))
S = pd.DataFrame(summ)
for (e_, a_), g in S.groupby(["estimate", "adjusted"]):
    for c in ["UST_drug_p", "UST_int_p", "TNF_int_p"]:
        S.loc[g.index, c.replace("_p", "_fdr")] = stats.false_discovery_control(g[c].values)
S.to_csv("results/cell_summary_primary.csv", index=False)

# ---------- single-arm validation (cohorts as in 04_singlearm.py) ----------
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("scripts/04_singlearm.py").read().split("rows = []")[0])
sets_ = {k: v for k, v in json.load(open("scripts/gene_sets.json")).items() if not k.startswith("_")}
rows = []
for name, cls, ex, sm in cohorts:
    sm = sm.dropna(subset=["y"]); ex = ex[sm.index]
    ms, _ = marker_scores(ex, ex.columns)
    z = ex.sub(ex.mean(axis=1), axis=0).div(ex.std(axis=1).replace(0, np.nan), axis=0)
    infl = z.loc[[g for g in sets_["INFLAMMATION"] if g in z.index]].mean()
    zz = lambda x: (x - x.mean()) / x.std()
    for adj in [True, False]:
        for c in cols:
            X = [np.ones(len(ms)), zz(ms[c]).values] + ([zz(infl).values] if adj else [])
            b, cov = firth(np.column_stack(X), sm.y.values.astype(float)); se = np.sqrt(cov[1, 1])
            rows.append(dict(cohort=name, cls=cls, adjusted=adj, n=len(sm), responders=int(sm.y.sum()), cell=CELLS[cols.index(c)],
                             OR=np.exp(b[1]), p=2 * stats.norm.sf(abs(b[1] / se)), b=b[1], se=se))
V = pd.DataFrame(rows); V.to_csv("results/cell_singlearm_validation.csv", index=False)
pool = []
for adj in [True, False]:
    for c in CELLS:
        d = V[(V.cls == "anti-TNF") & (V.cell == c) & (V.adjusted == adj) & (V.cohort != "Leuven infliximab (GSE73661)")]
        w = 1 / d.se**2; b = (w * d.b).sum() / w.sum(); se = np.sqrt(1 / w.sum())
        vd = V[(V.cls == "anti-integrin") & (V.cell == c) & (V.adjusted == adj)].iloc[0]
        pool.append(dict(adjusted=adj, cell=c, antiTNF_pooled_OR=np.exp(b), antiTNF_p=2 * stats.norm.sf(abs(b / se)), VDZ_OR=vd.OR, VDZ_p=vd.p))
PL = pd.DataFrame(pool)

open("results/cell_qc.txt", "w").write(qc.getvalue())
pd.set_option("display.width", 250)
print(qc.getvalue())
for adj in [True, False]:
    lab = "adjusted for inflammation" if adj else "NOT adjusted for inflammation"
    T = S[(S.estimate == "marker") & (S.adjusted == adj)].merge(PL[PL.adjusted == adj].drop(columns="adjusted"), on="cell")
    print(f"\n=== Cell marker scores, primary outcomes, {lab} ===")
    print(T[["cell", "UST_placebo_OR", "UST_drug_OR", "UST_drug_p", "UST_int_OR", "UST_int_p", "TNF_placebo_OR", "TNF_drug_OR", "TNF_int_OR", "TNF_int_p",
             "antiTNF_pooled_OR", "antiTNF_p", "VDZ_OR", "VDZ_p"]].round(3).to_string(index=False))
T = S[(S.estimate == "top10") & (S.adjusted)]
print("\n=== Sensitivity: top-10 markers, adjusted ===")
print(T[["cell", "UST_placebo_OR", "UST_drug_OR", "UST_drug_p", "UST_int_OR", "UST_int_p", "TNF_drug_OR", "TNF_int_OR", "TNF_int_p"]].round(3).to_string(index=False))

# ---------- which cell type carries the drug-refractory signal? (mutual adjustment, UNIFI) ----------
feats = [tag[c] for c in ["Inflammatory fibroblast", "Neutrophil", "Inflammatory monocyte/macrophage"]]
mut = []
for arm in ["drug", "placebo"]:
    d = CS[(CS.trial == "UNIFI") & (CS.arm == arm)].dropna(subset=["outcome", "mayo", "prior_antiTNF"])
    zz = lambda x: (x - x.mean()) / x.std()
    X = np.column_stack([np.ones(len(d))] + [zz(d[f]).values for f in feats] + [zz(d.INFLAMMATION).values, zz(d.mayo).values, d.prior_antiTNF.values])
    b, cov = firth(X, d.outcome.values.astype(float)); se = np.sqrt(np.diag(cov))
    for i, f in enumerate(feats, 1):
        mut.append(dict(arm=arm, cell=f.replace("cell_", ""), OR=np.exp(b[i]), p=2 * stats.norm.sf(abs(b[i] / se[i]))))
M = pd.DataFrame(mut); M.to_csv("results/cell_mutual_adjustment_unifi.csv", index=False)
print("\n=== UNIFI, mucosal healing wk8: inflammatory fibroblast, neutrophil and inflammatory monocyte scores in one model"
      " (+ inflammation, Mayo, prior anti-TNF); pairwise r ~0.8 ===")
print(M.pivot(index="cell", columns="arm", values=["OR", "p"]).round(3).to_string())
