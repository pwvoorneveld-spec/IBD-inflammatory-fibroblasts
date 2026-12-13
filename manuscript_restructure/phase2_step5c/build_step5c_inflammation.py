"""Phase 2 Step 5C: molecular inflammation adjustment (M0-M4)."""
from __future__ import annotations
import platform, warnings
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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
]
ARM_LABEL = {"UNIFI": "Ustekinumab", "PURSUIT": "Golimumab"}
INFL_GENES = ["S100A8","S100A9","LCN2","CXCL1","CXCL5","CXCL8","IL1B","MMP7","DUOX2","DUOXA2","REG1A","REG1B","REG4","DMBT1","SAA1","PI3","TNIP3"]  # 17
assert len(INFL_GENES)==17

overview = pd.read_csv(STEP2C / "Figure2_source_tables/panelA_signature_overview.csv")
HIERARCHY = ["S2","S1","S3","IL11","Arijs-5","Li-5","Fibroblast_identity_25","Friedrich_M4","Friedrich_M5"]
SIGNATURES = HIERARCHY + [s for s in overview["signature"] if s not in HIERARCHY]
DISPLAY = dict(zip(overview["signature"], overview["display_name"]))
assert len(SIGNATURES)==16
membership = pd.read_csv(STEP2B / "verified_signature_gene_lists.csv")
SIGNATURE_GENES = {n: list(dict.fromkeys(g["gene"].dropna().astype(str))) for n,g in membership.groupby("signature", sort=False)}

def load_cohort(trial):
    expr = pd.read_csv(ROOT / f"data/{trial}_expr.csv.gz", index_col=0)
    meta = pd.read_csv(ROOT / f"data/{trial}_samples.csv", index_col=0)
    meta = meta[meta["arm"].isin(["drug","placebo"])].copy()
    expr = expr.loc[:, meta.index]
    z = expr.sub(expr.mean(axis=1),axis=0).div(expr.std(axis=1,ddof=1).replace(0,np.nan),axis=0)
    measured_sig={}
    for name in SIGNATURES:
        present=[g for g in SIGNATURE_GENES[name] if g in z.index]
        measured_sig[name]=len(present)
        raw=z.loc[present].mean(axis=0)
        meta[name]=(raw-raw.mean())/raw.std(ddof=1)
    # inflammation score
    present=[g for g in INFL_GENES if g in z.index]
    print(trial,"infl measured",len(present))
    raw=z.loc[present].mean(axis=0)
    meta["molecular_inflammation"]=(raw-raw.mean())/raw.std(ddof=1)
    # mayo standardize? use raw mayo as covariate; standardize within cohort for comparability
    meta["mayo_std"]=(meta["mayo"]-meta["mayo"].mean())/meta["mayo"].std(ddof=1)
    return meta, measured_sig, present

cohorts={}; coverage={}; infl_coverage={}
for t in ["UNIFI","PURSUIT"]:
    cohorts[t], coverage[t], infl_coverage[t] = load_cohort(t)

# analytical population export
pop_rows=[]
for key,trial,column,endpoint,role in COMBOS:
    d=cohorts[trial]
    sub=d[d[column].notna() & d["mayo"].notna()]
    pop_rows.append({"combination":key,"cohort":trial,"endpoint":endpoint,"n":len(sub),
                     "events":int(sub[column].sum()),"n_drug":int((sub["arm"]=="drug").sum()),
                     "events_drug":int(sub[sub["arm"]=="drug"][column].sum()),
                     "n_placebo":int((sub["arm"]=="placebo").sum()),
                     "events_placebo":int(sub[sub["arm"]=="placebo"][column].sum()),
                     "mayo_missing":int(d["mayo"].isna().sum())})
pd.DataFrame(pop_rows).to_csv(OUT/"analytical_population.csv",index=False)

def fit(y, score, drug, mayo, infl, model):
    cols=[np.ones(len(y)), score, drug, score*drug]
    if model in ("M1","M2","M3","M4"): cols += [mayo]
    if model in ("M2","M3","M4"): cols += [mayo*drug]
    if model in ("M3","M4"): cols += [infl]
    if model=="M4": cols += [infl*drug]
    design=np.column_stack(cols)
    row={"n":len(y),"events":int(y.sum()),"model":model}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m=sm.Logit(y,design).fit(disp=0,maxiter=200)
        beta=np.asarray(m.params,float); cov=np.asarray(m.cov_params(),float); se=np.sqrt(np.diag(cov))
        b_placebo,se_placebo=beta[1],se[1]
        b_drug=beta[1]+beta[3]; se_drug=float(np.sqrt(cov[1,1]+cov[3,3]+2*cov[1,3]))
        b_int,se_int=beta[3],se[3]
        row.update({"converged":bool(m.mle_retvals.get("converged",False)),
            "log_or_drug":b_drug,"se_drug":se_drug,"or_drug":float(np.exp(b_drug)),
            "ci_low_drug":float(np.exp(b_drug-1.959963985*se_drug)),
            "ci_high_drug":float(np.exp(b_drug+1.959963985*se_drug)),
            "log_or_placebo":b_placebo,"se_placebo":se_placebo,"or_placebo":float(np.exp(b_placebo)),
            "ci_low_placebo":float(np.exp(b_placebo-1.959963985*se_placebo)),
            "ci_high_placebo":float(np.exp(b_placebo+1.959963985*se_placebo)),
            "log_or_interaction":b_int,"se_interaction":se_int,"or_interaction":float(np.exp(b_int)),
            "ci_low_interaction":float(np.exp(b_int-1.959963985*se_int)),
            "ci_high_interaction":float(np.exp(b_int+1.959963985*se_int)),
            "p_interaction":float(2*stats.norm.sf(abs(b_int/se_int)))})
    except Exception as e:
        row.update({"converged":False,"error":f"{type(e).__name__}: {e}"})
    return row

rows=[]
for key,trial,column,endpoint,role in COMBOS:
    data=cohorts[trial]
    subset=data[data[column].notna() & data["mayo"].notna()]
    y=subset[column].to_numpy(float)
    drug=(subset["arm"]=="drug").to_numpy(float)
    mayo=subset["mayo_std"].to_numpy(float)
    infl=subset["molecular_inflammation"].to_numpy(float)
    for name in SIGNATURES:
        for model in ["M0","M1","M2","M3","M4"]:
            r=fit(y, subset[name].to_numpy(float), drug, mayo, infl, model)
            r.update({"combination":key,"cohort":trial,"drug_label":ARM_LABEL[trial],
                      "endpoint":endpoint,"endpoint_role":role,"signature":name,
                      "display_name":DISPLAY[name],"n_genes_measured":coverage[trial][name],
                      "scale":"OR per 1 SD (whole-cohort)"})
            rows.append(r)

df=pd.DataFrame(rows)
df["q_interaction_bh"]=np.nan
for (combo,model),idx in df.groupby(["combination","model"]).groups.items():
    p=df.loc[idx,"p_interaction"]
    usable=p.notna()
    df.loc[p.index[usable],"q_interaction_bh"]=stats.false_discovery_control(p[usable].to_numpy(),method="bh")
df.to_csv(OUT/"M0_M4_complete_results.csv",index=False)

# progression summary for S2/S1/Li-5
prog=df[df["signature"].isin(["S2","S1","Li-5"])][["combination","signature","model","or_drug","ci_low_drug","ci_high_drug","or_placebo","ci_low_placebo","ci_high_placebo","or_interaction","ci_low_interaction","ci_high_interaction","p_interaction","q_interaction_bh"]]
prog.to_csv(OUT/"model_progression_summary.csv",index=False)

# figures: model progression for S2/S1/Li-5 (drug/placebo OR across M0-M4)
models=["M0","M1","M2","M3","M4"]
fig,axes=plt.subplots(1,3,figsize=(12,4))
for ax,key in zip(axes,["UNIFI_mucosal_healing","UNIFI_clinical_remission","PURSUIT_clinical_response"]):
    for sig,col in [("S2","#347CA5"),("S1","#D19A28"),("Li-5","#444444")]:
        sub=df[(df["combination"]==key)&(df["signature"]==sig)].set_index("model").reindex(models)
        x=np.arange(len(models))
        ax.plot(x,sub["or_drug"],marker="o",color=col,label=f"{sig} drug")
        ax.plot(x,sub["or_placebo"],marker="s",ls="--",color=col,alpha=0.6,label=f"{sig} placebo")
    ax.set_xticks(x,models); ax.set_yscale("log"); ax.axhline(1,color="grey",ls=":")
    ax.set_title(key); ax.set_ylabel("OR per SD")
axes[0].legend(fontsize=6)
fig.tight_layout()
fig.savefig(OUT/"Figure_model_progression.pdf"); fig.savefig(OUT/"Figure_model_progression.svg"); plt.close(fig)

# comprehensive forest: interactions across 16 sigs for M4 (one panel per combo)
fig,axes=plt.subplots(1,3,figsize=(12,6))
for ax,key in zip(axes,["UNIFI_mucosal_healing","UNIFI_clinical_remission","PURSUIT_clinical_response"]):
    sub=df[(df["combination"]==key)&(df["model"]=="M4")].set_index("signature").reindex(SIGNATURES)
    y=np.arange(len(SIGNATURES))
    ax.errorbar(sub["or_interaction"],y,xerr=[sub["or_interaction"]-sub["ci_low_interaction"],sub["ci_high_interaction"]-sub["or_interaction"]],fmt="o",color="#444444",ms=3)
    ax.axvline(1,color="grey",ls=":"); ax.set_xscale("log"); ax.set_yticks(y,SIGNATURES,fontsize=6)
    ax.set_title(f"{key} M4 interaction")
fig.tight_layout()
fig.savefig(OUT/"Figure_comprehensive_adjustment.pdf"); fig.savefig(OUT/"Figure_comprehensive_adjustment.svg"); plt.close(fig)

# methods/legend files
(OUT/"figure_legends.md").write_text("# Figure legends\nStep 5C M0-M4 adjustment. OR per SD whole-cohort. Placebo reference.\n")
(OUT/"statistical_methods.md").write_text("# Statistical methods\nM0-M4 as specified; ML logistic; BH within combination x model.\n")
(OUT/"analysis_report.md").write_text(
    f"# Analysis report\nPhase 2, Step 5C: {len(df)} models (3 combinations x 16 signatures x 5 models M0-M4); {int(df['converged'].sum())}/{len(df)} converged.\n"
)
say(f"rows {len(df)} converged {int(df['converged'].sum())}/{len(df)}")
(OUT/"run_log.txt").write_text("\n".join(LOG)+"\n")
print("written",OUT)
