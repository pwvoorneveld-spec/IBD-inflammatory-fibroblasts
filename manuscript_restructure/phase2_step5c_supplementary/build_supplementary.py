"""Step 5C supplementary: historical inflammation + targeted joint models."""
from __future__ import annotations
import warnings
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
exec(open(ROOT/"manuscript_restructure/phase2_step5c/build_step5c_inflammation.py").read().split("# analytical population")[0])
INFL20 = ["S100A8","S100A9","LCN2","CXCL1","CXCL5","CXCL8","IL1B","MMP1","MMP3","MMP7","DUOX2","DUOXA2","REG1A","REG1B","REG4","DMBT1","SAA1","PI3","CHI3L1","TNIP3"]
# add 20-gene score to cohorts
for trial in ["UNIFI","PURSUIT"]:
    expr=pd.read_csv(ROOT/f"data/{trial}_expr.csv.gz",index_col=0)
    meta=cohorts[trial]
    expr=expr.loc[:, meta.index]
    z=expr.sub(expr.mean(axis=1),axis=0).div(expr.std(axis=1,ddof=1).replace(0,np.nan),axis=0)
    present=[g for g in INFL20 if g in z.index]
    raw=z.loc[present].mean(axis=0)
    meta["infl20"]=(raw-raw.mean())/raw.std(ddof=1)
    meta["infl20_std"]=meta["infl20"]  # already standardized

def fit_model(y, terms):
    # terms: dict of arrays
    names=list(terms.keys())
    design=np.column_stack([terms[n] for n in names])
    m=sm.Logit(y,design).fit(disp=0,maxiter=200)
    beta=np.asarray(m.params,float); cov=np.asarray(m.cov_params(),float); se=np.sqrt(np.diag(cov))
    return m,beta,cov,se,names

COMBOS=[("UNIFI_mucosal_healing","UNIFI","outcome"),("UNIFI_clinical_remission","UNIFI","outcome2")]
rows=[]
for key,trial,column in COMBOS:
    data=cohorts[trial]; subset=data[data[column].notna()&data["mayo"].notna()]
    y=subset[column].to_numpy(float); drug=(subset["arm"]=="drug").to_numpy(float)
    mayo=subset["mayo_std"].to_numpy(float); mayo_arm=mayo*drug
    s2=subset["S2"].to_numpy(float); s1=subset["S1"].to_numpy(float)
    infl17=subset["molecular_inflammation"].to_numpy(float); infl20=subset["infl20"].to_numpy(float)
    n=len(y); ev=int(y.sum())
    for fibname,fib in [("S2",s2),("S1",s1)]:
        for inflname,infl in [("infl17",infl17),("infl20",infl20)]:
            # Model A: inflammation only
            for model,inflarr in [("A",infl)]:
                terms={"const":np.ones(n),"infl":inflarr,"arm":drug,"infl_arm":inflarr*drug}
                m,beta,cov,se,names=fit_model(y,terms)
                bi=names.index("infl"); ii=names.index("infl_arm")
                b_p=beta[bi]; b_d=beta[bi]+beta[ii]; b_i=beta[ii]
                se_p=se[bi]; se_d=float(np.sqrt(cov[bi,bi]+cov[ii,ii]+2*cov[bi,ii])); se_i=se[ii]
                rows.append({"combination":key,"fibroblast":fibname,"inflammation":inflname,"model":"A",
                    "n":n,"events":ev,
                    "infl_or_placebo":float(np.exp(b_p)),"infl_ci_low_p":float(np.exp(b_p-1.959963985*se_p)),"infl_ci_high_p":float(np.exp(b_p+1.959963985*se_p)),
                    "infl_or_drug":float(np.exp(b_d)),"infl_ci_low_d":float(np.exp(b_d-1.959963985*se_d)),"infl_ci_high_d":float(np.exp(b_d+1.959963985*se_d)),
                    "infl_interaction_or":float(np.exp(b_i)),"infl_interaction_ci_low":float(np.exp(b_i-1.959963985*se_i)),"infl_interaction_ci_high":float(np.exp(b_i+1.959963985*se_i)),
                    "sig_or_placebo":np.nan,"sig_or_drug":np.nan,"sig_interaction_or":np.nan})
            # Model B: A + Mayo + Mayo:arm
            terms={"const":np.ones(n),"infl":infl,"arm":drug,"infl_arm":infl*drug,"mayo":mayo,"mayo_arm":mayo_arm}
            m,beta,cov,se,names=fit_model(y,terms)
            bi=names.index("infl"); ii=names.index("infl_arm")
            b_p=beta[bi]; b_d=beta[bi]+beta[ii]; b_i=beta[ii]
            se_p=se[bi]; se_d=float(np.sqrt(cov[bi,bi]+cov[ii,ii]+2*cov[bi,ii])); se_i=se[ii]
            rows.append({"combination":key,"fibroblast":fibname,"inflammation":inflname,"model":"B",
                "n":n,"events":ev,
                "infl_or_placebo":float(np.exp(b_p)),"infl_ci_low_p":float(np.exp(b_p-1.959963985*se_p)),"infl_ci_high_p":float(np.exp(b_p+1.959963985*se_p)),
                "infl_or_drug":float(np.exp(b_d)),"infl_ci_low_d":float(np.exp(b_d-1.959963985*se_d)),"infl_ci_high_d":float(np.exp(b_d+1.959963985*se_d)),
                "infl_interaction_or":float(np.exp(b_i)),"infl_interaction_ci_low":float(np.exp(b_i-1.959963985*se_i)),"infl_interaction_ci_high":float(np.exp(b_i+1.959963985*se_i)),
                "sig_or_placebo":np.nan,"sig_or_drug":np.nan,"sig_interaction_or":np.nan})
            # Model C: fibroblast M2 (reuse): outcome ~ fib + arm + fib:arm + Mayo + Mayo:arm
            terms={"const":np.ones(n),"sig":fib,"arm":drug,"sig_arm":fib*drug,"mayo":mayo,"mayo_arm":mayo_arm}
            m,beta,cov,se,names=fit_model(y,terms)
            si=names.index("sig"); sai=names.index("sig_arm")
            b_p=beta[si]; b_d=beta[si]+beta[sai]; b_i=beta[sai]
            se_p=se[si]; se_d=float(np.sqrt(cov[si,si]+cov[sai,sai]+2*cov[si,sai])); se_i=se[sai]
            rows.append({"combination":key,"fibroblast":fibname,"inflammation":inflname,"model":"C",
                "n":n,"events":ev,
                "infl_or_placebo":np.nan,"infl_ci_low_p":np.nan,"infl_ci_high_p":np.nan,
                "infl_or_drug":np.nan,"infl_ci_low_d":np.nan,"infl_ci_high_d":np.nan,
                "infl_interaction_or":np.nan,"infl_interaction_ci_low":np.nan,"infl_interaction_ci_high":np.nan,
                "sig_or_placebo":float(np.exp(b_p)),"sig_or_drug":float(np.exp(b_d)),"sig_interaction_or":float(np.exp(b_i)),
                "sig_ci_low_p":float(np.exp(b_p-1.959963985*se_p)),"sig_ci_high_p":float(np.exp(b_p+1.959963985*se_p)),
                "sig_ci_low_d":float(np.exp(b_d-1.959963985*se_d)),"sig_ci_high_d":float(np.exp(b_d+1.959963985*se_d)),
                "sig_interaction_ci_low":float(np.exp(b_i-1.959963985*se_i)),"sig_interaction_ci_high":float(np.exp(b_i+1.959963985*se_i))})
            # Model D: C + inflammation + inflammation:arm
            terms={"const":np.ones(n),"sig":fib,"arm":drug,"sig_arm":fib*drug,"mayo":mayo,"mayo_arm":mayo_arm,"infl":infl,"infl_arm":infl*drug}
            m,beta,cov,se,names=fit_model(y,terms)
            si=names.index("sig"); sai=names.index("sig_arm")
            bi=names.index("infl"); bai=names.index("infl_arm")
            # fibroblast
            b_p=beta[si]; b_d=beta[si]+beta[sai]; b_i=beta[sai]
            se_p=se[si]; se_d=float(np.sqrt(cov[si,si]+cov[sai,sai]+2*cov[si,sai])); se_i=se[sai]
            # inflammation
            ib_p=beta[bi]; ib_d=beta[bi]+beta[bai]; ib_i=beta[bai]
            ise_p=se[bi]; ise_d=float(np.sqrt(cov[bi,bi]+cov[bai,bai]+2*cov[bi,bai])); ise_i=se[bai]
            rows.append({"combination":key,"fibroblast":fibname,"inflammation":inflname,"model":"D",
                "n":n,"events":ev,
                "infl_or_placebo":float(np.exp(ib_p)),"infl_ci_low_p":float(np.exp(ib_p-1.959963985*ise_p)),"infl_ci_high_p":float(np.exp(ib_p+1.959963985*ise_p)),
                "infl_or_drug":float(np.exp(ib_d)),"infl_ci_low_d":float(np.exp(ib_d-1.959963985*ise_d)),"infl_ci_high_d":float(np.exp(ib_d+1.959963985*ise_d)),
                "infl_interaction_or":float(np.exp(ib_i)),"infl_interaction_ci_low":float(np.exp(ib_i-1.959963985*ise_i)),"infl_interaction_ci_high":float(np.exp(ib_i+1.959963985*ise_i)),
                "sig_or_placebo":float(np.exp(b_p)),"sig_or_drug":float(np.exp(b_d)),"sig_interaction_or":float(np.exp(b_i)),
                "sig_ci_low_p":float(np.exp(b_p-1.959963985*se_p)),"sig_ci_high_p":float(np.exp(b_p+1.959963985*se_p)),
                "sig_ci_low_d":float(np.exp(b_d-1.959963985*se_d)),"sig_ci_high_d":float(np.exp(b_d+1.959963985*se_d)),
                "sig_interaction_ci_low":float(np.exp(b_i-1.959963985*se_i)),"sig_interaction_ci_high":float(np.exp(b_i+1.959963985*se_i)),
                "cov_sig_infl_interaction":float(cov[sai,bai])})
# gene overlap
overlap_rows=[]
for fibname,genes in [("S2",SIGNATURE_GENES["S2"]),("S1",SIGNATURE_GENES["S1"])]:
    for inflname,inflgenes in [("infl17",INFL_GENES),("infl20",INFL20)]:
        inter=set(genes)&set(inflgenes)
        overlap_rows.append({"fibroblast":fibname,"inflammation":inflname,"n_fib":len(genes),"n_infl":len(inflgenes),"overlap":len(inter),"overlap_genes":",".join(sorted(inter))})
pd.DataFrame(overlap_rows).to_csv(OUT/"gene_overlap.csv",index=False)
# score correlations
corr_rows=[]
for trial in ["UNIFI","PURSUIT"]:
    for fibname in ["S2","S1"]:
        fib=cohorts[trial][fibname]
        for inflname,col in [("infl17","molecular_inflammation"),("infl20","infl20")]:
            corr_rows.append({"cohort":trial,"fibroblast":fibname,"inflammation":inflname,"spearman_rho":float(fib.corr(cohorts[trial][col],method="spearman"))})
pd.DataFrame(corr_rows).to_csv(OUT/"score_correlations.csv",index=False)
pd.DataFrame(rows).to_csv(OUT/"targeted_models_ABCD.csv",index=False)
# historical inflammation interaction from interaction_models_all
hist=pd.read_csv(ROOT/"results/interaction_models_all.csv")
hist=hist[(hist["score"]=="INFLAMMATION")&(hist["trial"]=="UNIFI")]
hist.to_csv(OUT/"historical_inflammation_interaction.csv",index=False)
print("done")
