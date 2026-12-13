"""Fit the frozen individual-gene universe and export manuscript panels.

Run from project1a: .venv/bin/python -I manuscript_restructure/phase5_step10/build_step10.py
"""
from itertools import product
from pathlib import Path
import runpy
import warnings
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linprog
import statsmodels.api as sm

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))
MEMBERSHIPS = ("S1","S2","S3","Li-5","OSM","OSMR")
ORDER = ("S2","S1","S3","Li-5","OSM","OSMR")
TRIALS = {"UNIFI":"GPL13158","PURSUIT":"GPL13158","ACT1":"GPL570"}
ENDPOINTS = {"UNIFI_mucosal_healing":"outcome","UNIFI_clinical_remission":"outcome2",
             "PURSUIT_clinical_response":"outcome","ACT1_clinical_response":"outcome"}
MODELS = ("M0","M1","M2","M3","M4")
ARMS = ("drug","placebo","interaction")
COLOUR = {"drug":"#347CA5","placebo":"#D19A28","interaction":"#444444"}
COUNTS = ("n","events","n_drug","events_drug","n_placebo","events_placebo")
Z95 = 1.959963985
TOL = 1e-8


def freeze_gene_universe():
    membership = pd.read_csv(MR/"phase3_step6a/verified_gene_membership.csv")
    definitions = {}
    for name in (*MEMBERSHIPS,"INFL_NOFIB"):
        rows = membership.loc[membership.signature.eq(name)].sort_values("rank")
        assert len(rows) and rows.gene.is_unique and rows.weight_sign.eq(1).all()
        definitions[name] = rows.gene.tolist()
    assert definitions["INFL_NOFIB"]==AUDIT["INFL17"]
    genes = list(dict.fromkeys(g for signature in ORDER for g in definitions[signature]))
    inventory = pd.DataFrame([{"plot_order":i,"gene":gene,**{name:gene in definitions[name] for name in MEMBERSHIPS},
                               "signature_membership":";".join(name for name in MEMBERSHIPS if gene in definitions[name])}
                              for i,gene in enumerate(genes,1)])
    inventory.to_csv(OUT/"frozen_gene_inventory.csv",index=False)
    print(f"Froze {len(inventory)} genes before reading outcome values.")
    return inventory,definitions["INFL_NOFIB"]


def score_inputs(inventory,infl_genes):
    records, scores = [],{}
    for cohort,platform in TRIALS.items():
        meta = pd.read_csv(ROOT/f"data/{cohort}_samples.csv",index_col=0,usecols=[0,3])
        ids = meta.index[meta.arm.isin(["drug","placebo"])]
        assert ids.is_unique
        expr = pd.read_csv(ROOT/f"data/{cohort}_expr.csv.gz",index_col=0).loc[:,ids]
        assert expr.index.is_unique and np.isfinite(expr.to_numpy()).all()
        available = expr.loc[expr.index.intersection([*inventory.gene,*infl_genes])]
        mean, sd = available.mean(axis=1),available.std(axis=1,ddof=1)
        z = available.sub(mean,axis=0).div(sd.replace(0,np.nan),axis=0)
        genes = {}
        for row in inventory.itertuples():
            g = row.gene
            status = "Missing from locked expression" if g not in available.index else "Zero variance" if sd[g]==0 else "Scored"
            records.append(dict(cohort=cohort,platform=platform,plot_order=row.plot_order,gene=g,status=status,
                                n_baseline=len(ids),baseline_mean=mean.get(g,np.nan),baseline_sd=sd.get(g,np.nan)))
            if status=="Scored":
                genes[g] = z.loc[g]
        infl = z.loc[[g for g in infl_genes if g in z.index]].mean()
        scores[cohort] = pd.DataFrame(genes,index=ids)
        scores[cohort]["INFL_NOFIB"] = (infl-infl.mean())/infl.std(ddof=1)
        np.testing.assert_allclose(scores[cohort].mean(),0,atol=TOL)
        np.testing.assert_allclose(scores[cohort].std(ddof=1),1,atol=TOL)
    coverage=pd.DataFrame(records)
    coverage.to_csv(OUT/"gene_platform_coverage.csv",index=False)
    return scores,coverage


def diagnose_separation(design,y):
    margins=design*(2*y-1)[:,None]
    count=design.shape[1]
    result=linprog(np.zeros(count),A_ub=-np.vstack([margins,margins.sum(axis=0)]),
                   b_ub=np.r_[np.zeros(len(y)),-1],bounds=(None,None),method="highs")
    if result.status==2:
        return "None"
    if not result.success:
        return "Diagnostic failed"
    complete=linprog(np.zeros(count),A_ub=-margins,b_ub=-np.ones(len(y)),
                     bounds=(None,None),method="highs")
    return "Complete" if complete.success else "Quasi-complete" if complete.status==2 else "Diagnostic failed"


def fit(y,drug,gene,mayo,infl,model):
    design=np.column_stack([np.ones(len(y)),gene,drug,gene*drug,
                            *[mayo,mayo*drug,infl,infl*drug][:MODELS.index(model)]])
    assert np.isfinite(design).all()
    rank=np.linalg.matrix_rank(design)
    qc=dict(converged=False,design_rank=rank,n_terms=design.shape[1],condition_number=np.linalg.cond(design))
    if rank!=design.shape[1]:
        return None,None,{**qc,"status":"Rank deficient"}
    separation=diagnose_separation(design,y)
    qc["separation"]=separation
    if separation!="None":
        return None,None,{**qc,"status":f"{separation} separation" if separation!="Diagnostic failed" else separation}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result=sm.Logit(y,design).fit(disp=False,maxiter=200)
            beta=np.asarray(result.params)
            cov=np.asarray(result.cov_params())
    except (ValueError,np.linalg.LinAlgError,sm.tools.sm_exceptions.PerfectSeparationError) as error:
        return None,None,{**qc,"status":f"ML unavailable: {error}"}
    qc["fit_warnings"]=" | ".join(str(item.message) for item in caught)
    if not result.mle_retvals["converged"] or not np.isfinite(cov).all() or not np.isfinite(beta).all():
        return None,None,{**qc,"status":"No converged finite ML fit"}
    independent_beta,independent_cov=AUDIT["independent_logit_irls"](y,design)
    np.testing.assert_allclose(beta,independent_beta,atol=TOL,rtol=TOL)
    np.testing.assert_allclose(cov,independent_cov,atol=TOL,rtol=TOL)
    qc.update(converged=True,status="OK",iterations=result.mle_retvals["iterations"],
              information_condition_number=np.linalg.cond(-result.model.hessian(beta)),
              max_abs_score_equation=np.abs(result.model.score(beta)).max(),
              max_abs_beta_difference=np.abs(beta-independent_beta).max(),
              max_abs_covariance_difference=np.abs(cov-independent_cov).max())
    return beta,cov,qc


def contrasts(beta,cov,context,qc):
    for arm in ARMS:
        row={**context,"contrast":arm,"converged":qc["converged"],"status":qc["status"]}
        arms=("drug","placebo") if arm=="interaction" else (arm,)
        flags=[f"{label}: <10 events or non-events" for label in arms
               if min(context[f"events_{label}"],context[f"n_{label}"]-context[f"events_{label}"])<10]
        if beta is None:
            flags.append("Finite estimate unavailable")
        else:
            vector=np.zeros(len(beta))
            vector[1]=int(arm!="interaction")
            vector[3]=int(arm!="placebo")
            log_or=float(vector@beta)
            se=float(np.sqrt(vector@cov@vector))
            lower,upper=log_or-Z95*se,log_or+Z95*se
            if upper-lower>=np.log(10):
                flags.append("Upper/lower confidence limit ratio ≥ 10")
            if abs(log_or)>5:
                flags.append("|log OR| > 5")
            if qc["fit_warnings"]:
                flags.append("ML fit warning")
            row.update(log_or=log_or,se=se,odds_ratio=np.exp(log_or),
                       ci_low=np.exp(lower),ci_high=np.exp(upper),ci_width_log=upper-lower,
                       p_nominal=2*stats.norm.sf(abs(log_or/se)))
        row.update(precision_flag="; ".join(flags),flagged=bool(flags))
        yield row


def calculate(inventory,scores,coverage):
    previous=pd.read_csv(MR/"phase3_step6b/analytical_population.csv").set_index("combination")
    availability=coverage.set_index(["cohort","gene"]).status
    model_rows,estimate_rows=[],[]
    for combination,endpoint_col in ENDPOINTS.items():
        known=previous.loc[combination]
        cohort=known.cohort
        meta=pd.read_csv(ROOT/f"data/{cohort}_samples.csv",index_col=0).loc[scores[cohort].index]
        assert meta.index.is_unique and meta.patient.is_unique
        include=meta[endpoint_col].notna()
        if cohort!="ACT1":
            include &= meta.mayo.notna()
        mayo=((meta.mayo-meta.mayo.mean())/meta.mayo.std(ddof=1)).loc[include].to_numpy(float)
        y=meta.loc[include,endpoint_col].to_numpy(float)
        drug=meta.loc[include,"arm"].eq("drug").to_numpy(int)
        frame=scores[cohort].loc[include]
        assert set(y)=={0,1}
        context=dict(combination=combination,cohort=cohort,endpoint=known.endpoint,drug_label=known.drug_label,
                     n=len(y),events=int(y.sum()),n_drug=int(drug.sum()),events_drug=int(y[drug==1].sum()),
                     n_placebo=int((1-drug).sum()),events_placebo=int(y[drug==0].sum()))
        assert all(context[k]==known[k] for k in COUNTS)
        for row,model in product(inventory.itertuples(),MODELS[:1] if cohort=="ACT1" else MODELS):
            state=availability.loc[(cohort,row.gene)]
            case={**context,"gene":row.gene,"plot_order":row.plot_order,"model":model,"gene_availability":state}
            if state=="Scored":
                beta,cov,qc=fit(y,drug,frame[row.gene].to_numpy(float),mayo,frame.INFL_NOFIB.to_numpy(float),model)
            else:
                beta,cov,qc=None,None,dict(converged=False,status=state,separation="Not assessed")
            estimates=list(contrasts(beta,cov,case,qc))
            model_rows.append({**case,**qc,"n_flagged_contrasts":sum(e["flagged"] for e in estimates)})
            estimate_rows.extend(estimates)
    diagnostics,results=pd.DataFrame(model_rows),pd.DataFrame(estimate_rows)
    assert len(diagnostics)==16*len(inventory) and len(results)==3*len(diagnostics)
    results["q_bh"]=np.nan
    results["bh_family_n"]=0
    for _,family in results.groupby(["combination","model","contrast"]):
        valid=family.loc[family.p_nominal.notna()]
        if len(valid):
            q=stats.false_discovery_control(valid.p_nominal.to_numpy(),method="bh")
            np.testing.assert_allclose(q,AUDIT["bh_manual"](valid.p_nominal.to_numpy()),atol=TOL,rtol=0)
            results.loc[valid.index,"q_bh"]=q
        results.loc[family.index,"bh_family_n"]=len(valid)
    return results,diagnostics


def verify_osm(results):
    reference=pd.read_csv(MR/"phase3_step6b/comparative_outcome_models.csv")
    reference=reference.loc[reference.signature.isin(["OSM","OSMR"])].set_index(["combination","model","signature"])
    current=results.loc[results.gene.isin(["OSM","OSMR"])]
    fields={"log_or":"log_or","se":"se","odds_ratio":"or","ci_low":"ci_low","ci_high":"ci_high"}
    checks=[]
    for row in current.itertuples():
        prior=reference.loc[(row.combination,row.model,row.gene)]
        assert all(getattr(row,k)==prior[k] for k in COUNTS)
        compare={name:abs(getattr(row,name)-prior[f"{prefix}_{row.contrast}"]) for name,prefix in fields.items()}
        if row.contrast=="interaction":
            compare["p_nominal"]=abs(row.p_nominal-prior.p_interaction)
        assert row.converged and max(compare.values())<TOL
        checks.append(dict(combination=row.combination,model=row.model,gene=row.gene,contrast=row.contrast,
                           maximum_absolute_difference=max(compare.values()),n_statistics=len(compare)))
    assert len(checks)==96
    return pd.DataFrame(checks)


def validate_svg(filename, labels):
    ns="{http://www.w3.org/2000/svg}"
    root=ET.parse(filename)
    assert not root.findall(f".//{ns}image")
    elements={"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
    assert set(labels)<=elements


def forest(results,inventory):
    manifest=[]
    for kind,arms in (("arm_associations",ARMS[:2]),("interactions",ARMS[2:])):
        selected=results.loc[results.contrast.isin(arms)&results.model.isin(["M0","M4"])]
        low=min(1.,selected.ci_low.min())/1.12
        high=max(1.,selected.ci_high.max())*1.12
        min_exp,max_exp=int(np.ceil(np.log2(low))),int(np.floor(np.log2(high)))
        step=max(1,int(np.ceil((max_exp-min_exp)/8)))
        ticks=2.**np.arange(int(np.ceil(min_exp/step))*step,max_exp+1,step)
        for (combination,model),frame in selected.groupby(["combination","model"],sort=False):
            first=frame.iloc[0]
            fig,ax=plt.subplots(figsize=(7.1,14.4 if len(arms)==2 else 11.6))
            fig.subplots_adjust(left=.29,right=.961,top=.915,bottom=.064)
            ax.set(xscale="log",xlim=(low,high),yticks=[])
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value,_:f"{value:.4g}"))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.axvline(1,color="#777777",linestyle="--",linewidth=.65)
            ax.xaxis.grid(True,color="#e7e7e7",linewidth=.55)
            ax.set_axisbelow(True)
            ax.spines[["top","right","left"]].set_visible(False)
            axis_title="Odds ratio" if len(arms)==2 else "Treatment interaction (ratio of odds ratios)"
            ax.set_xlabel(f"{axis_title} per baseline gene SD with 95% CI",labelpad=7)
            lookup=frame.set_index(["gene","contrast"])
            transform=ax.get_yaxis_transform()
            for index,gene in enumerate(inventory.gene):
                origin=index*(1.84 if len(arms)==2 else 1.05)
                ax.text(-.22 if len(arms)==2 else -.035,origin+(.37 if len(arms)==2 else 0),gene,
                        transform=transform,ha="right",va="center",fontsize=7.15)
                for offset,arm in enumerate(arms):
                    y=origin+offset*.74
                    row=lookup.loc[(gene,arm)]
                    color=COLOUR[arm]
                    if len(arms)==2:
                        label=row.drug_label if arm=="drug" else "Placebo"
                        ax.text(-.025,y,label,transform=transform,ha="right",va="center",color=color,fontsize=6.4)
                    if not row.converged:
                        if offset==0:
                            ax.text(.99,y,row.status,transform=transform,ha="right",va="center",color="#666666",fontsize=6.2)
                        continue
                    ax.errorbar(row.odds_ratio,y,xerr=[[row.odds_ratio-row.ci_low],[row.ci_high-row.odds_ratio]],
                                color=color,fmt="o",ms=2.7,elinewidth=.7,markeredgewidth=.7,capsize=1.5)
                    if row.flagged:
                        ax.annotate("†",(row.ci_high,y),xytext=(2,0),textcoords="offset points",va="center",color=color,fontsize=6.5)
            ax.set_ylim(origin+(1.33 if len(arms)==2 else .65),-.6)
            fig.text(.055,.972,f"{first.cohort} · {first.endpoint}",fontsize=12,weight="bold",va="top")
            title="Active-treatment and placebo associations" if len(arms)==2 else "Treatment interaction estimates"
            fig.text(.055,.947,f"{model}  |  {title}  |  {first.events} events / {first.n} patients",fontsize=8.8,va="top")
            if frame.flagged.any():
                fig.text(.055,.022,"† Sparse outcomes, wide interval or other precision flag. See source table.",fontsize=7)
            stem=f"{combination.lower()}_individual_gene_{model.lower()}_{kind}"
            for ext in ("svg","pdf"):
                fig.savefig(OUT/f"{stem}.{ext}")
            plt.close(fig)
            validate_svg(OUT/f"{stem}.svg",inventory.gene)
            manifest.append(dict(panel=stem,combination=combination,model=model,kind=kind,
                                 contrasts=";".join(arms),axis_min=low,axis_max=high,source_table="gene_outcome_estimates.csv",
                                 secondary_source="frozen_gene_inventory.csv",svg=f"{stem}.svg",pdf=f"{stem}.pdf"))
    return manifest


def overview(inventory,coverage):
    fig,ax=plt.subplots(figsize=(6,11))
    fig.subplots_adjust(left=.20,right=.94,top=.90,bottom=.085)
    fields=[*MEMBERSHIPS,*TRIALS]
    xpositions=[0,1,2,3,4,5,7,8,9]
    avail=coverage.set_index(["cohort","gene"]).status
    for y,row in enumerate(inventory.itertuples()):
        for x,name in zip(xpositions,fields):
            if name in MEMBERSHIPS:
                if getattr(row,name.replace("-","_"),False) or bool(inventory.loc[y,name]):
                    ax.scatter(x,y,marker="s",s=18,color="#347CA5")
            else:
                state=avail.loc[(name,row.gene)]
                marker,color={"Scored":("o","#1baf7a"),"Missing from locked expression":("x","#666666"),"Zero variance":("D","#D19A28")}[state]
                ax.scatter(x,y,marker=marker,s=16,color=color,linewidth=.7)
    ax.set_xticks(xpositions,fields)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(inventory)),inventory.gene,fontsize=7.1)
    ax.tick_params(length=0,pad=4)
    ax.set(xlim=(-.5,9.5),ylim=(len(inventory)-.5,-.5))
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.yaxis.grid(color="#eeeeee",linewidth=.5)
    ax.axvline(6,color="#cccccc",linewidth=.6)
    fig.text(.055,.967,"Frozen gene membership and platform availability",fontsize=11.5,weight="bold",va="top")
    handles=[Line2D([],[],marker=m,color=c,ls="none",label=label) for m,c,label in
             (("s","#347CA5","Signature member"),("o","#1baf7a","Scored"),("x","#666666","Missing"),("D","#D19A28","Zero variance"))]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.025),ncol=4,frameon=False,fontsize=7.2)
    stem="individual_gene_signature_membership_and_platform_availability"
    for ext in ("svg","pdf"):
        fig.savefig(OUT/f"{stem}.{ext}")
    plt.close(fig)
    validate_svg(OUT/f"{stem}.svg",inventory.gene)
    return dict(panel=stem,combination="",model="",kind="membership_and_coverage",contrasts="",
                source_table="frozen_gene_inventory.csv",secondary_source="gene_platform_coverage.csv",
                svg=f"{stem}.svg",pdf=f"{stem}.pdf")


def main():
    inventory,infl=freeze_gene_universe()
    scores,coverage=score_inputs(inventory,infl)
    estimates,diagnostics=calculate(inventory,scores,coverage)
    checks=verify_osm(estimates)
    for name,table in (("gene_outcome_estimates",estimates),("model_diagnostics",diagnostics),("osm_osmr_step6b_concordance",checks)):
        table.to_csv(OUT/f"{name}.csv",index=False)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":.6,
                         "svg.fonttype":"none","pdf.fonttype":42,"savefig.facecolor":"white"})
    manifest=forest(pd.read_csv(OUT/"gene_outcome_estimates.csv"),inventory)
    manifest.append(overview(inventory,coverage))
    assert len(manifest)==15
    pd.DataFrame(manifest).to_csv(OUT/"figure_source_manifest.csv",index=False)
    print(coverage.groupby(["cohort","status"]).size().to_string())
    print(diagnostics.status.value_counts().to_string())
    print(f"{len(checks)} OSM/OSMR contrasts matched Step 6B, maximum difference {checks.maximum_absolute_difference.max():.3g}.")
    print(f"Saved {len(estimates)} contrast rows with diagnostics and {len(manifest)} standalone SVG/PDF panels.")


if __name__=="__main__":
    main()
