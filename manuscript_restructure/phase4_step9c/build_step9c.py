"""Build the treated-only UC longitudinal scoring, summaries, and editable panels."""
from pathlib import Path
import runpy
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import t

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
RAW = ROOT / "raw"
STEP9B = runpy.run_path(str(MR / "phase4_step9b/build_step9b.py"))
READ_META = STEP9B["AUDIT"]["read_geo_series_metadata"]
FEATURES = STEP9B["FEATURES"]
DATASETS = {
    "GSE73661 vedolizumab": {"accession":"GSE73661","platform":"GPL6244","drug":"Vedolizumab candidate sequences",
                            "visits":{"W6":27,"W12":13,"W52":19},"baseline":41,"endpoint":"Endoscopic healing"},
    "Tofacitinib bulk": {"accession":"GSE245890","platform":"GPL24676","drug":"Tofacitinib",
                         "visits":{"W24":13},"baseline":27,"endpoint":"Unavailable"},
    "Leuven UC": {"accession":"GSE16879","platform":"GPL570","drug":"Infliximab",
                   "visits":{"W4–6":24},"baseline":24,"endpoint":"Combined endoscopic and histological response"},
    "GSE73661 IFX": {"accession":"GSE73661","platform":"GPL6244","drug":"Infliximab",
                     "visits":{"W4–6":23},"baseline":23,"endpoint":"Endoscopic healing"},
}
SLUGS = {"GSE73661 vedolizumab":"gse73661_vedolizumab","Tofacitinib bulk":"gse245890_tofacitinib",
         "Leuven UC":"gse16879_infliximab","GSE73661 IFX":"gse73661_infliximab"}
LABELS = {"S2":"Inflammatory fibroblasts (S2)","S1":"Inflammatory fibroblasts (S1)","OSM":"OSM ligand",
          "OSMR":"OSMR receptor","OSM_AXIS":"Composite OSM-axis score","Fibroblast_identity_25":"Generic fibroblasts",
          "INFL_NOFIB":"Revised molecular inflammation","EPITHELIAL_DIFFERENTIATION":"Epithelial differentiation"}
SEQUENCES = {"vdz_plac":("#52514e","D"),"vdz_vdz4w":("#347CA5","o"),
             "vdz_vdz8w":("#1baf7a","^"),"vdz4w":("#D19A28","s")}
BLUE, GOLD = "#347CA5", "#D19A28"
TOL = 1e-10


def read_rna():
    path = RAW / "GSE245890"
    meta = READ_META(path / "GSE245890_series_matrix.txt.gz")
    original = pd.read_excel(path/"GSE245890_Normalized_counts.xlsx",sheet_name="geneCountsNormalized",index_col=0)
    original = original.loc[original.index.notna()].copy()
    original.index = original.index.astype(str)
    subject_time = meta.title.str.extract(r"(P\d+_W\d+)$",expand=False)
    assert subject_time.is_unique and subject_time.notna().all()
    assert set(original) - set(subject_time) == {"P38_W24.1"}
    assert set(subject_time) - set(original) == {"P39_W24"}
    assert (original >= 0).all().all() and np.isfinite(original.to_numpy(float)).all()
    # The deposited workbook has two columns for a single accession/visit. Match the historical handling.
    original["P38_W24"] = original[["P38_W24","P38_W24.1"]].mean(axis=1)
    original = original.drop(columns="P38_W24.1")
    repeated_symbols = int(original.index.duplicated().sum())
    counts = original.groupby(level=0,sort=False).sum()
    available = subject_time.loc[subject_time.isin(counts.columns)]
    counts = counts.loc[:,available.tolist()].set_axis(available.index,axis=1)
    return counts,meta,repeated_symbols


def cohort_metadata(dataset, meta):
    if dataset == "Tofacitinib bulk":
        keys = meta.title.str.extract(r"(P\d+)_(W\d+)$")
        return pd.DataFrame(dict(patient=keys[0],visit=keys[1],sequence="",outcome="Unavailable"),index=meta.index)
    if dataset == "Leuven UC":
        uc = meta.loc[meta.disease.eq("UC")]
        suffix = uc.title.str.extract(r"^(.*)_(before|after)T$")
        baseline = uc["before or after first infliximab treatment"].str.startswith("Before")
        assert suffix[1].eq("before").equals(baseline)
        return pd.DataFrame(dict(patient=suffix[0],visit=baseline.map({True:"W0",False:"W4–6"}),
                                 sequence="",outcome=uc["response to infliximab"].map({"Yes":"Favourable","No":"Unfavourable"})),
                            index=uc.index)
    sequence = meta["induction therapy_maintenance therapy"]
    sub = meta.loc[sequence.str.startswith("vdz") if dataset.endswith("vedolizumab") else sequence.eq("IFX")]
    visit = sub["week (w)"].replace({"W4_W6":"W4–6"})
    endo = pd.to_numeric(sub["mayo endoscopic subscore"],errors="raise")
    outcome = endo.le(1).map({True:"Favourable",False:"Unfavourable"}).where(visit.ne("W0"),"Baseline")
    return pd.DataFrame(dict(patient=sub["study individual number"],visit=visit,sequence=sequence.loc[sub.index],
                             outcome=outcome),index=sub.index)


def validate_pairs(dataset,spec,ledger,meta):
    data = ledger.loc[ledger.dataset.eq(dataset)&ledger.followup_visit.isin(spec["visits"])].copy()
    data.patient = data.patient.astype(str)
    assert data.followup_visit.value_counts().to_dict()==spec["visits"]
    assert data.n_baseline_samples.eq(1).all() and data.n_followup_samples.eq(1).all()
    assert not data.duplicated(["patient","followup_visit"]).any()
    pre = meta.loc[data.baseline_sample_ids]
    post = meta.loc[data.followup_sample_ids]
    assert pre.visit.eq("W0").all()
    np.testing.assert_array_equal(pre.patient.astype(str),data.patient)
    np.testing.assert_array_equal(post.patient.astype(str),data.patient)
    np.testing.assert_array_equal(post.visit,data.followup_visit)
    if dataset.startswith("GSE73661"):
        np.testing.assert_array_equal(post.sequence,data.sequence)
        np.testing.assert_array_equal(pre.sequence,data.sequence)
        np.testing.assert_array_equal(post.outcome,data.endoscopic_healing)
    elif dataset=="Leuven UC":
        np.testing.assert_array_equal(post.outcome,data.combined_endoscopic_histologic_response)
    else:
        assert post.outcome.eq("Unavailable").all()
    assert set(post.index).isdisjoint(pre.index)
    return data


def summarize(pairs):
    rows = []
    grouping = ["dataset","accession","visit","signature","display_name","endpoint"]
    for scope,keys,frame in (("Visit overall",[],pairs),
                             ("By outcome",["outcome"],pairs.loc[pairs.outcome.ne("Unavailable")]),
                             ("By treatment sequence",["sequence"],pairs.loc[pairs.dataset.eq("GSE73661 vedolizumab")])):
        for idx,group in frame.groupby([*grouping,*keys],sort=False):
            x = group.change
            n = len(group)
            assert group.patient.nunique()==n
            mean,sd = x.mean(),x.std(ddof=1)
            half = t.ppf(.975,n-1)*sd/np.sqrt(n) if n>1 else np.nan
            entry = dict(zip([*grouping,*keys],idx))
            entry.update(scope=scope,n_patients=n,mean_change=mean,sd_change=sd,
                         median_change=x.median(),q1_change=x.quantile(.25),q3_change=x.quantile(.75),
                         iqr_change=x.quantile(.75)-x.quantile(.25),change_ci_low=mean-half,change_ci_high=mean+half,
                         precision_flag="Singleton; no CI" if n==1 else "Descriptive interval; n < 5" if n<5 else "")
            for field in ("baseline_score","followup_score"):
                v = group[field]
                for label,result in {"mean":v.mean(),"sd":v.std(ddof=1),"median":v.median(),"q1":v.quantile(.25),
                                     "q3":v.quantile(.75),"iqr":v.quantile(.75)-v.quantile(.25)}.items():
                    entry[f"{field}_{label}"] = result
            rows.append(entry)
    return pd.DataFrame(rows)


def calculate():
    read_series,annot = STEP9B["load_legacy_functions"]()
    ledger = pd.read_csv(MR/"phase4_step9a/paired_sample_inventory.csv",dtype={"patient":str})
    membership = pd.read_csv(MR/"phase3_step6a/verified_gene_membership.csv")
    definitions = {}
    for feature in FEATURES:
        rows = membership.loc[membership.signature.eq(feature)].sort_values("rank")
        assert len(rows) and rows.gene.is_unique and rows.weight_sign.eq(1).all()
        definitions[feature] = rows.gene.tolist()
    geo = {}
    for a in ("GSE73661","GSE16879"):
        x,m = read_series(str(RAW/f"{a}_series_matrix.txt.gz"))
        geo[a] = (x,m,0)
    geo["GSE245890"] = read_rna()
    gene_sources, refs, audit, sample_rows, pairs, dispositions = [],[],[],[],[],[]
    for name,spec in DATASETS.items():
        accession = spec["accession"]
        raw,meta,duplicate_symbols = geo[accession]
        cohort = cohort_metadata(name,meta)
        baseline_ids = cohort.index[cohort.visit.eq("W0")]
        assert len(baseline_ids)==spec["baseline"] and cohort.loc[baseline_ids,"patient"].is_unique
        links = validate_pairs(name,spec,ledger,cohort)
        has_profile = links.baseline_sample_ids.isin(raw.columns) & links.followup_sample_ids.isin(raw.columns)
        for link,available in zip(links.itertuples(),has_profile):
            disposition = "Paired expression available"
            if not available:
                disposition = "Excluded: no matching follow-up expression column"
            elif name=="Tofacitinib bulk" and link.patient=="P38":
                disposition = "Included: averaged duplicate workbook columns labelled P38_W24; replicate identity unverified"
            dispositions.append(dict(dataset=name,patient=link.patient,visit=link.followup_visit,
                                     baseline_sample_id=link.baseline_sample_ids,followup_sample_id=link.followup_sample_ids,
                                     included=available,disposition=disposition))
        if name=="Tofacitinib bulk":
            assert links.loc[~has_profile,"patient"].tolist()==["P39"]
        else:
            assert has_profile.all()
        links = links.loc[has_profile]
        selected = baseline_ids.append(pd.Index(links.followup_sample_ids))
        assert selected.is_unique
        x = raw.loc[:,selected]
        if accession == "GSE245890":
            expr = np.log2(x+1)
            probes = None
            transform = "log2(normalized count + 1); summed duplicate gene symbols, averaged P38_W24 workbook columns"
        else:
            expr,probes,nonlog = STEP9B["recreate_probe_map"](x,annot(str(RAW/f'{spec["platform"]}.annot.gz')),baseline_ids)
            assert nonlog == (accession=="GSE16879")
            transform = ("GCOS scale then log2(max(value,16))" if nonlog else
                         "Deposited RMA log2 values used directly")
        fields = ["platform_id","data_processing","scan_protocol","extract_protocol_ch1","label_protocol_ch1",
                  "hyb_protocol","instrument_model","library_strategy","submission_date"]
        present_fields = [f for f in fields if f in meta]
        batch_fields = [f for f in meta if any(word in f.lower() for word in ("batch","plate","processing date","scan date"))]
        uniform = all(meta.loc[selected,f].nunique(dropna=False)==1
                      for f in present_fields if f!="submission_date")
        assert meta.loc[selected,"platform_id"].eq(spec["platform"]).all()
        for visit, sub in cohort.loc[selected].groupby("visit",sort=False):
            session = x.loc[:,sub.index].to_numpy(float)
            row = dict(dataset=name,accession=accession,visit=visit,n_arrays_or_profiles=len(sub),
                       reference_baseline_n=len(baseline_ids),platform=spec["platform"],
                       platform_transform=transform,probe_selection="Highest mean unambiguous probe on eligible baseline arrays" if probes is not None else "Exact normalized-count gene symbols",
                       raw_min=np.nanmin(session),raw_max=np.nanmax(session),
                       median_array_median=np.median(np.nanmedian(session,axis=0)),
                       fraction_below_floor_16=(session<16).mean() if accession=="GSE16879" else np.nan,
                       processing_batch_fields=";".join(batch_fields) or "None deposited",
                       duplicated_count_symbols_summed=duplicate_symbols,
                       comparability_status="Compatible recorded inputs" if uniform else "Hold: non-uniform processing protocol")
            row.update({field:" | ".join(sorted(meta.loc[sub.index,field].dropna().astype(str).unique()))
                        for field in present_fields})
            audit.append(row)
        if not uniform:
            print(f"{name}: held due to incompatible processing declarations.")
            continue
        scores,genes,signature = STEP9B["fit_reference"](expr,baseline_ids,definitions)
        genes["probe_id"] = genes.gene.map(probes) if probes is not None else ""
        for row in signature.itertuples():
            use = row.scored_genes.split(";")
            reference = expr.loc[use,baseline_ids].to_numpy(float)
            xvalues = expr.loc[use,selected].to_numpy(float)
            raw_z = ((xvalues-reference.mean(axis=1)[:,None])/reference.std(axis=1,ddof=1)[:,None]).mean(axis=0)
            n = len(baseline_ids)
            check = (raw_z-raw_z[:n].mean())/raw_z[:n].std(ddof=1)
            np.testing.assert_allclose(check,scores.loc[selected,row.signature],atol=TOL,rtol=0)
        np.testing.assert_allclose(scores.loc[baseline_ids].mean(),0,atol=TOL)
        np.testing.assert_allclose(scores.loc[baseline_ids].std(ddof=1),1,atol=TOL)
        gene_sources.append(genes.assign(dataset=name,accession=accession))
        refs.append(signature.assign(dataset=name,accession=accession))
        samples = cohort.loc[selected].join(scores)
        sample_rows.append(samples.rename_axis("sample_id").reset_index().assign(dataset=name,accession=accession))
        for link in links.itertuples():
            b,f = samples.loc[[link.baseline_sample_ids,link.followup_sample_ids]].itertuples()
            for feature in FEATURES:
                before,after = getattr(b,feature),getattr(f,feature)
                pairs.append(dict(dataset=name,accession=accession,patient=link.patient,visit=f.visit,
                                  baseline_sample_id=b.Index,followup_sample_id=f.Index,sequence=f.sequence,
                                  endpoint=spec["endpoint"],outcome=f.outcome,signature=feature,
                                  display_name=LABELS[feature],baseline_score=before,followup_score=after,change=after-before))
        print(f"{name}: {len(baseline_ids)} frozen baseline patients; {links.followup_visit.value_counts().to_dict()} analyzable pairs "
              f"from {spec['visits']} metadata pairs.")
    data = pd.DataFrame(pairs)
    assert not data.duplicated(["dataset","patient","visit","signature"]).any()
    return {"technical_processing_audit":pd.DataFrame(audit),"frozen_gene_reference":pd.concat(gene_sources,ignore_index=True),
            "frozen_signature_reference":pd.concat(refs,ignore_index=True),"sample_scores":pd.concat(sample_rows,ignore_index=True),
            "paired_patient_changes":data,"paired_change_summary":summarize(data),
            "pair_dispositions":pd.DataFrame(dispositions)}


def verify_plot_inputs(pairs,summary,scores):
    for (dataset,signature),rows in pairs.groupby(["dataset","signature"],sort=False):
        selected = scores.loc[scores.dataset.eq(dataset)].set_index("sample_id")
        for stage in ("baseline","followup"):
            mapped = selected.loc[rows[f"{stage}_sample_id"].to_numpy()]
            np.testing.assert_array_equal(mapped.patient.astype(str),rows.patient.astype(str))
            np.testing.assert_allclose(mapped[signature],rows[f"{stage}_score"],atol=TOL,rtol=0)
    np.testing.assert_allclose(pairs.followup_score-pairs.baseline_score,pairs.change,atol=TOL,rtol=0)
    for r in summary.itertuples():
        subset = pairs.loc[pairs.dataset.eq(r.dataset)&pairs.visit.eq(r.visit)&pairs.signature.eq(r.signature)]
        if r.scope=="By outcome":
            subset = subset.loc[subset.outcome.eq(r.outcome)]
        if r.scope=="By treatment sequence":
            subset = subset.loc[subset.sequence.eq(r.sequence)]
        n=len(subset)
        assert n==r.n_patients==subset.patient.nunique()
        np.testing.assert_allclose([r.mean_change,r.baseline_score_mean,r.followup_score_mean,
                                    r.baseline_score_sd,r.followup_score_sd],
                                   [subset.change.mean(),subset.baseline_score.mean(),subset.followup_score.mean(),
                                    subset.baseline_score.std(ddof=1),subset.followup_score.std(ddof=1)],atol=TOL,rtol=0,equal_nan=True)
        if n>1:
            ci=stats_interval(subset.change)
            np.testing.assert_allclose(ci,[r.change_ci_low,r.change_ci_high],atol=TOL,rtol=0)


def stats_interval(x):
    half=t.ppf(.975,len(x)-1)*x.std(ddof=1)/np.sqrt(len(x))
    return x.mean()-half,x.mean()+half


def figures(pairs,summary):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":.6,
                         "svg.fonttype":"none","pdf.fonttype":42,"savefig.facecolor":"white"})
    folder=OUT/"figures"
    folder.mkdir(exist_ok=True)
    records, plotted = [],[]
    for (dataset,visit), group in pairs.groupby(["dataset","visit"],sort=False):
        prefix=SLUGS[dataset]+("_week_4_to_6" if visit=="W4–6" else "_week_"+visit[1:])
        week=5 if visit=="W4–6" else int(visit[1:])
        subset=summary.loc[summary.dataset.eq(dataset)&summary.visit.eq(visit)]
        specs=[("paired_s2_trajectories","S2","Visit overall")]
        specs.extend(("molecular_change",feature,"By treatment sequence" if dataset.endswith("vedolizumab") else "Visit overall")
                     for feature in FEATURES)
        if group.outcome.ne("Unavailable").all():
            specs.extend(("change_by_outcome",feature,"By outcome") for feature in FEATURES)
        seq=group.drop_duplicates("patient").sequence.dropna().value_counts()
        seq_caption=" · ".join(f"{key} n={val}" for key,val in seq.items()) if dataset.endswith("vedolizumab") else ""
        for kind,feature,scope in specs:
            stem=f"{prefix}_{kind}" if kind=="paired_s2_trajectories" else f"{prefix}_{feature.lower()}_{kind}"
            panel=subset.loc[subset.signature.eq(feature)&subset.scope.eq(scope)]
            traces=group.loc[group.signature.eq(feature)]
            assert panel.n_patients.sum()==len(traces)
            fig,ax=plt.subplots(figsize=(4.8,4))
            fig.subplots_adjust(left=.16,right=.94,bottom=.15,top=.72 if seq_caption else .77)
            ax.spines[["top","right"]].set_visible(False)
            ax.set_axisbelow(True)
            ax.grid(axis="y",color="#e8e8e8",linewidth=.55)
            ax.axhline(0,color="#aaaaaa",linewidth=.7)
            ax.set(xlim=(-week*.09,week*1.1),xticks=[0,week],xlabel="Sampling week")
            if visit=="W4–6":
                ax.set_xticks([0,5],["0","4–6"])
            spaghetti=kind=="paired_s2_trajectories"
            ax.set_ylabel("Score (baseline-cohort SD)" if spaghetti else "Change (baseline-cohort SD)")
            if spaghetti:
                for r in traces.itertuples():
                    color=SEQUENCES[r.sequence][0] if dataset.endswith("vedolizumab") else BLUE
                    ax.plot([0,week],[r.baseline_score,r.followup_score],marker="o",ms=1.6,color=color,alpha=.27,lw=.6)
            handles=[]
            for row in panel.itertuples():
                if scope=="By treatment sequence":
                    label=row.sequence
                    color,marker=SEQUENCES[label]
                elif scope=="By outcome":
                    label=row.outcome
                    color,marker=(BLUE,"o") if label=="Favourable" else (GOLD,"s")
                else:
                    label="Paired mean"
                    color,marker=BLUE,"o"
                if spaghetti:
                    values=(row.baseline_score_mean,row.followup_score_mean)
                    def mean_ci(mu,sd):
                        half=t.ppf(.975,row.n_patients-1)*sd/np.sqrt(row.n_patients)
                        return mu-half,mu+half
                    intervals=(mean_ci(values[0],row.baseline_score_sd),mean_ci(values[1],row.followup_score_sd))
                else:
                    values=(0,row.mean_change)
                    intervals=((np.nan,np.nan),(row.change_ci_low,row.change_ci_high))
                ax.plot([0,week],values,color=color,marker=marker,lw=1.25,ms=4)
                for w,mu,(lo,hi) in zip((0,week),values,intervals):
                    if np.isfinite(lo):
                        ax.errorbar(w,mu,yerr=[[mu-lo],[hi-mu]],fmt="none",color=color,elinewidth=.9,capsize=2)
                    plotted.append(dict(panel=stem,dataset=dataset,visit=visit,signature=feature,
                                        scope=scope,series=label,n_patients=row.n_patients,week=w,
                                        mean=mu,ci_low=lo,ci_high=hi))
                mark="*" if row.n_patients==1 else ""
                handles.append(Line2D([],[],color=color,marker=marker,lw=1,ms=3,
                                      label=f"{label} (n = {row.n_patients}){mark}"))
            title={"Leuven UC":"GSE16879 · Infliximab","GSE73661 IFX":"GSE73661 · Infliximab",
                   "GSE73661 vedolizumab":"GSE73661 · Vedolizumab","Tofacitinib bulk":"GSE245890 · Tofacitinib"}[dataset]
            fig.text(.10,.962,f"{title} · {visit}",fontsize=10,weight="bold",va="top")
            fig.text(.10,.905,LABELS[feature],fontsize=8,va="top")
            fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.08,.88),ncol=2,frameon=False,
                       fontsize=7,handletextpad=.45,columnspacing=.9,labelspacing=.35)
            if seq_caption and scope!="By treatment sequence":
                fig.text(.10,.785,seq_caption,fontsize=7,va="top",color="#444444")
            if panel.n_patients.eq(1).any():
                fig.text(.10,.028,"* One paired patient; no interval.",fontsize=7,color="#444444")
            elif scope=="By outcome":
                fig.text(.10,.028,DATASETS[dataset]["endpoint"],fontsize=7,color="#444444")
            for ext in ("svg","pdf"):
                fig.savefig(folder/f"{stem}.{ext}")
            plt.close(fig)
            ns="{http://www.w3.org/2000/svg}"
            root=ET.parse(folder/f"{stem}.svg")
            assert not root.findall(f".//{ns}image")
            labels={"".join(node.itertext()).strip() for node in root.findall(f".//{ns}text")}
            assert {"Sampling week","4–6" if visit=="W4–6" else str(week)}<=labels
            records.append(dict(panel=stem,dataset=dataset,visit=visit,signature=feature,kind=kind,scope=scope,
                                mean_source="figure_mean_source_data.csv",individual_source="paired_patient_changes.csv" if spaghetti else "",
                                summary_source="paired_change_summary.csv",svg=f"figures/{stem}.svg",pdf=f"figures/{stem}.pdf"))
    return pd.DataFrame(records),pd.DataFrame(plotted)


def main():
    tables=calculate()
    for name,frame in tables.items():
        frame.to_csv(OUT/f"{name}.csv",index=False)
    pairs,summary,scores=[pd.read_csv(OUT/f"{name}.csv",dtype={"patient":str})
                          for name in ("paired_patient_changes","paired_change_summary","sample_scores")]
    verify_plot_inputs(pairs,summary,scores)
    manifest,source=figures(pairs,summary)
    manifest.to_csv(OUT/"figure_source_manifest.csv",index=False)
    source.to_csv(OUT/"figure_mean_source_data.csv",index=False)
    print(f"Verified {len(pairs)} patient/visit/signature changes and {len(summary)} descriptive summaries.")
    print(f"Exported {len(manifest)} standalone editable SVG/PDF panels.")


if __name__=="__main__":
    main()
