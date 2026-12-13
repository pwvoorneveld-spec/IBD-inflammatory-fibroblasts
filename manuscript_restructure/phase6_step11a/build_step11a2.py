"""Reproduce the UC-only Oxford characterization and editable Step 11A.2 panels."""
from pathlib import Path
import xml.etree.ElementTree as ET

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
RAW = ROOT/"raw/GSE282122"
HIST = ROOT/"results/jak_stat_v1/agentC"
PROGRAMMES = ("S2","Fibroblast_identity_25")
PRETTY = {"S2":"S2 inflammatory fibroblasts","Fibroblast_identity_25":"Generic fibroblasts"}
GENES = ("OSM","OSMR")
IAF = "THY1pos FAPpos PDPNpos fibroblast"
KEYS = ["sample_id","state","major"]
BLUE, GOLD = "#347CA5","#D19A28"
TOL = 1e-10
POSITIVE = {1:"Remission",0:"Non-remission"}


def array(group,key):
    obj=group[key]
    if isinstance(obj,h5py.Group):
        values=obj["categories"][:].astype(str)
        codes=obj["codes"][:]
        out=np.full(len(codes),"",dtype=values.dtype)
        ok=codes>=0
        out[ok]=values[codes[ok]]
        return out
    return obj[:].astype(str)


def metadata():
    local=pd.read_csv(ROOT/"data/oxford/samples.csv").set_index("sample_id")
    original=pd.read_excel(RAW/"supp_table1.xlsx",sheet_name="Supp_Table_1B_SampleMetadataIBD").set_index("sample_id")
    clinical=pd.read_excel(RAW/"supp_table1.xlsx",sheet_name="Supp_Table_1A_iii_UCspecific")
    uc=local.loc[local.Disease.eq("UC")].copy()
    fields=["Patient","Disease","Site","Treatment","Inflammation","Batch"]
    assert uc.index.is_unique and original.index.is_unique
    pd.testing.assert_frame_equal(uc[fields],original.loc[uc.index,fields],check_dtype=False)
    endpoint=clinical.dropna(subset=["Patient","Remission"]).groupby("Patient").Remission.first()
    np.testing.assert_array_equal(uc.Patient.map(endpoint).map({"Remission":1,"Non_Remission":0}),uc.remission)
    uc["expression_candidate"]=uc.Treatment.eq("Pre")&uc.Inflammation.eq("Inflamed")&uc.Site.ne("Terminal_Ileum")
    return uc


def selected_obs(file,eligible):
    obs=file["obs"]
    samples=array(obs,"sample_id")
    positions=np.flatnonzero(np.isin(samples,eligible.index))
    cols=["Patient","Disease","Site","Treatment","Inflammation","Batch","final_analysis","major","bucket","cellbarcode"]
    result=pd.DataFrame({col:array(obs,col)[positions] for col in cols},index=positions)
    result["sample_id"]=samples[positions]
    assert set(result.sample_id)<=set(eligible.index)
    assert not result.duplicated(["sample_id","cellbarcode"]).any()
    assert result[["final_analysis","major","bucket"]].ne("").all().all()
    for col in ["Patient","Disease","Site","Treatment","Inflammation","Batch"]:
        np.testing.assert_array_equal(result[col],eligible.loc[result.sample_id,col].astype(str))
    return result


def higher_counts(path,obs,pop_fields,programme_genes,check_reuse=False,audit_all=False):
    """Read eligible CSR rows; select target genes and retain sums over the full library."""
    group=obs.groupby(pop_fields,sort=True)
    names=list(group.indices)
    labels=pd.MultiIndex.from_tuples(names,names=pop_fields)
    codes=group.ngroup().to_numpy()
    n=np.bincount(codes,minlength=len(names))
    count_cols=list(programme_genes)
    if check_reuse:
        count_cols.extend(GENES)
    summed=np.zeros((len(names),len(count_cols)),dtype=np.int64)
    detected=np.zeros((len(names),len(GENES)),dtype=np.int64)
    libraries=np.zeros(len(names),dtype=np.int64)
    audit_samples=sorted(obs.sample_id.unique())[:2]
    audit_groups=np.array([audit_all or key[0] in audit_samples for key in names])
    with h5py.File(path) as file:
        matrix=file["X"]
        assert matrix.attrs["encoding-type"]=="csr_matrix" and not len(file["layers"])
        symbols=array(file["var"],"gene_symbol")
        gene_ids=array(file["var"],"gene_id")
        assert len(symbols)==len(gene_ids)==matrix.attrs["shape"][1]
        assert pd.Index(gene_ids).is_unique
        header={g:int(np.sum(symbols==g)) for g in count_cols}
        assert all(header.values())
        if check_reuse:
            assert all(header[g]==1 for g in GENES)
        cmap=pd.Index(count_cols).get_indexer(symbols)
        ip=matrix["indptr"][:]
        positions=obs.index.to_numpy()
        # Read sequential CSR blocks. Discard out-of-scope cells before reductions.
        for start in range(0,len(ip)-1,16000):
            end=min(start+16000,len(ip)-1)
            lo,hi=np.searchsorted(positions,[start,end])
            if lo==hi:
                continue
            ptr=ip[start:end+1]-ip[start]
            row=np.repeat(np.arange(end-start),np.diff(ptr))
            val=matrix["data"][ip[start]:ip[end]]
            idx=matrix["indices"][ip[start]:ip[end]]
            rc=np.full(end-start,-1)
            rc[positions[lo:hi]-start]=codes[lo:hi]
            keep=rc[row]>=0
            loc=rc[row[keep]]
            val, idx=val[keep],idx[keep]
            assert np.isfinite(val).all() and (val>=0).all() and np.equal(val,np.floor(val)).all()
            values=val.astype(np.int64)
            libraries+=np.bincount(loc,weights=values,minlength=len(names)).astype(np.int64)
            mapped=cmap[idx]
            found=(mapped>=0)&((mapped<len(programme_genes))|audit_groups[loc])
            if check_reuse:
                for k,g in enumerate(GENES):
                    ok=(mapped==count_cols.index(g))&(values>0)&audit_groups[loc]
                    detected[:,k]+=np.bincount(loc[ok],minlength=len(names))
            np.add.at(summed,(loc[found],mapped[found]),values[found])
    out=pd.DataFrame(summed,index=labels,columns=count_cols).assign(n_cells=n,libsize=libraries)
    assert out.n_cells.sum()==len(obs) and out.libsize.gt(0).all()
    audits=pd.DataFrame({"gene":list(header),"n_exact_symbol_features":list(header.values()),
                         "matrix":path.name})
    if not check_reuse:
        return out.reset_index(),None,audits
    return out.reset_index(),pd.DataFrame(detected,index=labels,columns=GENES).reset_index(),audits


def verify_and_reuse(counts,detected,whole,obs):
    pb=pd.read_csv(HIST/"pb_taurus.csv.gz").set_index(KEYS)
    dt=pd.read_csv(HIST/"det_taurus.csv.gz").set_index(KEYS)
    idx=pd.MultiIndex.from_frame(counts[KEYS])
    assert pb.index.is_unique and dt.index.is_unique and idx.is_unique
    archive=pb.reindex(idx)
    archived_detection=dt.reindex(idx)
    compared=counts.set_index(KEYS)
    current_det=detected.set_index(KEYS)
    ok=pd.Series(True,index=idx)
    spot=idx.get_level_values("sample_id").isin(sorted(obs.sample_id.unique())[:2])
    for field in ("n_cells","libsize"):
        ok &= archive[field].eq(compared[field])
    for field in GENES:
        present=archive[field].notna()&archived_detection[field].notna()
        valid=archive[field].eq(compared[field])&archived_detection[field].eq(current_det[field])
        ok &= present & (~spot|valid)
    for field in ("n_cells","libsize"):
        ok &= archived_detection[field].eq(compared[field])
    if not ok.all():
        ids=set(idx[~ok].get_level_values("sample_id"))
        patch,patch_det,_=higher_counts(whole,obs.loc[obs.sample_id.isin(ids)],
                                       ["sample_id","final_analysis","major","bucket"],[],True,True)
        patch=patch.rename(columns={"final_analysis":"state"}).set_index(KEYS)
        patch_det=patch_det.rename(columns={"final_analysis":"state"}).set_index(KEYS)
        archive.loc[~ok,list(GENES)]=patch.loc[idx[~ok],list(GENES)].to_numpy()
        archived_detection.loc[~ok,list(GENES)]=patch_det.loc[idx[~ok],list(GENES)].to_numpy()
    use=archive[list(GENES)]
    detections=archived_detection[list(GENES)]
    out=compared[["n_cells","libsize"]].join(use).join(detections.add_suffix("_detected"))
    status=pd.DataFrame({"archive_reused":ok,"spot_check":spot,
                         "source":np.where(ok,"Archived TAURUS counts and detections","Selected H5AD count reconstruction")})
    return out.reset_index(),status.reset_index()


def aggregate(frame,label,patient_map,genes):
    frame=frame.assign(donor=frame.sample_id.map(patient_map))
    assert frame.donor.notna().all()
    g=frame.groupby(["donor",label],sort=True)
    n_biopsies=g.sample_id.nunique().rename("n_biopsies")
    result=g[["n_cells","libsize",*genes]].sum().join(n_biopsies).reset_index().rename(columns={label:"population"})
    return result


def set_eligibility(frame,threshold):
    frame=frame.copy()
    frame["min_cells"]=threshold
    frame["eligible"]=frame.n_cells.ge(threshold)
    frame["eligible_donors_in_population"]=frame.groupby("population").eligible.transform("sum")
    frame["display"]=frame.eligible & frame.eligible_donors_in_population.ge(3)
    return frame


def expression(eligible):
    membership=pd.read_csv(MR/"phase3_step6a/verified_gene_membership.csv")
    definitions={name:membership.loc[membership.signature.eq(name)].sort_values("rank").gene.tolist() for name in PROGRAMMES}
    assert [len(g) for g in definitions.values()]==[25,25]
    targets=list(dict.fromkeys(sum(definitions.values(),[])))
    whole=RAW/"TAURUS_all.h5ad"
    stromal=RAW/"fibperi_final.h5ad"
    with h5py.File(whole) as f, h5py.File(stromal) as g:
        w,s=selected_obs(f,eligible),selected_obs(g,eligible)
    assert set(w.sample_id)==set(eligible.index)
    joint=w.set_index(["sample_id","cellbarcode"])
    fine=s.set_index(["sample_id","cellbarcode"])
    assert fine.index.isin(joint.index).all()
    np.testing.assert_array_equal(fine.final_analysis,joint.loc[fine.index,"final_analysis"])
    print(f"Verified published cell labels: {len(eligible)} eligible biopsies, {eligible.Patient.nunique()} donors.")
    # Use the joint keys required by the historical TAURUS archive, with the original bucket retained.
    full,det,wcoverage=higher_counts(whole,w,[*KEYS[:1],"final_analysis","major","bucket"],targets,True)
    full=full.rename(columns={"final_analysis":"state"})
    det=det.rename(columns={"final_analysis":"state"})
    # Historical archive aggregates sample, state and major. Confirm the bucket does not subdivide a key.
    assert not full.duplicated(KEYS).any() and not det.duplicated(KEYS).any()
    lig,reuse=verify_and_reuse(full.drop(columns="bucket"),det.drop(columns="bucket"),whole,w)
    reuse["donor"]=reuse.sample_id.map(eligible.Patient)
    print(f"Reused historical OSM/OSMR for {reuse.archive_reused.sum()}/{len(reuse)} eligible biopsy-population units.")
    sub,_,fcoverage=higher_counts(stromal,s,["sample_id","final_analysis"],targets)
    broad=set_eligibility(aggregate(full,"bucket",eligible.Patient,targets),50).assign(level="Broad lineage")
    fine_values=set_eligibility(aggregate(sub,"final_analysis",eligible.Patient,targets),20).assign(level="Published fibroblast/perivascular state")
    coarse=set_eligibility(aggregate(lig,"major",eligible.Patient,[*GENES,*(g+"_detected" for g in GENES)]),50)
    ref=np.log2(broad.loc[broad.eligible,targets].div(broad.loc[broad.eligible,"libsize"],axis=0)*1e6+1)
    mu,sd=ref.mean(),ref.std(ddof=1)
    assert sd.notna().all()
    gene_sources=[]
    for name in PROGRAMMES:
        for i,g in enumerate(definitions[name],1):
            gene_sources.append(dict(programme=name,rank=i,gene=g,scored=sd[g]>0,
                                     reference_mean_log2cpm=mu[g],reference_sd_log2cpm=sd[g],
                                     broad_reference_n=len(ref)))
    units=pd.concat([broad,fine_values],ignore_index=True)
    z=np.log2(units[targets].div(units.libsize,axis=0)*1e6+1).sub(mu).div(sd.replace(0,np.nan))
    programmes=[]
    for name,genes in definitions.items():
        scored=[g for g in genes if sd[g]>0]
        col=units.drop(columns=targets).assign(programme=name,n_genes_defined=len(genes),n_genes_scored=len(scored),
                                              score=z[scored].mean(axis=1).where(units.eligible))
        programmes.append(col)
    ligand=[]
    for gene in GENES:
        v=coarse.copy()
        total=v.groupby("donor")[gene].transform("sum")
        v["gene"]=gene
        v["transcript_count"]=v[gene]
        v["detecting_cells"]=v[gene+"_detected"]
        v["donor_gene_transcripts"]=total
        v["log2_cpm_plus_1"]=np.log2(1+v.transcript_count/v.libsize*1e6)
        v["detectable_fraction"]=v.detecting_cells/v.n_cells
        v["contribution_fraction"]=v.transcript_count/total.replace(0,np.nan)
        assert v.detectable_fraction.between(0,1).all()
        np.testing.assert_allclose(v.loc[total.gt(0)].groupby("donor").contribution_fraction.sum(),1,atol=TOL)
        ligand.append(v.drop(columns=[*GENES,*(g+"_detected" for g in GENES)]))
    samples=w.groupby("sample_id").size().rename("allcell_h5ad_cells").to_frame().join(s.groupby("sample_id").size().rename("fibperi_h5ad_cells"))
    return dict(oxford_eligible_expression_samples=eligible.join(samples).reset_index(),
                gene_scoring_reference=pd.DataFrame(gene_sources),h5ad_feature_coverage=pd.concat([wcoverage,fcoverage],ignore_index=True),
                oxford_programme_expression=pd.concat(programmes,ignore_index=True),
                donor_state_eligibility=units.drop(columns=targets),
                oxford_osm_osmr_distribution=pd.concat(ligand,ignore_index=True),
                taurus_archive_reuse_audit=reuse)


def longitudinal(uc):
    history=pd.read_csv(ROOT/"results/adalimumab_longitudinal.csv").query("disease=='UC'").copy()
    assert not history.duplicated(["Patient","Site","time"]).any()
    ledger=pd.read_csv(MR/"phase4_step9a/paired_sample_inventory.csv")
    kept=ledger.loc[ledger.dataset.eq("Oxford UC") & ledger.site_status.eq("Same recorded location") &
                    ledger.followup_site.ne("Terminal_Ileum") & ledger.composite_remission.notna()]
    assert len(kept)==41 and kept.patient.nunique()==19
    assert set(zip(history.Patient,history.Site))==set(zip(kept.patient,kept.followup_site))
    # Reconstruct the historical first-ID choice for sites with repeat biopsies.
    lookup={ (r.patient,r.followup_site,t): ids.split(";")[0] for r in kept.itertuples()
            for t,ids in (("Pre",r.baseline_sample_ids),("Post",r.followup_sample_ids))}
    history["sample_id"]=[lookup[(r.Patient,r.Site,r.time)] for r in history.itertuples()]
    local=uc.loc[history.sample_id]
    np.testing.assert_array_equal(history.Patient,local.Patient)
    np.testing.assert_array_equal(history.Site,local.Site)
    np.testing.assert_array_equal(history.time,local.Treatment)
    np.testing.assert_array_equal(history.remission,local.remission)
    np.testing.assert_array_equal(history.n_fib,local.n_fibroblasts)
    np.testing.assert_array_equal(history.n_iaf,local["n_"+IAF.replace(" ","_")].fillna(0))
    assert history.n_fib.gt(0).all() and history.n_iaf.le(history.n_fib).all()
    np.testing.assert_allclose(history.IAF_pct_fib,100*history.n_iaf/history.n_fib,atol=TOL,rtol=0)
    by=history.groupby(["Patient","time","remission"],as_index=False).agg(n_sites=("Site","size"),
          n_iaf=("n_iaf","sum"),n_fib=("n_fib","sum"),site_ids=("Site",lambda x:";".join(sorted(x))))
    by["fraction_percent"]=100*by.n_iaf/by.n_fib
    by["outcome"]=by.remission.map(POSITIVE)
    pre,post=(by.loc[by.time.eq(visit)].set_index("Patient") for visit in ("Pre","Post"))
    assert pre.site_ids.equals(post.site_ids) and pre.outcome.equals(post.outcome)
    wide=pre[["outcome","n_sites","site_ids"]].assign(pre_percent=pre.fraction_percent,post_percent=post.fraction_percent,
            change_percentage_points=post.fraction_percent-pre.fraction_percent).reset_index()
    assert wide.outcome.value_counts().to_dict()=={"Non-remission":13,"Remission":6}
    return dict(oxford_matched_site_counts=history,oxford_patient_iaf_fractions=by,
                oxford_paired_fraction_changes=wide)


def historical(uc):
    directory=ROOT/"results/oxford_symmetric_posthoc_v1"
    gene_log=pd.read_csv(directory/"genes_used_POSTHOC.csv").query("disease=='UC'")
    flow=pd.read_csv(directory/"flow_POSTHOC.csv").query("disease=='UC' and step=='b/c: patients with >=1 matched pair (primary)'")
    archive=[]
    coverage=[]
    for file_kind,comp in (("allcells","all cells"),("stromal","stromal")):
        path=directory/f"patients_change_UC_{file_kind}_POSTHOC.csv"
        archived=pd.read_csv(path)
        # Reconstruct the historical patient/site eligibility from recorded denominators.
        counts=pd.read_csv(ROOT/f"data/oxford_posthoc/{file_kind}_pseudobulk.csv.gz",index_col=0)
        metadata=uc.copy()
        if file_kind=="allcells":
            count_column="_n_cells"
        else:
            count_column="_n_fib"
        if count_column not in counts:
            count_column="_n_cells" if "_n_cells" in counts else "_n_fibroblasts"
        if count_column not in counts:
            raise ValueError(f"No historical count denominator for {file_kind}: {list(counts.columns[-5:])}")
        subset=metadata.loc[metadata.index.isin(counts.index)&metadata.Site.ne("Terminal_Ileum")&metadata.remission.notna()]
        threshold=500 if file_kind=="allcells" else 50
        subset=subset.loc[counts.loc[subset.index,count_column].ge(threshold)]
        pre=subset.loc[subset.Treatment.eq("Pre")&subset.Inflammation.eq("Inflamed")]
        post=subset.loc[subset.Treatment.eq("Post")]
        sites=set(zip(pre.Patient,pre.Site))&set(zip(post.Patient,post.Site))
        expected=pd.Series({(patient,site): len(pre.loc[pre.Patient.eq(patient)&pre.Site.eq(site)])*
                            len(post.loc[post.Patient.eq(patient)&post.Site.eq(site)]) for patient,site in sites}).groupby(level=0).sum()
        assert set(expected.index)==set(archived.Patient)
        np.testing.assert_array_equal(expected.loc[archived.Patient],archived.n_pairs)
        np.testing.assert_array_equal(archived.remission,uc.groupby("Patient").remission.first().loc[archived.Patient])
        assert gene_log.loc[gene_log.compartment.eq(comp),"genes_OSM_AXIS"].item()==6
        assert flow.loc[flow.compartment.eq(comp),"n"].item()==len(archived)
        for patient,site in sorted(sites):
            coverage.append(dict(compartment=comp,Patient=patient,site=site,minimum_cells_per_biopsy=threshold,
                                 pre_sample_ids=";".join(pre.loc[pre.Patient.eq(patient)&pre.Site.eq(site)].index),
                                 post_sample_ids=";".join(post.loc[post.Patient.eq(patient)&post.Site.eq(site)].index)))
        selected=archived[["Patient","remission","n_pairs","base_OSM_AXIS","d_OSM_AXIS"]].copy()
        selected["outcome"]=selected.remission.map(POSITIVE)
        selected["post_OSM_AXIS"]=selected.base_OSM_AXIS+selected.d_OSM_AXIS
        archive.append(selected.assign(compartment=comp,source=path.relative_to(ROOT).as_posix()))
    return dict(historical_osm_axis_paired_expression=pd.concat(archive,ignore_index=True),
                historical_osm_axis_matched_sites=pd.DataFrame(coverage))


def partition_summary(data,groups,value):
    rows=[]
    for key,sub in data.groupby(groups,sort=False):
        x=sub[value].dropna()
        row=dict(zip(groups,key if isinstance(key,tuple) else (key,)))
        row.setdefault("measure",value)
        row.update(n_donors=len(x),median=x.median(),q1=x.quantile(.25),q3=x.quantile(.75))
        rows.append(row)
    return pd.DataFrame(rows)


def summarize(tables,uc):
    programmes=tables["oxford_programme_expression"]
    distribution=tables["oxford_osm_osmr_distribution"]
    fractions=tables["oxford_paired_fraction_changes"]
    hist=tables["historical_osm_axis_paired_expression"]
    long=fractions.melt(id_vars=["Patient","outcome"],value_vars=["pre_percent","post_percent","change_percentage_points"],
                        var_name="measure",value_name="value")
    frac_summary=partition_summary(long,["outcome","measure"],"value").rename(columns={"n_donors":"n_patients"})
    out=[dict(analysis="Oxford linked UC metadata",n_patients=uc.Patient.nunique(),n_biopsies=len(uc)),
         dict(analysis="Pre-treatment inflamed UC colon/rectum expression",n_patients=uc.loc[uc.expression_candidate,"Patient"].nunique(),
              n_biopsies=uc.expression_candidate.sum()),
         dict(analysis="Matched site IAF fraction, any inflammation",n_patients=fractions.Patient.nunique(),
              n_biopsies=len(tables["oxford_matched_site_counts"])) ]
    for (comp,outcome),sub in hist.groupby(["compartment","outcome"]):
        out.append(dict(analysis=f"Historical baseline-inflamed expression, {comp}, {outcome}",
                        n_patients=sub.Patient.nunique(),n_sites=sub.n_pairs.sum()))
    tables.update(analytical_sample_flow=pd.DataFrame(out),
                  programme_expression_summary=partition_summary(programmes.loc[programmes.eligible],["level","programme","population"],"score"),
                  osm_osmr_distribution_summary=pd.concat([partition_summary(distribution.loc[distribution.eligible],["gene","population"],v)
                                      for v in ("log2_cpm_plus_1","detectable_fraction","contribution_fraction")],ignore_index=True),
                  oxford_paired_fraction_summary=frac_summary,
                  historical_osm_axis_summary=partition_summary(hist,["compartment","outcome"],"d_OSM_AXIS"))


def fig_setup():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":.6,
                         "svg.fonttype":"none","pdf.fonttype":42,"savefig.facecolor":"white"})


def save_panel(fig,stem,tokens):
    for extension in ("svg","pdf"):
        fig.savefig(OUT/f"{stem}.{extension}")
    plt.close(fig)
    ns="{http://www.w3.org/2000/svg}"
    root=ET.parse(OUT/f"{stem}.svg")
    assert not root.findall(f".//{ns}image")
    elements={"".join(el.itertext()).strip() for el in root.findall(f".//{ns}text")}
    assert set(tokens)<=elements


def distribution_panel(data,summary,column,title,xlabel,stem,colour):
    data=data.dropna(subset=[column]).copy()
    levels=sorted(data.population.unique())
    fig,ax=plt.subplots(figsize=(8, max(3.2,len(levels)*.30+1.6)))
    fig.subplots_adjust(left=.45,right=.96,bottom=.17 if len(levels)<9 else .10,top=.88 if len(levels)<9 else .94)
    names=[]
    for i,level in enumerate(levels):
        v=data.loc[data.population.eq(level)].sort_values("donor")
        assert v.donor.is_unique
        expected=summary.loc[summary.population.eq(level)].iloc[0]
        np.testing.assert_allclose([v[column].median(),v[column].quantile(.25),v[column].quantile(.75)],
                                   [expected["median"],expected.q1,expected.q3],atol=TOL,rtol=0)
        assert len(v)==expected.n_donors
        jitter=np.linspace(-.19,.19,len(v))
        ax.scatter(v[column],i+jitter,s=10,color=colour,alpha=.64,linewidth=0,zorder=3)
        ax.plot([expected.q1,expected.q3],[i,i],color="#333333",linewidth=1.2,zorder=4)
        ax.scatter([expected["median"]],[i],marker="D",s=13,color="white",edgecolor="#333333",linewidth=.7,zorder=5)
        names.append(f"{level.replace('_',' ')} (n = {len(v)})")
    ax.set_yticks(range(len(names)),names,fontsize=7.1)
    ax.set_ylim(len(names)-.48,-.52)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y",length=0,pad=4)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.grid(axis="x",linewidth=.55,color="#e7e7e7")
    ax.set_axisbelow(True)
    fig.text(.055,.972,title,size=11,weight="bold",va="top")
    save_panel(fig,stem,[xlabel,*names])


def plot_all(tables):
    fig_setup()
    manifest=[]
    programme=tables["oxford_programme_expression"]
    ps=tables["programme_expression_summary"]
    for (level,name),group in programme.loc[programme.display].groupby(["level","programme"],sort=False):
        token="broad_lineages" if level=="Broad lineage" else "published_fibroblast_states"
        stem=f"oxford_uc_pretreatment_{name.lower()}_{token}"
        sm=ps.loc[ps.level.eq(level)&ps.programme.eq(name)]
        distribution_panel(group,sm,"score",f"Oxford UC pre-treatment · {PRETTY[name]}",
                           "Programme score (mean gene z)",stem,BLUE if name=="S2" else GOLD)
        manifest.append((stem,"Main cellular context",f"{level}; {name}; display=True","oxford_programme_expression.csv","programme_expression_summary.csv"))
    values=tables["oxford_osm_osmr_distribution"]
    gs=tables["osm_osmr_distribution_summary"]
    axes={"log2_cpm_plus_1":"Pseudobulk expression · log₂(CPM + 1)",
          "detectable_fraction":"Fraction of population cells with detected transcript",
          "contribution_fraction":"Fraction of donor gene transcripts from population"}
    for gene,label in (("OSM","OSM ligand"),("OSMR","OSMR receptor")):
        subset=values.loc[values.display&values.gene.eq(gene)]
        for field,xlabel in axes.items():
            stem=f"oxford_uc_pretreatment_{gene.lower()}_{field}"
            sm=gs.loc[gs.gene.eq(gene)&gs.measure.eq(field)]
            distribution_panel(subset,sm,field,f"Oxford UC pre-treatment · {label}",xlabel,stem,BLUE if gene=="OSM" else GOLD)
            manifest.append((stem,"Main cellular context",f"gene={gene}; measure={field}; display=True",
                             "oxford_osm_osmr_distribution.csv","osm_osmr_distribution_summary.csv"))

    dates=tables["oxford_paired_fraction_changes"]
    counts=tables["oxford_paired_fraction_summary"]
    max_value=dates[["pre_percent","post_percent"]].max().max()+2
    for outcome,col in (("Remission",BLUE),("Non-remission",GOLD)):
        sub=dates.loc[dates.outcome.eq(outcome)].sort_values("Patient")
        fig,ax=plt.subplots(figsize=(4.5,3.8))
        fig.subplots_adjust(left=.17,right=.94,bottom=.15,top=.82)
        for row in sub.itertuples():
            ax.plot([0,1],[row.pre_percent,row.post_percent],marker="o",ms=3,color=col,lw=.75,alpha=.55)
        middle=[]
        for i,k in enumerate(("pre_percent","post_percent")):
            r=counts.loc[counts.outcome.eq(outcome)&counts.measure.eq(k)].iloc[0]
            assert len(sub)==r.n_patients
            np.testing.assert_allclose([sub[k].median(),sub[k].quantile(.25),sub[k].quantile(.75)],
                                       [r["median"],r.q1,r.q3],atol=TOL,rtol=0)
            middle.append(r["median"])
            ax.errorbar(i,r["median"],yerr=[[r["median"]-r.q1],[r.q3-r["median"]]],fmt="D",
                        color="#222222",markerfacecolor="white",capsize=4,linewidth=1.15,zorder=5)
        ax.plot([0,1],middle,color="#222222",lw=1.1,zorder=4)
        ax.set(xlim=(-.28,1.28),ylim=(-.5,max_value),xticks=[0,1],xticklabels=["Pre-treatment","Post-treatment"],
               ylabel="Inflammatory fibroblasts (% of fibroblasts)")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color="#e8e8e8",linewidth=.55)
        fig.text(.08,.955,"Oxford UC · Matched-site inflammatory fibroblasts",size=10,weight="bold",va="top")
        fig.text(.08,.895,f"{outcome} (n = {len(sub)})",size=8,va="top")
        stem=f"oxford_uc_paired_iaf_fraction_{outcome.lower()}"
        save_panel(fig,stem,["Pre-treatment","Post-treatment",f"{outcome} (n = {len(sub)})"])
        manifest.append((stem,"Main longitudinal context",f"outcome={outcome}",
                         "oxford_paired_fraction_changes.csv","oxford_paired_fraction_summary.csv"))

    hist=tables["historical_osm_axis_paired_expression"]
    hs=tables["historical_osm_axis_summary"]
    for comp,group in hist.groupby("compartment",sort=False):
        stem=f"oxford_uc_historical_osm_axis_change_{comp.replace(' ','_')}"
        view=group.rename(columns={"outcome":"population","Patient":"donor"})
        sm=hs.loc[hs.compartment.eq(comp)].rename(columns={"outcome":"population"})
        distribution_panel(view,sm,"d_OSM_AXIS",f"Oxford UC · Historical OSM-axis change, {comp}",
                           "Post − pre OSM-axis score (mean gene z)",stem,BLUE)
        manifest.append((stem,"Supplementary historical post hoc",f"compartment={comp}",
                         "historical_osm_axis_paired_expression.csv","historical_osm_axis_summary.csv"))
    result=pd.DataFrame(manifest,columns=["panel","tier","selection","point_source","summary_source"])
    result["svg"]=result.panel+".svg"
    result["pdf"]=result.panel+".pdf"
    assert len(result)==14
    return result


def main():
    uc=metadata()
    tables=expression(uc.loc[uc.expression_candidate])
    tables.update(longitudinal(uc))
    tables.update(historical(uc))
    summarize(tables,uc)
    used=tables["oxford_matched_site_counts"].sample_id
    tables["oxford_uc_population"]=uc[["Patient","Site","Treatment","Inflammation","remission","expression_candidate"]].assign(
        in_historical_matched_abundance=uc.index.isin(used)).reset_index()
    for name,table in tables.items():
        table.to_csv(OUT/f"{name}.csv",index=False)
    reloaded={name:pd.read_csv(OUT/f"{name}.csv") for name in tables}
    manifest=plot_all(reloaded)
    manifest.to_csv(OUT/"final_cellular_figure_manifest.csv",index=False)
    print(f"Exported {len(manifest)} standalone editable SVG/PDF panels from the saved numerical tables.")


if __name__=="__main__":
    main()
