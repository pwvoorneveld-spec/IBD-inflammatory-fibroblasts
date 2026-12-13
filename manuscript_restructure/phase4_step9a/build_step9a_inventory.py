"""Reconstruct paired IDs from local metadata only. No expression matrices are read."""
from pathlib import Path
import runpy

import pandas as pd

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
RAW = ROOT / "raw"
READ_META = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))["read_geo_series_metadata"]
RN = {"Yes": "Favourable", "No": "Unfavourable", "Y": "Favourable", "N": "Unfavourable"}
COLON = "Colonic mucosa; individual segment not deposited"


def geo(accession):
    source, = RAW.rglob(f"{accession}_series_matrix.txt.gz")
    return READ_META(source), source.relative_to(ROOT).as_posix()


def samples(d, patient, visit, arm, site, **fields):
    frame = pd.DataFrame(dict(patient=patient, visit=visit, arm=arm, site=site, **fields), index=d.index)
    assert frame.index.is_unique and frame[["patient", "visit", "arm", "site"]].notna().all().all()
    return frame


def inventory_inputs():
    def item(dataset, accession, frame, deposited, source, treatment, platform, tissue, placebo, clinical, endo,
             hist, timing, overlap, link, group="Bulk UC"):
        return dict(dataset=dataset, accession=accession, frame=frame, deposited=deposited, source=source,
                    treatment=treatment, platform=platform, tissue=tissue, placebo=placebo, clinical=clinical,
                    endo=endo, hist=hist, timing=timing, overlap=overlap, link=link, group=group)

    items = []
    d, source = geo("GSE206285")
    uc = d.loc[d.diagnosis.eq("ulcerative colitis")]
    f = samples(uc, uc["donor id"], "W0", uc.treatment.str.contains("Placebo").map({True:"Placebo",False:"Ustekinumab"}),
                "Sigmoid colon, 15–20 cm from anal verge", healing=uc["mucosal healing at week 8"].map(RN),
                remission=uc["clinical remission at week 8"].map(RN))
    assert uc.visit.eq("WEEK I-0").all()
    items.append(item("UNIFI","GSE206285",f,len(d),source,"Ustekinumab","GPL13158 microarray",
                      "Baseline sigmoid mucosa, 15–20 cm from anal verge","Randomized baseline only",
                      "W8 clinical remission label","W8 deposited mucosal healing label; components absent",
                      "Baseline neutrophil grades in additional metadata; no serial histology", "Baseline only",
                      "No confirmed overlap with other principal trials", "Donor ID"))

    d, source = geo("GSE92415")
    uc = d.loc[d.disease.eq("Ulcerative Colitis (UC)")]
    f = samples(uc, uc.subject, uc.visit.str.replace("Week ", "W"),
                uc.treatment.map({"Placebo":"Placebo","golimumab":"Golimumab"}), COLON,
                response=uc.wk6response.map(RN))
    items.append(item("PURSUIT","GSE92415",f,len(d),source,"Golimumab","GPL13158 microarray",COLON,
                      "Randomized placebo at W0 and W6","W6 response and recorded Mayo",
                      "No separate endoscopic endpoint","No linked histology",
                      "W6 end of randomized induction, before maintenance assignment; individual rescue times unavailable",
                      "No confirmed overlap with PROgECT; separate trials", "Subject ID"))

    d, source = geo("GSE23597")
    f = samples(d,d.subject,d.time,d.dose.replace({"placebo":"Placebo","5mg/kg":"Infliximab 5 mg/kg","10mg/kg":"Infliximab 10 mg/kg"}),
                COLON, response_w8=d["wk8 response"].map(RN), response_w30=d["wk30 response"].map(RN))
    items.append(item("ACT1","GSE23597",f,len(d),source,"Infliximab 5 or 10 mg/kg","GPL570 microarray",COLON,
                      "Randomized placebo at W0, W8 and W30","W8 and W30 clinical response labels",
                      "No separate linked endoscopic label","No linked histology",
                      "W8 and W30 scheduled under randomized regimen; sample-level rescue/crossover timings unavailable",
                      "22 GSE12251 patient IDs recur in ACT1; exclude duplicate accession", "Subject ID; P13 W0 technical repeat"))

    d, source = geo("GSE12251")
    patient = d.title.str.extract(r"^(P\d+)",expand=False)
    assert set(patient) <= set(f.patient) and patient.nunique() == 22 and d.title.str.contains("/W0").all()
    f = samples(d, patient, "W0", "Infliximab", COLON, historical_response=d.wk8rsphm)
    items.append(item("ACT1 duplicate","GSE12251",f,len(d),source,"Infliximab","GPL570 microarray",COLON,"No deposited placebo",
                      "Historical wk8rsphm label; definition differs from GSE23597","Composite interpretation unverified",
                      "No separate histology", "Baseline only","22 shared ACT1 patient IDs; not independent","P-number from deposited title"))

    d, source = geo("GSE16879")
    disease = d.loc[d.disease.isin(["UC","CD"])]
    old_gse14580 = pd.read_csv(MR / "phase1_step2b/source_tables/GSE14580_sample_metadata.tsv", sep="\t")
    uc_pre = disease.loc[disease.disease.eq("UC") & disease["before or after first infliximab treatment"].str.startswith("Before")]
    assert len(uc_pre) == 24 and set(uc_pre.index) <= set(old_gse14580.astype(str).to_numpy().ravel())
    duplicate = uc_pre.loc[old_gse14580.loc[old_gse14580.GEO_sample_id.isin(uc_pre.index), "GEO_sample_id"]]
    f = samples(duplicate, duplicate.title.str.removesuffix("_beforeT"), "W0", "Infliximab", "Colon",
                combined_endoscopic_histologic_response=duplicate["response to infliximab"].map(RN))
    items.append(item("Leuven duplicate","GSE14580",f,len(old_gse14580),
                      "manuscript_restructure/phase1_step2b/source_tables/GSE14580_sample_metadata.tsv",
                      "Infliximab","GPL570 microarray","Baseline UC colon","None","No separate clinical outcome",
                      "Combined response recovered from same GSE16879 GSMs","Combined label; no components",
                      "Baseline only","All 24 UC baseline accessions are identical to GSE16879","Exact shared GSM"))
    for label, subset, modality in (("UC", disease.loc[disease.disease.eq("UC")], "Bulk UC"),
                                    ("CD colon", disease.loc[disease.disease.eq("CD") & disease.tissue.eq("Colon")], "Bulk CD"),
                                    ("CD ileum", disease.loc[disease.disease.eq("CD") & disease.tissue.eq("Ileum")], "Bulk CD")):
        title = subset.title.str.extract(r"^(.*)_(before|after)T$")
        time = subset["before or after first infliximab treatment"].str.startswith("Before")
        assert title[1].eq("before").equals(time)
        f = samples(subset, title[0], time.map({True:"W0", False:"W4–6"}), "Infliximab", subset.tissue,
                    combined_endoscopic_histologic_response=subset["response to infliximab"].map(RN))
        items.append(item(f"Leuven {label}","GSE16879",f,len(d),source,"Infliximab","GPL570 microarray",
                          "Initially inflamed colonic mucosa" if label != "CD ileum" else "Initially inflamed ileal mucosa",
                          "None","No separate clinical outcome","Joint endoscopic/histologic response label at W4–6",
                          "Component values absent","After first infliximab infusion; exact biopsy and rescue dates unavailable",
                          "UC baseline GSMs shared with GSE14580; GSE73661 IFX overlap unresolved",
                          "Exact beforeT/afterT title stem and matching tissue", modality))

    d, source = geo("GSE73661")
    tr = d["induction therapy_maintenance therapy"]
    group = {"IFX":tr.eq("IFX"),"vedolizumab":tr.str.startswith("vdz"),"placebo":tr.eq("plac_plac")}
    subsets = []
    for label, select in group.items():
        subset = d.loc[select]
        subsets.append(subset)
        time = subset["week (w)"].replace({"W4_W6":"W4–6"})
        endo = pd.to_numeric(subset["mayo endoscopic subscore"],errors="raise")
        response = subset.title.str.extract(r"UC (NR|R) ",expand=False).map({"R":"Favourable","NR":"Unfavourable"})
        assert (response.dropna() == endo.loc[response.dropna().index].le(1).map({True:"Favourable",False:"Unfavourable"})).all()
        f = samples(subset, subset["study individual number"], time,
                    {"IFX":"Infliximab","vedolizumab":"Vedolizumab induction","placebo":"Placebo"}[label],
                    COLON, sequence=tr.loc[subset.index], deposited_title_response=response,
                    endoscopic_healing=endo.le(1).map({True:"Favourable",False:"Unfavourable"}).where(time.ne("W0")),
                    endoscopic_subscore=endo)
        items.append(item(f"GSE73661 {label}","GSE73661",f,len(d),source,label,"GPL6244 microarray",COLON,
                          "Three baseline placebo patients in separate arm" if label != "IFX" else "No IFX comparator placebo",
                          "No separately deposited clinical response","Mayo endoscopic subscore; healing 0–1",
                          "No linked histology",
                          "IFX post-first infusion; vedolizumab/placebo W6 induction, later GEMINI/LTS sequences; other rescue dates absent",
                          "Possible patient overlap with GSE16879 IFX; no crosswalk; series arms have distinct IDs",
                          "Study individual number, exact treatment sequence"))
    assert sum(x["study individual number"].nunique() for x in subsets) == pd.concat(subsets)["study individual number"].nunique()

    d, source = geo("GSE212849")
    assert d.visit.eq("week 0").all()
    f = samples(d,d["donor id"],"W0","Golimumab","Colon, 15–20 cm from anal verge",
                healing=d["mucosal healing at week 6"].map(RN), remission=d["clinical remission at week 6"].map(RN))
    items.append(item("PROgECT","GSE212849",f,len(d),source,"Golimumab","GPL570 microarray","Screening colon mucosa, 15–20 cm",
                      "None","W6 clinical remission","W6 healing label","No linked histology","Baseline only",
                      "Separate open-label study from PURSUIT; no shared patient crosswalk","Donor ID"))

    d, source = geo("GSE72819")
    f = samples(d,d.title,"W0","Etrolizumab","Colonic biopsy",
                clinical_remission=d["remission at week 10"].map({"Remitter":"Favourable","Non-remitter":"Unfavourable"}))
    items.append(item("EUCALYPTUS","GSE72819",f,len(d),source,"Etrolizumab","GPL11154 / Illumina HiSeq 2000 bulk RNA-seq",
                      "Colonic biopsy","No linked placebo in expression series","W10 remission label","No separate endoscopic outcome",
                      "Tissue diagnosis only","Baseline only per local GEO design","No known overlap","Patient ID in sample title"))

    d, source = geo("GSE245890")
    labels = d.title.str.extract(r"(P\d+)_(W\d+)$")
    f = samples(d,labels[0],labels[1],"Tofacitinib","Rectum")
    items.append(item("Tofacitinib bulk","GSE245890",f,len(d),source,"Tofacitinib","Illumina NovaSeq 6000 bulk RNA-seq",
                      "Rectal pinch biopsies","None","No linked sample-level response","No linked endoscopic outcome",
                      "No linked histology","W24 post-treatment; individual rescue dates unavailable",
                      "No shared identifiers with GSE253006; overlap not verified","Patient and time suffix in GEO title"))

    d, source = geo("GSE253006")
    f = samples(d,d.patient,d.timepoint.str.upper(),"Tofacitinib",d.tissue,
                response_group=d.group.map({"Responder":"Favourable","No responder":"Unfavourable"}))
    items.append(item("Barcelona tofacitinib","GSE253006",f,len(d),source,"Tofacitinib",
                      "scRNA-seq / Illumina NextSeq 500","Sigmoid (Sigma), rectum, descending colon","None",
                      "Patient responder label; definition/assessment time unresolved","No linked endoscopic components",
                      "No linked histology","Uneven W8/W16/W24/W48 follow-up; rescue timing not linked",
                      "No verified overlap with GSE245890","Patient ID; keep segment-matched pairs separate", "Single-cell UC"))

    src = "data/oxford/samples.csv"
    d = pd.read_csv(ROOT / src,index_col="sample_id")
    for disease in ("UC","CD"):
        subset = d.loc[d.Disease.eq(disease)]
        f = samples(subset,subset.Patient,subset.Treatment.map({"Pre":"W0","Post":"Post (~W12–14)"}),
                    "Adalimumab",subset.Site, composite_remission=subset.remission.map({1:"Favourable",0:"Unfavourable"}),
                    inflammation=subset.Inflammation, batch=subset.Batch)
        items.append(item(f"Oxford {disease}","GSE282122 / Zenodo 14007626",f,None,src,"Adalimumab",
                          "10x 3′ single-cell RNA-seq; author annotations; multiple batches",
                          "Colon/rectum; terminal ileum retained separately where present","None",
                          "Author composite remission and clinical component in supplement","UCEIS for UC in supplement",
                          "Nancy for UC in supplement; local baseline linkage; composite already curated",
                          "Post visit approximately W12–14; individual rescue and visit dates not linked here",
                          "Oxford derivatives reuse same patients; no cross-dataset overlap confirmed",
                          "Patient ID and named anatomical segment; retain all sample IDs", f"Single-cell {disease}"))

    d, source = geo("GSE100833")
    intestine = {"Ascending colon","Descending colon","Transverse colon","Sigmoid colon","Rectum","Terminal Ileum"}
    subset = d.loc[d.tissue.isin(intestine)]
    assert set(subset.visit.dropna()) == {"Week 6","Week 22"}
    pt = subset.title.str.split("-").str[0]
    visit = subset.visit.fillna("W0").replace({"Week 6":"W6","Week 22":"W22"})
    sequences = subset.loc[visit.ne("W0"),"treatment_group"].replace(
        {"Ust_PBO":"Ust_Placebo","PBO_Ust":"Placebo_Ust","PBO_PBO":"Placebo_Placebo","PBO_Not":"Placebo_Not"})
    histories = sequences.groupby(pt).agg(lambda values: ";".join(sorted(set(values.dropna()))))
    assert not histories.str.contains(";").any()
    history = pt.map(histories).fillna("Unknown")
    arm = history.str.split("_").str[0].replace({"Ust":"Ustekinumab","Placebo":"Placebo"})
    f = samples(subset,pt,visit,arm,subset.tissue,sequence=history,
                inflammation=subset.inflammation,batch=subset.batch)
    items.append(item("CERTIFI","GSE100833",f,len(d),source,"Ustekinumab","GPL13158 microarray",
                      "Crohn’s disease colon/rectum and terminal ileum","Randomized placebo induction; sequence changes after W8",
                      "No linked response/remission","No linked endoscopic response; location inflammation annotation",
                      "No linked histologic endpoint","W6 precedes W8 re-randomization; W22 post-sequence change",
                      "Different disease and cohort from UNIFI","Subject title prefix and exact named site", "Bulk CD"))
    return items


def pair_inventory(items):
    pairs, availability, inventory = [], [], []
    for item in items:
        f = item["frame"]
        baseline = f.loc[f.visit.eq("W0")]
        followup = f.loc[f.visit.ne("W0")]
        outcome_columns = set(f) - {"patient","visit","arm","site","sequence","inflammation","batch","endoscopic_subscore"}
        matching = []
        for (patient, visit), after in followup.groupby(["patient","visit"], sort=False):
            before = baseline.loc[baseline.patient.eq(patient)]
            if before.empty:
                continue
            assert len(set(before.arm) | set(after.arm)) == 1
            same_sites = sorted(set(before.site) & set(after.site))
            # Retain exact site units where present. Explicitly hold unmatched locations apart.
            if not same_sites:
                matching.append((patient,visit,before,after,False))
            else:
                for site in same_sites:
                    matching.append((patient,visit,before.loc[before.site.eq(site)],after.loc[after.site.eq(site)],True))
        for patient, visit, pre, post, same in matching:
            measure_values = {}
            for column in sorted(outcome_columns):
                combined = (post[column] if column in {"endoscopic_healing","deposited_title_response"}
                            else pd.concat([post[column], pre[column]]))
                assert combined.dropna().nunique() <= 1, (item["dataset"], patient, visit, column)
                vals = combined.dropna()
                if len(vals):
                    measure_values[column] = vals.iloc[0]
            confirmed = same and pre.site.iloc[0] != COLON
            pairs.append(dict(dataset=item["dataset"], accession=item["accession"], patient=patient,
                                     followup_visit=visit, arm=pre.arm.iloc[0],
                                     sequence=pre["sequence"].iloc[0] if "sequence" in pre else "",
                                     baseline_site=";".join(sorted(pre.site.unique())), followup_site=";".join(sorted(post.site.unique())),
                                     site_status="Same recorded location" if confirmed else "Segment unavailable" if same else "Different recorded locations",
                                     baseline_sample_ids=";".join(pre.index), followup_sample_ids=";".join(post.index),
                                     n_baseline_samples=len(pre),n_followup_samples=len(post),
                                     baseline_inflammation=";".join(sorted(pre.inflammation.dropna().unique())) if "inflammation" in pre else "",
                                     baseline_batch=";".join(sorted(pre.batch.dropna().unique())) if "batch" in pre else "",
                                     followup_batch=";".join(sorted(post.batch.dropna().unique())) if "batch" in post else "",
                                     followup_endoscopic_subscore=";".join(str(v) for v in sorted(post.endoscopic_subscore.unique())) if "endoscopic_subscore" in post else "",
                                     **measure_values))
        for visit, sub in f.groupby("visit",sort=False):
            for arm, arm_f in sub.groupby("arm",sort=False):
                patient_ids = set(arm_f.patient)
                pair_ids = {patient for patient,w,p,q,_ in matching if (visit == w or visit == "W0") and p.arm.iloc[0] == arm}
                for column in sorted(outcome_columns) or ["No linked outcome"]:
                    counts = dict(n_favourable=0,n_unfavourable=0,n_unknown=0,n_other_label=0,
                                  paired_favourable=0,paired_unfavourable=0,paired_unknown=0,paired_other_label=0)
                    for patient in sorted(patient_ids):
                        values = arm_f.loc[arm_f.patient.eq(patient),column].dropna().unique() if column in sub else []
                        assert len(values) <= 1,(item["dataset"],patient,visit,column)
                        label = {"Favourable":"favourable","Unfavourable":"unfavourable"}.get(values[0],"other_label") if len(values) else "unknown"
                        counts[f"n_{label}"] += 1
                        if patient in pair_ids:
                            counts[f"paired_{label}"] += 1
                    availability.append(dict(dataset=item["dataset"],accession=item["accession"],visit=visit,arm=arm,
                                             outcome=column,n_visit_patients=len(patient_ids),n_paired_patients=len(pair_ids & patient_ids),
                                             **counts))
        usable = [r for r in pairs if r["dataset"] == item["dataset"]]
        followup_counts = pd.DataFrame(usable)
        counts_by_visit = ""
        if len(followup_counts):
            counts_by_visit = "; ".join(f"{w}: {x.patient.nunique()}" for w,x in followup_counts.groupby("followup_visit",sort=False))
        inventory.append(dict(dataset=item["dataset"],accession=item["accession"],modality=item["group"],
                              treatment=item["treatment"],placebo_availability=item["placebo"],biopsy_tissue=item["tissue"],
                              platform=item["platform"],sample_source=item["source"],linkage_method=item["link"],
                              deposited_accession_samples=item["deposited"],n_dataset_samples=len(f),n_unique_patients=f.patient.nunique(),
                              n_baseline_samples=len(baseline),n_baseline_patients=baseline.patient.nunique(),
                              n_followup_samples=len(followup),n_followup_patients=followup.patient.nunique(),
                              observed_visits="; ".join(f.visit.unique()),n_unique_paired_patients=len({r["patient"] for r in usable}),
                              n_paired_patients_with_same_recorded_location=len({
                                  r["patient"] for r in usable if r["site_status"] == "Same recorded location"}),
                              n_pair_records=len(usable),paired_patients_by_visit=counts_by_visit,
                              n_paired_patients_with_multiple_followups=sum(
                                  len({r["followup_visit"] for r in usable if r["patient"]==pt})>1 for pt in baseline.patient.unique()),
                              clinical_outcome=item["clinical"],endoscopic_outcome=item["endo"],histological_outcome=item["hist"],
                              rescue_and_crossover=item["timing"],potential_overlap=item["overlap"]))
    return pd.DataFrame(inventory), pd.DataFrame(pairs), pd.DataFrame(availability)


def verify(items, pairs):
    by_name = {item["dataset"]: item["frame"] for item in items}
    for cohort in ("UNIFI","PURSUIT","ACT1"):
        locked = pd.read_csv(ROOT/f"data/{cohort}_samples.csv",index_col=0)
        locked = locked.loc[locked.arm.isin(["drug","placebo"])]
        raw = by_name[cohort]
        assert set(locked.index) <= set(raw.loc[raw.visit.eq("W0")].index)
        assert locked.patient.nunique() == raw.loc[raw.visit.eq("W0")].patient.nunique()
    history = pd.read_csv(ROOT/"results/longitudinal_change.csv")
    mapping = {"ACT1 infliximab":"ACT1","PURSUIT golimumab":"PURSUIT",
               "GEMINI/Leuven vedolizumab":"GSE73661 vedolizumab","Leuven infliximab (GSE73661)":"GSE73661 IFX"}
    for old,new in mapping.items():
        current = pairs.loc[pairs.dataset.eq(new)]
        historic = history.loc[history.dataset.eq(old)]
        assert set(current.patient) == set(historic.patient), (old,new)
        first = current.followup_visit.replace({"W4–6":"W5"}).str.removeprefix("W").astype(int)
        first = first.groupby(current.patient).min().sort_index()
        pd.testing.assert_series_equal(first, historic.set_index("patient").fu_week.sort_index(), check_names=False)
    leuven = pairs.loc[pairs.dataset.eq("Leuven UC")]
    assert len(leuven) == 24 and leuven.patient.nunique() == 24
    assert (leuven.n_baseline_samples == 1).all() and (leuven.n_followup_samples == 1).all()
    certifi = pd.read_csv(ROOT/"results/certifi_longitudinal_v1/pairs.csv")
    old_sites = set(zip(certifi.subject,certifi.site,certifi.week.map(lambda x:f"W{x}")))
    new = pairs.loc[pairs.dataset.eq("CERTIFI") & pairs.site_status.eq("Same recorded location")]
    new_sites = set(zip(new.patient,new.followup_site,new.followup_visit))
    assert old_sites <= new_sites
    print(f"Verified {len(old_sites)} saved CERTIFI site/visit keys against metadata reconstruction.")
    oxford = pd.read_csv(ROOT/"results/adalimumab_longitudinal.csv")
    for disease in ("UC","CD"):
        old = oxford.loc[oxford.disease.eq(disease)]
        new = pairs.loc[pairs.dataset.eq(f"Oxford {disease}") & pairs.site_status.eq("Same recorded location") &
                        pairs.followup_site.ne("Terminal_Ileum") & pairs.composite_remission.notna()]
        assert set(zip(old.Patient,old.Site)) == set(zip(new.patient,new.followup_site))
    assert not pairs.duplicated(["dataset","patient","followup_visit","baseline_site","followup_site"]).any()
    print("Verified randomized baseline sample IDs, historical paired-patient keys, 24 Leuven UC title-stem pairs, and Oxford matched-site keys.")


def main():
    items = inventory_inputs()
    inventory,pairs,outcomes = pair_inventory(items)
    verify(items,pairs)
    inventory.to_csv(OUT/"longitudinal_dataset_inventory.csv",index=False)
    pairs.to_csv(OUT/"paired_sample_inventory.csv",index=False)
    outcomes.to_csv(OUT/"longitudinal_outcome_availability.csv",index=False)
    print(inventory[["dataset","n_dataset_samples","n_unique_patients","n_baseline_patients","n_unique_paired_patients",
                     "n_paired_patients_with_multiple_followups","paired_patients_by_visit"]].to_string(index=False))


if __name__ == "__main__":
    main()
