"""Reproduce the audited randomized longitudinal scores and paired summaries."""
import ast
from pathlib import Path
import runpy

import numpy as np
import pandas as pd
from scipy.stats import t

OUT = Path(__file__).resolve().parent
MR = OUT.parent
ROOT = MR.parent
RAW = ROOT / "raw"
COHORTS = {"PURSUIT": ("GSE92415", "GPL13158", {"W6": 65}),
           "ACT1": ("GSE23597", "GPL570", {"W8": 33, "W30": 29})}
FEATURES = ("S2", "S1", "OSM", "OSMR", "OSM_AXIS", "Fibroblast_identity_25",
            "INFL_NOFIB", "EPITHELIAL_DIFFERENTIATION")
DISPLAY = {"Fibroblast_identity_25": "Generic fibroblasts"}
TOL = 1e-10
AUDIT = runpy.run_path(str(MR / "technical_audit/run_technical_audit.py"))


def load_legacy_functions():
    """Import only the read-only, exact loader functions, without running earlier analyses."""
    source = ast.parse((ROOT / "scripts/01_load.py").read_text())
    functions = [node for node in source.body if isinstance(node, ast.FunctionDef)]
    namespace = {"np": np, "pd": pd}
    import gzip
    namespace["gzip"] = gzip
    exec(compile(ast.Module(body=functions, type_ignores=[]), "01_load.py (helpers)", "exec"), namespace)
    return namespace["read_series"], namespace["annot"]


def recreate_probe_map(raw_expression, annotations, legacy_ids):
    """Match the locked collapse including its sorting and legacy selection population."""
    filtered = raw_expression.loc[raw_expression.index.intersection(annotations.index)].copy()
    nonlog = np.nanmax(filtered.loc[:, legacy_ids].to_numpy()) > 50
    transformed = np.log2(filtered.clip(lower=16)) if nonlog else filtered
    selection = transformed.loc[:, legacy_ids].copy()
    selection["gene"] = annotations.loc[selection.index].to_numpy()
    selection["m"] = selection.drop(columns="gene").mean(axis=1)
    chosen = selection.sort_values("m", ascending=False).drop_duplicates("gene")
    probes = pd.Series(chosen.index, index=chosen.gene, name="probe_id")
    harmonized = transformed.loc[probes].set_axis(probes.index)
    return harmonized, probes, nonlog


def fit_reference(expr, baseline_ids, definitions):
    baseline = expr.loc[:, baseline_ids]
    per_gene_mean = baseline.mean(axis=1)
    per_gene_sd = baseline.std(axis=1, ddof=1)
    z = expr.sub(per_gene_mean, axis=0).div(per_gene_sd.replace(0, np.nan), axis=0)
    scores, gene_rows, signature_rows = {}, [], []
    for signature, genes in definitions.items():
        active = [g for g in genes if g in z.index and per_gene_sd[g] > 0]
        if not active:
            raise ValueError(f"No usable genes for {signature}")
        assert z.loc[active].notna().all().all(), signature
        mean_z = z.loc[active].mean(axis=0)
        ref = mean_z.loc[baseline_ids]
        raw_mean, raw_sd = ref.mean(), ref.std(ddof=1)
        assert np.isfinite(raw_sd) and raw_sd > 0
        scores[signature] = (mean_z - raw_mean) / raw_sd
        signature_rows.append(dict(signature=signature, baseline_n=len(baseline_ids), n_defined=len(genes),
                                   n_scored=len(active), signature_mean=raw_mean, signature_sd=raw_sd,
                                   scored_genes=";".join(active)))
        for rank, gene in enumerate(genes, 1):
            gene_rows.append(dict(signature=signature, gene_rank=rank, gene=gene, scored=gene in active,
                                  gene_mean=per_gene_mean.get(gene, np.nan), gene_sd=per_gene_sd.get(gene, np.nan)))
    return pd.DataFrame(scores), pd.DataFrame(gene_rows), pd.DataFrame(signature_rows)


def normalize_metadata(trial, meta):
    if trial == "ACT1":
        visit = meta.time
        arm = meta.dose.map({"placebo":"Placebo", "5mg/kg":"Infliximab 5 mg/kg", "10mg/kg":"Infliximab 10 mg/kg"})
        outcome = meta["wk8 response"].where(visit.eq("W8"), meta["wk30 response"].where(visit.eq("W30")))
    else:
        visit = meta.visit.str.replace("Week ", "W")
        arm = meta.treatment.map({"Placebo":"Placebo","golimumab":"Golimumab"})
        outcome = meta.wk6response.where(visit.eq("W6"))
    return pd.DataFrame({"patient":meta.subject, "visit":visit, "original_arm_or_dose":arm,
                         "outcome":outcome.map({"Yes":"Favourable","No":"Unfavourable"})})


def technical_audit(trial, meta, raw, selected, eligible_ids, log_transform):
    visits = selected.visit
    biological_batch = [c for c in meta if any(x in c.lower() for x in ("batch","plate","processing date","scan date"))]
    protocol_fields = ["platform_id","data_processing","scan_protocol","submission_date","extract_protocol_ch1",
                       "label_protocol_ch1","hyb_protocol", *biological_batch]
    available = [c for c in protocol_fields if c in meta]
    protocol_ids = selected.index
    uniform = all(meta.loc[protocol_ids,c].nunique(dropna=False) == 1
                  for c in available if c not in {"submission_date", *biological_batch})
    ranges = []
    for visit, group in selected.groupby("visit",sort=False):
        ids = group.index
        values = raw.loc[:,ids].to_numpy()
        medians = np.nanmedian(values, axis=0)
        info = dict(cohort=trial, visit=visit, n_arrays=len(ids), metadata_platform=";".join(meta.loc[ids,"platform_id"].unique()),
                    processing_batch_fields=";".join(biological_batch) or "None deposited",
                    raw_min=np.nanmin(values), raw_max=np.nanmax(values),
                    median_of_array_medians=np.median(medians),
                    min_array_median=np.min(medians), max_array_median=np.max(medians),
                    fraction_values_below_floor_16=(values<16).mean() if log_transform else np.nan,
                    post_deposit_transform="log2(max(value,16))" if log_transform else "Identity on deposited log scale",
                    baseline_reference_n=len(eligible_ids))
        for field in available:
            info[field] = " | ".join(sorted(meta.loc[ids,field].dropna().astype(str).unique()))
        ranges.append(info)
    supported = uniform and all((row["raw_max"] > 50) == log_transform for row in ranges)
    return pd.DataFrame(ranges), supported


def load_cohort(trial, accession, platform, expected, ledger, definitions, prior_scores):
    read_series, annot = load_legacy_functions()
    raw, meta = read_series(str(RAW/f"{accession}_series_matrix.txt.gz"))
    raw.index.name = "probe_id"
    locked = pd.read_csv(ROOT/f"data/{trial}_expr.csv.gz",index_col=0)
    meta_locked = pd.read_csv(ROOT/f"data/{trial}_samples.csv",index_col=0)
    base = meta_locked.loc[meta_locked.arm.isin(["drug","placebo"])]
    baseline_ids = base.index
    assert len(base) == (87 if trial == "PURSUIT" else 44) and base.patient.is_unique
    selected_pairs = ledger.loc[ledger.dataset.eq(trial)].copy()
    assert selected_pairs.followup_visit.value_counts().to_dict() == expected
    assert selected_pairs.n_followup_samples.eq(1).all()
    base_id = base.reset_index().set_index("patient").iloc[:,0]
    selected_pairs["baseline_id"] = selected_pairs.patient.map(base_id)
    assert all(selected in listed.split(";") for selected,listed in
               zip(selected_pairs.baseline_id,selected_pairs.baseline_sample_ids))
    if trial == "ACT1":
        p13 = base_id.loc["P13"]
        assert p13 == meta.loc[meta.subject.eq("P13") & meta.time.eq("W0")].index[0]
    visits = normalize_metadata(trial,meta)
    followup_ids = pd.Index(selected_pairs.followup_sample_ids)
    assert followup_ids.is_unique
    selected = visits.loc[baseline_ids.append(followup_ids)]
    assert selected.loc[baseline_ids,"visit"].eq("W0").all()
    np.testing.assert_array_equal(selected.loc[baseline_ids,"patient"],base.patient)
    followup = selected.loc[followup_ids]
    np.testing.assert_array_equal(followup.patient, selected_pairs.patient)
    np.testing.assert_array_equal(followup.visit, selected_pairs.followup_visit)
    np.testing.assert_array_equal(followup.original_arm_or_dose, selected_pairs.arm)
    endpoint_cols = {"W6":"response","W8":"response_w8","W30":"response_w30"}
    expected_outcome = [getattr(row,endpoint_cols[row.followup_visit]) for row in selected_pairs.itertuples()]
    np.testing.assert_array_equal(followup.outcome,expected_outcome)

    harmonized, probes, nonlog = recreate_probe_map(raw, annot(str(RAW/f"{platform}.annot.gz")),raw.columns)
    assert set(harmonized.index) == set(locked.index), trial
    matched = harmonized.loc[locked.index, baseline_ids]
    delta_expr = np.abs(matched.to_numpy() - locked.loc[:,baseline_ids].to_numpy()).max()
    np.testing.assert_allclose(matched, locked.loc[:,baseline_ids], atol=TOL, rtol=0)
    batch_table, supported = technical_audit(trial,meta,raw,selected,baseline_ids,nonlog)
    batch_table["comparability_status"] = ("Common deposited processing; sample batch labels unavailable"
                                            if supported else "Hold: incompatible or non-uniform processing metadata")

    scores, genes, signature = fit_reference(harmonized.loc[:, selected.index], baseline_ids, definitions)
    independently, _, _ = AUDIT["compute_scores_independent"](trial,definitions)
    delta_score = np.abs(scores.loc[baseline_ids] - independently.loc[baseline_ids,list(FEATURES)]).max().max()
    np.testing.assert_allclose(scores.loc[baseline_ids], independently.loc[baseline_ids,list(FEATURES)],atol=TOL,rtol=0)
    np.testing.assert_allclose(scores.loc[baseline_ids,list(prior_scores.columns)],
                               prior_scores.loc[baseline_ids],atol=TOL,rtol=0)
    genes["probe_id"] = genes.gene.map(probes)
    qc = dict(cohort=trial, n_locked_baseline=len(baseline_ids), n_legacy_probe_selection=len(raw.columns),
              n_locked_genes=len(locked), n_used_followup=len(followup_ids),
              max_abs_expression_difference=delta_expr,max_abs_score_difference=delta_score,
              P13_selected_baseline=base_id.get("P13",""), technical_comparability_supported=supported)
    print(f"{trial}: {len(base)} baseline patients, {len(followup_ids)} follow-up arrays; "
          f"max locked expression delta {delta_expr:.3g}, score delta {delta_score:.3g}.")
    if not supported:
        print(f"{trial}: held from paired interpretation due to processing inconsistency.")
        return batch_table, qc, genes, signature, pd.DataFrame(), pd.DataFrame()
    score_wide = selected.join(scores).rename_axis("sample_id").reset_index()
    score_wide["analysis_arm"] = score_wide.original_arm_or_dose.str.replace(r"Infliximab .*","Infliximab",regex=True)
    paired = build_pairs(selected_pairs,score_wide,trial)
    return batch_table,qc,genes,signature,score_wide,paired


def build_pairs(ledger,scores,trial):
    scores = scores.set_index("sample_id")
    all_three = set()
    if trial == "ACT1":
        all_three = set(ledger.loc[ledger.followup_visit.eq("W8"),"patient"]) & set(ledger.loc[ledger.followup_visit.eq("W30"),"patient"])
        assert len(all_three) == 22
    pairs = []
    for link in ledger.itertuples():
        pre = scores.loc[link.baseline_id]
        post = scores.loc[link.followup_sample_ids]
        for feature in FEATURES:
            pairs.append(dict(cohort=trial,patient=link.patient,analysis_set="Visit-specific pairs",
                              start_visit="W0",end_visit=post.visit,start_sample_id=link.baseline_id,
                              end_sample_id=link.followup_sample_ids,original_arm_or_dose=post.original_arm_or_dose,
                              analysis_arm=post.analysis_arm,visit_specific_outcome=post.outcome,feature=feature,
                              display_name=DISPLAY.get(feature,feature),start_score=pre[feature],end_score=post[feature],
                              paired_change=post[feature]-pre[feature]))
    basic = pd.DataFrame(pairs)
    if not all_three:
        return basic
    complete = basic.loc[basic.patient.isin(all_three)].assign(analysis_set="Complete three visits")
    from_w8 = complete.loc[complete.end_visit.eq("W8")].set_index(["patient","feature"])
    late = complete.loc[complete.end_visit.eq("W30")].set_index(["patient","feature"]).copy()
    late["start_visit"] = "W8"
    late["start_sample_id"] = from_w8.loc[late.index,"end_sample_id"]
    late["start_score"] = from_w8.loc[late.index,"end_score"]
    late["paired_change"] = late.end_score - late.start_score
    return pd.concat([basic,complete,late.reset_index()],ignore_index=True)


def summarize(pairs):
    grouping = ["cohort","analysis_set","start_visit","end_visit","feature","display_name"]
    summaries = []
    scopes = [("Overall",[]),("By arm",["analysis_arm"]),
              ("By outcome within arm",["analysis_arm","visit_specific_outcome"])]
    for scope,keys in scopes:
        for key,rows in pairs.groupby(grouping+keys,sort=False):
            ctx = dict(zip(grouping+keys,key))
            n = rows.patient.nunique()
            assert n == len(rows)
            x = rows.paired_change
            half = t.ppf(.975,n-1)*x.std(ddof=1)/np.sqrt(n) if n>1 else np.nan
            entry = dict(**ctx,scope=scope,n_patients=n,mean_change=x.mean(),median_change=x.median(),
                         sd_change=x.std(ddof=1),q1_change=x.quantile(.25),q3_change=x.quantile(.75),
                         iqr_change=x.quantile(.75)-x.quantile(.25),
                         mean_change_ci_low=x.mean()-half,mean_change_ci_high=x.mean()+half,
                         precision_flag="Singleton; no CI" if n==1 else "Descriptive interval, n < 5" if n<5 else "")
            for name in ("start_score","end_score"):
                v = rows[name]
                entry.update({f"{name}_{label}":value for label,value in
                              (("mean",v.mean()),("sd",v.std(ddof=1)),("median",v.median()),
                               ("q1",v.quantile(.25)),("q3",v.quantile(.75)),("iqr",v.quantile(.75)-v.quantile(.25)))})
            summaries.append(entry)
    return pd.DataFrame(summaries)


def main():
    ledger = pd.read_csv(MR/"phase4_step9a/paired_sample_inventory.csv")
    membership = pd.read_csv(MR/"phase3_step6a/verified_gene_membership.csv")
    coverage = pd.read_csv(MR/"phase3_step6a/platform_coverage.csv").set_index(["cohort","signature"])
    definitions = {}
    for feature in FEATURES:
        table = membership.loc[membership.signature.eq(feature)].sort_values("rank")
        assert len(table) and table.gene.is_unique and table.weight_sign.eq(1).all()
        definitions[feature] = table.gene.tolist()
    prior = pd.read_csv(MR/"phase3_step7a/scatterplot_source_data.csv").set_index(["cohort","sample_id"])
    names = [name for name in FEATURES if name in prior.columns]
    batches, audits, gene_tables, signature_tables, scores, pairs = [],[],[],[],[],[]
    for trial,(accession,platform,expected) in COHORTS.items():
        batch,qc,genes,signature,score,change = load_cohort(trial,accession,platform,expected,ledger,definitions,prior.loc[trial,names])
        for row in signature.itertuples():
            assert row.scored_genes == coverage.loc[(trial,row.signature),"scored_genes"]
        batches.append(batch)
        audits.append(qc)
        gene_tables.append(genes.assign(cohort=trial))
        signature_tables.append(signature.assign(cohort=trial))
        scores.append(score.assign(cohort=trial))
        pairs.append(change)
    paired = pd.concat(pairs,ignore_index=True)
    if not paired.empty:
        assert not paired.duplicated(["cohort","analysis_set","patient","start_visit","end_visit","feature"]).any()
        np.testing.assert_allclose(paired.end_score-paired.start_score,paired.paired_change,atol=TOL)
        summary = summarize(paired)
    else:
        summary = pd.DataFrame()
    tables = {"technical_processing_audit":pd.concat(batches,ignore_index=True),
              "baseline_concordance":pd.DataFrame(audits),"frozen_gene_reference":pd.concat(gene_tables,ignore_index=True),
              "frozen_signature_reference":pd.concat(signature_tables,ignore_index=True),
              "sample_scores":pd.concat(scores,ignore_index=True),"paired_patient_changes":paired,
              "paired_change_summary":summary}
    for name,table in tables.items():
        table.to_csv(OUT/f"{name}.csv",index=False)
    print(f"Saved {len(paired)} patient-signature change rows and {len(summary)} descriptive summaries.")


if __name__ == "__main__":
    main()
