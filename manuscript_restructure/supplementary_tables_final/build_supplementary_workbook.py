"""Assemble manuscript supplementary reporting tables from existing CSVs."""
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import math
from pathlib import Path
import re
from zipfile import ZipFile, ZIP_DEFLATED

from openpyxl import load_workbook

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
CSV=OUT/"csv"
CSV.mkdir(exist_ok=True)
NUMBER=re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
IDENTIFIERS={"patient","Patient","public_donor_id","donor","probe_id","cell","sample_id",
             "baseline_sample_id","followup_sample_id","rank_within_signature_id","source_record"}
sheets=[]
manifest=[]
checks=[]
inventory={r["table"]:r for r in csv.DictReader((ROOT/"figures/Updated_table_source_inventory.csv").open())}


def get(path):
    with (ROOT/path).open(newline="",encoding="utf-8-sig") as src:
        reader=csv.reader(src)
        headers=next(reader)
        rows=list(reader)
    assert all(len(r)==len(headers) for r in rows),path
    return headers,rows


def bound_pairs(headers):
    for i,name in enumerate(headers):
        if "ci_low" in name:
            yield i,headers.index(name.replace("ci_low","ci_high"))
    if {"lo","hi"} <= set(headers):
        yield headers.index("lo"),headers.index("hi")


def validate_record(headers,rows):
    event_sets=[("events","n"),("n_events","n_observed"),("responders","n"),
                ("events_drug","n_drug"),("events_placebo","n_placebo"),
                ("active_events","active_n"),("placebo_events","placebo_n"),
                ("favourable_outcome_events","outcome_observed"),("n_observed","n_group"),
                ("n_genes_measured","n_genes_defined"),("n_genes_scored","n_genes_defined")]
    pairs=list(bound_pairs(headers))
    limits=[(headers.index(a),headers.index(b)) for a,b in event_sets if a in headers and b in headers]
    for i,row in enumerate(rows,1):
        for lo,hi in pairs:
            if row[lo] and row[hi]:
                assert Decimal(row[lo])<=Decimal(row[hi]),(i,headers[lo],row[lo],row[hi])
        for a,b in limits:
            if NUMBER.fullmatch(row[a]) and NUMBER.fullmatch(row[b]):
                assert 0<=Decimal(row[a])<=Decimal(row[b]),(i,headers[a],row[a],row[b])
    return len(pairs),len(limits)


def add(name,path,keys,selection=None,columns=None,description=None):
    original, raw=get(path)
    headers=original.copy()
    if not headers[0]:
        headers[0]="Row signature"
    assert len(set(headers))==len(headers),path
    selected=[r for r in raw if selection is None or selection(dict(zip(headers,r)))]
    if columns:
        idx=[headers.index(c) for c in columns]
        rows=[[r[i] for i in idx] for r in selected]
        assert all(dict(zip(headers,src))[c]==v for src,out in zip(selected,rows) for c,v in zip(columns,out))
        headers=columns
    else:
        rows=selected
    positions=[headers.index(k) for k in keys.split("|")]
    repeats=len(rows)-len({tuple(r[i] for i in positions) for r in rows})
    assert not repeats,(name,keys,repeats)
    duplicates=len(rows)-len({tuple(r) for r in rows})
    bounds,counts=validate_record(headers,rows)
    assert rows and len(name)<=31
    sheets.append((name,headers,rows))
    manifest.append(dict(worksheet=name,source_path=path,source_rows=len(raw),exported_rows=len(rows),
        composite_key=keys,sha256=hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),
        selection=description or "All original columns and rows",status="Exported"))
    missing=sum(v=="" for r in rows for v in r)
    checks.append((name,len(rows),len(headers),bounds,counts,missing,duplicates))


def group(prefix,root, specs):
    for label,file,keys in specs:
        add(f"{prefix} {label}",f"{root}/{file}.csv",keys)


def reference(section,path,note):
    _,rows=get(path)
    manifest.append(dict(worksheet=section,source_path=path,source_rows=len(rows),exported_rows=0,
        composite_key="",sha256=hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),
        selection=note,status="Repository reference"))


def assemble():
    group("T1","supplementary_tables",[("Definitions","Supplementary_Table_S1_signature_definitions","Internal identifier")])
    group("T2","supplementary_tables",[("Membership","Supplementary_Table_S2_gene_membership","Gene")])
    group("T3","phase1_step3",[
        ("Correlations","signature_severity_correlations","cohort|signature|severity_measure"),
        ("Shared genes removed","nonoverlap_severity_correlations","cohort|signature|target_score"),
        ("Gene overlap","molecular_inflammation_overlap","signature"),
        ("Nested severity models","severity_nested_models","cohort|score|model_id"),
        ("Severity measurements","severity_metadata_inventory","cohort|measure"),
        ("Missingness","severity_missingness","cohort|measure")])
    group("T4","phase2_step4",[
        ("Arm estimates","unadjusted_arm_associations","cohort|endpoint|signature|arm"),
        ("Arm populations","analytical_population","cohort|endpoint|arm")])
    group("T4","phase2_step5a",[
        ("Remission arms","UNIFI_clinical_remission_unadjusted","cohort|endpoint|signature|arm"),
        ("Definitive M0","M0_interaction_results","combination|signature|model"),
        ("Arm concordance","M0_step4_concordance_check","combination|arm|signature")])
    group("T5","phase2_step5c",[
        ("Sequential models","M0_M4_complete_results","combination|signature|model"),
        ("Exact arm populations","analytical_population","combination"),
        ("Inflammation terms","molecular_inflammation_coefficients","combination|signature|model")])
    group("T5","phase2_step5c_supplementary",[
        ("Inflammation sensitivity","targeted_models_ABCD","combination|fibroblast|inflammation|model"),
        ("Score correlations","score_correlations","cohort|fibroblast|inflammation"),
        ("Sensitivity overlap","gene_overlap","fibroblast|inflammation")])
    reference("T5","phase2_step5b/M1_M2_adjusted_results.csv",
              "Earlier verified raw-Mayo parameterization. Final Step 5C estimates supersede these rows.")
    reference("T5","phase2_step5c_supplementary/historical_inflammation_interaction.csv",
              "Historical archival row only. Corrected A–D models supply the manuscript sensitivity estimates.")
    group("T6","phase2_step5d",[
        ("Percentile estimates","percentile_summary","combination|signature|model|score_percentile"),
        ("Prediction populations","analytical_population","combination"),
        ("Covariate support","joint_covariate_support","combination|signature")])
    reference("T6","phase2_step5d/predicted_outcome_probabilities.csv","Complete corrected probability and benefit grid, including all limits.")
    reference("T6","phase2_step5d/absolute_treatment_benefit.csv","Complete corrected dedicated absolute treatment benefit grid.")
    group("T7","phase3_step6b",[
        ("Comparative models","comparative_outcome_models","combination|signature|model"),
        ("Programme order","approved_signature_inventory","signature"),
        ("Comparative populations","analytical_population","combination"),
        ("Cross-step concordance","fibroblast_result_concordance","combination|signature|model|reference")])
    h,rows=get("phase3_step6b/approved_signature_inventory.csv")
    names={r[h.index("signature")] for r in rows}
    add("T7 Programme coverage","phase3_step6a/platform_coverage.csv","cohort|signature",
        selection=lambda r:r["signature"] in names,description="Only the approved 22 Step 6B programme definitions.")
    group("T8","phase3_step7a",[
        ("Full Spearman","existing_score_correlations","cohort|signature_1|signature_2"),
        ("Shared genes removed","shared_gene_sensitivity","cohort|fibroblast_signature"),
        ("Partial rank correlations","inflammation_partial_correlations","cohort|osm_measure|fibroblast_signature|adjustment_score"),
        ("Scatter source","scatterplot_source_data","cohort|sample_id")])
    for cohort in ("UNIFI","PURSUIT","ACT1"):
        add(f"T8 Signature matrix {cohort}",f"phase1_step2c/Figure2_source_tables/panelD_correlation_matrix_{cohort}.csv","Row signature")
    group("T8","phase1_step2c/Figure2_source_tables",[
        ("Signature overlap checks","panelE_shared_gene_sensitivity","cohort|signature_1|signature_2")])
    reference("T8","phase3_step6a/signature_correlations.csv","Complete extended Step 6A programme matrix, separate from the Step 7A and S1 matrices.")
    reference("T8","phase3_step6a/signature_gene_overlap.csv","Extended programme overlap matrix.")
    group("T9","phase3_step7b",[
        ("Joint and separate","joint_vs_separate_estimates","combination|osm_measure|joint_model|feature|contrast"),
        ("Separate reference","separate_model_reference","combination|signature|model"),
        ("Joint diagnostics","joint_model_diagnostics","combination|osm_measure|joint_model"),
        ("Joint coefficients","joint_model_terms","combination|osm_measure|joint_model|term"),
        ("Joint covariance","joint_model_covariance","combination|osm_measure|joint_model|term_1|term_2")])
    add("T10 Historical estimates","../results/singlearm_validation.csv","cohort|score",
        selection=lambda r:r["cohort"]!="Leuven infliximab (GSE73661)",
        description="Full historical score results for the three displayed cohorts; exclude the n=23 GSE73661 infliximab release per approved display.")
    add("T10 Historical cohort ledger","Figure6_source_package/historical_treated_only/panel_C_patient_ledger.csv","accession|baseline_GSM")
    group("T11","phase4_step8a",[
        ("Exposure metadata","metadata_inventory","cohort"),
        ("Baseline distributions","baseline_score_distributions","cohort|measure|exposure_group"),
        ("Baseline differences","baseline_median_differences","cohort|measure"),
        ("Clinical characteristics","baseline_metadata_availability","cohort|group|field")])
    group("T11","phase4_step8b",[
        ("Stratified outcome ORs","stratified_m0_estimates","endpoint|exposure_group|feature|model|contrast"),
        ("Observed outcomes","observed_outcome_proportions","endpoint|exposure_group|arm"),
        ("Outcome risk differences","absolute_risk_differences","endpoint|exposure_group"),
        ("Outcome diagnostics","model_diagnostics","endpoint|exposure_group|feature|model")])
    group("T12","phase4_step9b",[
        ("Randomized summaries","paired_change_summary","cohort|analysis_set|start_visit|end_visit|feature|scope|analysis_arm|visit_specific_outcome"),
        ("Randomized individual pairs","paired_patient_changes","cohort|patient|analysis_set|start_visit|end_visit|feature"),
        ("Between-arm contrasts","treatment_arm_change_contrasts","cohort|start_visit|end_visit|signature"),
        ("S9 plotted trajectories","figure_individual_s2_source_data","panel|patient|sample_id|week"),
        ("Randomized plotted means","figure_mean_source_data","panel|arm|outcome|week"),
        ("Randomized frozen reference","frozen_signature_reference","cohort|signature")])
    group("T12","phase4_step9c",[
        ("Treated-only summaries","paired_change_summary","dataset|visit|signature|scope|outcome|sequence"),
        ("Treated-only pairs","paired_patient_changes","dataset|patient|visit|signature"),
        ("Treated-only pairing","pair_dispositions","dataset|patient|visit"),
        ("Treated-only reference","frozen_signature_reference","dataset|signature"),
        ("P38 exclusion","tofacitinib_p38_exclusion_sensitivity","dataset|visit|signature|scope")])
    reference("T12","phase4_step9a/paired_sample_inventory.csv","Historical pairing inventory; definitive analysis sets and validated patient pairs are exported from 9B and 9C.")
    group("T13","phase5_step10",[
        ("Exploratory gene estimates","gene_outcome_estimates","combination|gene|model|contrast"),
        ("Frozen gene inventory","frozen_gene_inventory","gene"),
        ("Gene platform coverage","gene_platform_coverage","cohort|gene"),
        ("Exploratory diagnostics","model_diagnostics","combination|gene|model"),
        ("OSM-OSMR concordance","osm_osmr_step6b_concordance","combination|model|gene|contrast")])
    add("T14 Pooled derivation atlas","phase1_step2b/extended_celltype_specificity.csv","signature|cell_type")
    group("T14","phase6_step11a",[
        ("Oxford donor programmes","oxford_programme_expression","level|programme|donor|population"),
        ("Oxford programme summaries","programme_expression_summary","level|programme|population|measure"),
        ("Oxford donor OSM-OSMR","oxford_osm_osmr_distribution","gene|donor|population"),
        ("Oxford gene summaries","osm_osmr_distribution_summary","gene|population|measure"),
        ("Oxford donor eligibility","donor_state_eligibility","level|donor|population"),
        ("Oxford scoring reference","gene_scoring_reference","programme|gene"),
        ("Oxford feature coverage","h5ad_feature_coverage","matrix|gene")])
    add("T14 Oxford sample flow","phase6_step11a/analytical_sample_flow.csv","analysis",
        selection=lambda r:r["analysis"] in {"Oxford linked UC metadata","Pre-treatment inflamed UC colon/rectum expression"},
        description="Cross-sectional source and expression population only; exclude longitudinal audit rows.")
    add("T14 Oxford selected biopsies","phase6_step11a/oxford_eligible_expression_samples.csv","sample_id",
        columns=["sample_id","Patient","Disease","Site","Inflammation","Treatment","expression_candidate","allcell_h5ad_cells","fibperi_h5ad_cells"],
        description="All eligible biopsies; selected identifiers, eligibility and cell counts only.")
    add_availability()


def add_availability():
    name="Model availability"
    headers=["Table","Cohort or scope","Item","Availability","Reason or source"]
    rows=[
        ["T5","ACT1","M0","Available in T4 Definitive M0","No duplicate ACT1 M0 export in T5."],
        ["T5","ACT1","M1–M4","Unavailable","Baseline Mayo was not deposited."],
        ["T5","Step 5C M3","Inflammation interaction","Structurally inapplicable","M3 contains inflammation main effect only."],
        ["T5","Step 5C A–D","Non-entered coefficient","Structurally inapplicable","A/B omit fibroblast, C omits inflammation; D includes both."],
        ["T6","All endpoints","M1 and M3 curves","Not produced","Verified Step 5D evaluated M0, M2 and M4; ACT1 M0 only."],
        ["T7","ACT1","M1–M4","Unavailable","Baseline Mayo was not deposited."],
        ["T7","INFL_NOFIB","M3/M4, all eligible endpoints","Structurally inapplicable","The revised inflammation score cannot simultaneously be the predictor and its own adjustment covariate."],
        ["T8","Step 7A","Correlation intervals","Not produced","Descriptive Spearman coefficients; no intervals were reported."],
        ["T8","Step 2C","Unique component involving IL11","Non-estimable","No measured component remains on one side after shared-gene removal."],
        ["T9","ACT1","J2/J4","Unavailable","ACT1 has only the M0/J0 comparison."],
        ["T9","Joint analysis","J1/J3","Not produced","Only M0/J0, M2/J2 and M4/J4 were planned."],
        ["T11","UNIFI baseline exposure comparisons","Median difference CI","Not produced","Quartiles describe observed distributions."],
        ["T12","Treated-only singleton strata","Change interval","Non-estimable","One pair cannot support a Student-t interval."],
        ["T12","Tofacitinib","Individual clinical response","Unavailable","No linked individual outcome labels."],
        ["T13","ACT1","M1–M4","Unavailable","ACT1 contributes M0 only."],
        ["T13","Unavailable or non-estimable gene rows","OR, CI, p, q","Refer to row status","Source fields remain blank and source availability and fit status are preserved."],
        ["T14","Oxford TAURUS","Fine-state OSMR export","Not produced","Available OSMR results use published major populations, including fibroblast populations."],
        ["T14","Oxford TAURUS","Donor without total gene signal","Non-estimable contribution","A zero donor-wide gene denominator leaves contribution undefined."],
    ]
    assert len({tuple(r[:3]) for r in rows})==len(rows)
    sheets.append((name,headers,rows))
    checks.append((name,len(rows),len(headers),0,0,0,0))
    manifest.append(dict(worksheet=name,source_path="Editorial crosswalk from definitive source methods and row availability",
        source_rows="",exported_rows=len(rows),composite_key="Table|Cohort or scope|Item",sha256="",
        selection="Documentation only; no analytical estimates",status="Compiled note"))


def write_csv(path,headers,rows):
    with path.open("w",newline="",encoding="utf-8") as file:
        w=csv.writer(file)
        w.writerow(headers)
        w.writerows(rows)


def typed(headers,rows):
    numeric=[]
    for i,k in enumerate(headers):
        observed=[r[i] for r in rows if r[i]!=""]
        numeric.append(k not in IDENTIFIERS and bool(observed) and
                       all(NUMBER.fullmatch(v) for v in observed))
    return [[None if v=="" else (int(v) if re.fullmatch(r"[+-]?\d+",v) else float(v)) if numeric[i]
             else v for i,v in enumerate(row)] for row in rows], numeric


def build_excel(items):
    """Write a compact Excel workbook without the large inspection sidecar."""
    from openpyxl import Workbook
    from openpyxl.cell import _writer
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.table import Table, TableStyleInfo

    book=Workbook()
    book.remove(book.active)
    body=Font(name="Helvetica Neue",size=10,color="1D2831")
    heading=Font(name="Helvetica Neue",size=10,bold=True,color="FFFFFF")
    fill=PatternFill("solid",fgColor="24445D")
    head_align=Alignment(wrap_text=True,vertical="center")
    text_align=Alignment(vertical="center")
    wrap_align=Alignment(wrap_text=True,vertical="center")
    numeric_align=Alignment(horizontal="right",vertical="center")
    default_string=_writer.safe_string

    def exact_numeric_string(value):
        return repr(value) if isinstance(value,float) else default_string(value)

    for item in items:
        sheet=book.create_sheet(item["name"])
        sheet.sheet_view.showGridLines=False
        sheet.freeze_panes="B2" if item["name"].startswith("T2") else "A2"
        sheet.row_dimensions[1].height=42
        for line,height in item["heights"]:
            sheet.row_dimensions[line+1].height=height
        for column,width in enumerate(item["widths"],1):
            sheet.column_dimensions[get_column_letter(column)].width=width
        for i,row in enumerate(item["rows"],1):
            for j,value in enumerate(row,1):
                cell=sheet.cell(i,j,value)
                if isinstance(value,str):
                    cell.data_type="s"
                if i==1:
                    cell.font=heading
                    cell.fill=fill
                    cell.alignment=head_align
                else:
                    cell.font=body
                    fmt=item["formats"][j-1]
                    if fmt:
                        cell.alignment=numeric_align
                        cell.number_format=fmt
                    else:
                        cell.alignment=wrap_align if item["widths"][j-1]>=40 else text_align
        table=Table(displayName=f"Supplement{item['index']}",ref=sheet.dimensions)
        table.tableStyleInfo=TableStyleInfo(name="TableStyleLight9",showRowStripes=True)
        sheet.add_table(table)
    # openpyxl's default numeric serializer rounds to sixteen significant digits.
    # Retain shortest round-trip decimal strings in the OOXML numeric cells.
    _writer.safe_string=exact_numeric_string
    try:
        book.save(OUT/"Supplementary_tables.xlsx")
    finally:
        _writer.safe_string=default_string


def format_item(index,name,headers,rows):
    values,numeric=typed(headers,rows)
    widths=[]
    formats=[]
    for j,key in enumerate(headers):
        if numeric[j]:
            widths.append(max(13,min(25,6+len(key)*.75)))
            nonempty=[r[j] for r in values if r[j] is not None]
            integer=all(isinstance(v,int) or v.is_integer() for v in nonempty)
            probability_test=bool(re.search(r"(^p_|p_value|^q_|_bh$|^p$|^fdr)",key))
            formats.append("0" if integer else "0.00E+00" if probability_test else "0.0000")
        else:
            longest=max((len(r[j]) for r in rows),default=0)
            widths.append(max(15,min(82,max(len(key)+4,longest+3))))
            formats.append("")
    heights=[]
    for i,row in enumerate(rows,1):
        wrap=max([math.ceil(len(v)/(widths[j]*.84)) for j,v in enumerate(row) if widths[j]>=40 and not numeric[j]] or [1])
        if wrap>1:
            heights.append((i,min(350,15*wrap+4)))
    return dict(name=name,index=index,rows=[headers,*values],widths=widths,formats=formats,heights=heights)


def verify(items):
    workbook=load_workbook(OUT/"Supplementary_tables.xlsx",read_only=False,data_only=False)
    assert workbook.sheetnames==[item["name"] for item in items]
    numeric_count=0
    max_ulp=0
    for item,sheet in zip(items,workbook.worksheets):
        expected=item["rows"]
        actual=list(sheet.values)
        assert len(actual)==len(expected) and sheet.max_column==len(expected[0]),sheet.title
        assert sheet.freeze_panes in {"A2","B2"},sheet.title
        assert len(sheet.tables)==1 and next(iter(sheet.tables.values())).autoFilter is not None
        for i,(wanted,observed) in enumerate(zip(expected,actual),1):
            for j,(want,got) in enumerate(zip(wanted,observed),1):
                if isinstance(want,(int,float)):
                    assert isinstance(got,(float,int)) and not isinstance(got,bool),(sheet.title,i,j,want,got)
                    ulp=abs(float(want)-float(got))/math.ulp(float(want))
                    max_ulp=max(max_ulp,ulp)
                    assert ulp<=1,(sheet.title,i,j,want,got,ulp)
                    numeric_count+=1
                else:
                    assert got==want,(sheet.title,i,j,want,got)
    workbook.close()
    return numeric_count,max_ulp


def final():
    assemble()
    contents=[]
    for ident,row in inventory.items():
        tabnames="; ".join(n for n,_,_ in sheets if n.split()[0]==ident)
        contents.append([ident,row["title"],row["available_variables"],tabnames])
    contents.append(["Notes","Model availability","Structural omissions and missing or unavailable estimates","Model availability"])
    sheets.insert(0,("Contents",["Table","Title","Description","Worksheets"],contents))
    manifest.insert(0,dict(worksheet="Contents",source_path="figures/Updated_table_source_inventory.csv",
        source_rows=len(inventory),exported_rows=len(contents),composite_key="Table",
        sha256=hashlib.sha256((ROOT/"figures/Updated_table_source_inventory.csv").read_bytes()).hexdigest(),
        selection="Editorial index and availability pointer",status="Compiled index"))
    checks.insert(0,("Contents",len(contents),4,0,0,0,0))
    items=[]
    for index,(name,headers,rows) in enumerate(sheets):
        write_csv(CSV/(name+".csv"),headers,rows)
        with (CSV/(name+".csv")).open(newline="",encoding="utf-8") as file:
            assert list(csv.reader(file))==[headers,*rows]
        items.append(format_item(index,name,headers,rows))
    h=list(manifest[0])
    write_csv(OUT/"table_source_manifest.csv",h,[[r[k] for k in h] for r in manifest])
    build_excel(items)
    numeric,ulp=verify(items)
    report(numeric,ulp)
    archive=OUT/"Supplementary_tables_review_package.zip"
    delivered=sorted(p for p in OUT.rglob("*") if p.is_file() and p!=archive)
    with ZipFile(archive,"w",ZIP_DEFLATED) as z:
        for p in delivered:
            z.write(p,p.relative_to(OUT))
    with ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(z.read(str(p.relative_to(OUT)))==p.read_bytes() for p in delivered)
    print(f"{len(items)} worksheets, {numeric:,} numeric cells, {len(delivered)} verified ZIP entries")


def report(numeric,ulp):
    from urllib.parse import quote
    locations=dict(zip(inventory,[
        "Figure 2, S1","Figure 2, S1","Figure 3, S2–S3","Figure 4, S4; old S5",
        "Figure 5, S5–S6","Figure 5, S7a–b; old S8c–f","Figure 6; old S9a–d",
        "Figure 2, Figure 6, S1, S8","Figure 6; old S11a–d","Figure 6 historical context; old S12",
        "Figure 7","Figure 7, S9","Exploratory numerical supplement","Figure 2, S1 and S10",
    ]))
    caveats={
        "T1":"Selection flags describe original derivation. Historical definitions, aliases and unresolved provenance are retained.",
        "T2":"Membership and availability are separate binary indicators. A defined gene can be absent on all three platforms.",
        "T3":"Lamina propria neutrophil grading remains unresolved. V0–V5 refer to severity decomposition. The historical 20-gene overlap sensitivity and revised 17-gene score describe different questions.",
        "T4":"The deposited UNIFI healing and remission labels are distinct, and the deposited healing definition could not be established. Univariable arm and joint M0 rows are preserved separately for their respective inference families. Step 5A concordance documents numerical agreement.",
        "T5":"M0 uses score, arm and their interaction. M1 adds Mayo, M2 adds Mayo × arm, M3 adds revised inflammation and M4 adds inflammation × arm. Step 5C carries model n, events and convergence. Use its same-endpoint population sheet for arm counts. No separate Step 5C warning field exists in the source result table. ACT1 M0 appears once in T4.",
        "T6":"Probabilities are marginally standardized over each endpoint population. Absolute benefit is active minus placebo probability at the same score. Bounds are pointwise 95% parametric coefficient-draw intervals using 4,000 paired draws. This does not estimate observed effects within randomized biomarker-defined subgroups. The two complete 1,200-row grids are repository references in the manifest.",
        "T7":"INFL_NOFIB stops at M2 because it would otherwise be both predictor and adjustment covariate. ACT1 has M0 only. Biological order follows the approved inventory, irrespective of estimates.",
        "T8":"Removing shared genes from both scores and partial Spearman adjustment using the original definitions are separate operations. Step 7A and the Step 2C correlations have no CIs. The full Step 6A concordance tables remain in the repository.",
        "T9":"M0/J0, M2/J2 and M4/J4 are matched tiers. J models include S2 and one OSM measure, each with its own interaction. Wald bounds use model covariance. Preserve collinearity and sparse-data flags. Conditional estimates do not establish pathway direction or mediation.",
        "T10":"Historical Firth logistic regression uses project S1 (INFLAMMATORY_FIBROBLAST), and historical 20-gene INFLAMMATION as an adjustment covariate except when it is the predictor. These are treated-only associations: PROgECT week-6 mucosal healing, Leuven deposited infliximab response (weeks 4–6 in the cohort description) and GEMINI/Leuven deposited follow-up R/NR labels (W6, W12 and W52 under the historical visit-string rule). The GSE73661 infliximab rows are excluded because of possible Leuven overlap and remain in the unchanged source.",
        "T11":"Prior exposure is recorded treatment history. It does not document treatment failure. Baseline median differences have no reported CI. Sparse exposed placebo remission results retain their flags.",
        "T12":"Change is follow-up minus the same patient’s baseline score on the frozen cohort scale. Welch contrasts are active minus placebo in visit-specific pairs. The 22-patient complete ACT1 set is distinct. Vedolizumab visits reuse some people and differ in sequences; the two infliximab releases may overlap. The P38 exclusion preserves the frozen reference and P39 lacks week-24 expression.",
        "T13":"Exploratory fixed gene universe. M0–M4 and ACT1 M0 only. Row status distinguishes unavailable and non-estimable genes. Preserve BH family sizes and nominal results separately.",
        "T14":"Garrido-Trigo reference data are pooled cell-group characterization for Figure 2 and S1, with a derivation-atlas limitation. Oxford S10 points represent donor-population pseudobulks (39 eligible biopsies from 21 UC donors). Biopsies are pooled within donor; cell counts are denominators, not replicates. OSM/OSMR expression, detection and contribution use different denominators. Major fibroblast labels exist for OSMR, but a separate fine-state OSMR export was not produced. No spatial results or archived Oxford longitudinal analyses enter the workbook.",
    }
    lines=["# Supplementary table guide","",
        "This workbook accompanies seven main figures and S1–S10, with S7a and S7b separate graphics. Former Figure 8 is now S10. All spatial transcriptomic work remains in its separate archive.","",
        "**Columns and contrasts.** Headers retain stable source identifiers. n and events denote analysed patients and favourable outcomes for the row’s endpoint. Arm-specific extensions supply arm denominators. or_drug and or_placebo are within-arm associations per baseline score SD. or_interaction is their ratio where fitted. lo/hi and ci_low/ci_high identify separate bounds. p is nominal unless specified and q is the original BH-adjusted result. q1/q3 define the IQR and are not confidence limits. CIs quantify uncertainty for the stated estimand. Permutation reference ranges characterize simulated null distributions; no spatial permutation results appear here.","",
        "**Abbreviations and units.** OR, odds ratio; CI, confidence interval; IQR, interquartile range; SD, standard deviation; BH, Benjamini–Hochberg; ML, maximum likelihood; VIF, variance inflation factor; CPM, counts per million; W, week. Probabilities, risks and risk differences are proportions unless the source labels percentage points. Signature association ORs are per cohort baseline SD. Longitudinal molecular change is in frozen baseline-cohort score SDs.","",
        "**Blank fields and precision.** Blank estimates and bounds are preserved. The Model availability sheet distinguishes structural omissions and analyses not performed. Source diagnosis/status and precision flags identify non-estimable and unstable rows. Excel numeric cells retain the source values to workbook floating-point precision and use display formatting. The CSV exports preserve the full original decimal strings.","",
        "[Source manifest](table_source_manifest.csv) · [Verification](numerical_verification_report.md) · [Final figure legends](../figures/Supplementary_figure_legends.md) · [Approved mapping](../supplementary_consolidation/01_figure_mapping.csv)",""]
    for ident,row in inventory.items():
        lines.extend([f"## {ident} — {row['title']}","",f"**Figures:** {locations[ident]}.","",
                      f"**Population:** {row['analytical_populations']}.","",
                      f"**Columns:** {row['available_variables']}.","",
                      f"**Methods:** {row['models_or_scoring']}.","",caveats[ident],"","Sources by worksheet",""])
        for src in manifest:
            if src["worksheet"].split()[0]!=ident:
                continue
            link=quote("../"+src["source_path"],safe="/.")
            lines.append(f"- **{src['worksheet']}** · {src['selection']}. [Original source]({link})")
        lines.append("")
    (OUT/"Supplementary_table_guide.md").write_text("\n".join(lines)+"\n")
    lines=[
        "# Numerical verification","",
        f"Verified Excel and CSV round trips for {len(checks)} worksheets and {numeric:,} numeric Excel cells. Maximum numeric XML read-back difference was {ulp:g} binary float ULP. CSV exports retain original decimal strings. Counts of bounds and count constraints below are numbers of column pairs checked in every eligible row.","",
        "| Worksheet | Exported rows | Columns | CI bound pairs | Count constraints | Source blanks | Exact duplicate rows |",
        "|---|---:|---:|---:|---:|---:|---:|"]
    for n,r,c,b,k,m,d in checks:
        lines.append(f"| {n} | {r} | {c} | {b} | {k} | {m} | {d} |")
    lines.extend(["","The [source manifest](table_source_manifest.csv) supplies source and exported row counts, composite keys, selections and source hashes. Composite keys are unique within each data worksheet. All available bound pairs are ordered; event and observation denominators were checked when fields coexist.","",
        "## Duplicate records and versions","",
        "- Step 4 separate-arm and Step 5A M0 have overlapping estimands. Their confidence and multiplicity fields and the individual Step 5A concordance records are preserved.",
        "- Step 5C M0 and Step 6B overlapping fibroblast definitions intentionally repeat model estimates, with Step 6B concordance recorded. Step 7B separate references repeat Step 6B estimates and are retained beside matched J-series outputs. Step 10 OSM and OSMR agreement has its own concordance sheet.",
        "- Step 5C A/B inflammation-only rows repeat for each fibroblast label and C rows repeat across inflammation versions. The absent predictor is structurally inapplicable.",
        "- Earlier 5B estimates and the historical standalone inflammation provenance row are indexed but do not replace final 5C and audit-corrected A–D models. T6 uses only the verified rebuild. Plot summaries intentionally duplicate selected estimates.",
        "- Oxford donor points and summaries are distinct reporting levels. Only pretreatment characterization enters T14. Spatial analyses and archived Oxford longitudinal results remain outside the workbook.","",
        "## Figure traceability and archive destinations","",
        "| Figures | Numerical destination |","|---|---|",
        "| Figure 1 | Cohort context in T4/T5 analytical populations |",
        "| Figure 2 and S1 | T1/T2 definitions and membership; T8 cohort matrices and nonoverlap; T14 atlas data |",
        "| Figure 3 and S2/S3 | T3 severity measures, correlations, shared-gene sensitivity and nested models |",
        "| Figure 4 and S4 | T4 arm results, counts and definitive M0 |",
        "| Figure 5 and S5/S6/S7a/S7b | T5 full adjustment and inflammation sensitivity; T6 percentile results and two complete grid files in manifest |",
        "| Figure 6 and S8 | T7 comparative results; T8 scatter, full and partial rank correlations and shared-gene sensitivity; T9 joint estimates; T10 historical cohorts |",
        "| Figure 7 and S9 | T11 prior exposure, T12 paired and figure-source trajectories |",
        "| S10 (former Figure 8) | T14 Oxford cross-sectional expression, detection and donor-state eligibility |","",
        "Old S5 maps to T4, S8c–f to T6, S9a–d to T7, S11a–d to T9 and S12 to T10. Old S1A provenance remains in T1/T2 and the UNIFI scatter values removed from old S10a remain in T8. Underlying numerical sources are identified. The consolidation found no separately frozen exact S2 smoother/point file, S3B plot-value export or S4 plotted point file. Related builders, numerical results and baseline data sources remain documented; values were not inferred from graphics.",""])
    (OUT/"numerical_verification_report.md").write_text("\n".join(lines))
    (OUT/"supplementary_table_checkpoint.md").write_text(f"""# Final supplementary numerical tables checkpoint

**Workbook assembly and verification complete.** The workbook contains T1–T14 with {len(checks)} worksheets including contents and model availability. T1 and T2 reuse the approved source cells verbatim in CSV and as typed Excel values. Full Step 5D probability and benefit grids are identified in the guide and manifest. Spatial analyses are excluded. Former Figure 8 is represented as the Oxford cross-sectional S10 in T14.

The [verification report](numerical_verification_report.md) records row counts, key and numeric checks, interval checking, legacy-source exclusions and removed figure destinations. [Table guide](Supplementary_table_guide.md) · [Source manifest](table_source_manifest.csv)

## Outstanding source limits

- No frozen exact plotting export was recovered for S2’s smoothers and points, old S3B’s plotted values or S4’s distributions. Their approved numerical analysis sources are recorded. No plotted values were reconstructed.
- The UNIFI deposited mucosal-healing label and lamina propria neutrophil grading remain unresolved. Historical signature provenance qualifications remain in T1.
- No ACT1 adjusted models exist. No Step 5D M1/M3 curves or fine-state OSMR export were produced. Source non-estimable rows, sparse groups and missing bounds remain flagged or blank.
- The historical GSE73661 infliximab rows are excluded from T10 as in the approved historical display because of potential Leuven cohort overlap.

No statistical analysis, model fitting, interval recalculation, manuscript rewriting or changes to the analytical archive were performed.
""")

if __name__=="__main__":
    final()
