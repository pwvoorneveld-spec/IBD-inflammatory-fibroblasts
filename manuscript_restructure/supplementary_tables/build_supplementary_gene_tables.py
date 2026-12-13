"""Assemble the manuscript gene-set tables from frozen definitions and coverage sources."""

import ast
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parent.parent
RESTRUCTURE = Path("manuscript_restructure")
STEP2 = RESTRUCTURE / "phase1_step2"
STEP2B = RESTRUCTURE / "phase1_step2b"
STEP2C = RESTRUCTURE / "phase1_step2c"
STEP6A = RESTRUCTURE / "phase3_step6a"
STEP6B = RESTRUCTURE / "phase3_step6b"
TRIALS = {"UNIFI": "GPL13158", "PURSUIT": "GPL13158", "ACT1": "GPL570"}
S1 = "Supplementary_Table_S1_signature_definitions"
S2 = "Supplementary_Table_S2_gene_membership"
HEADER = [
    "Manuscript display name", "Internal identifier", "Biological category",
    "Original signature name", "Source publication or dataset", "DOI, PMID or accession",
    "Derivation method", "Treatment outcomes used in gene selection",
    "Number of defined genes", "Complete alphabetical gene list", "Original scoring method",
    "Scoring method implemented in this study", "Genes measured in UNIFI",
    "Genes measured in PURSUIT", "Genes measured in ACT1",
    "Relevant manuscript figures or analyses", "Methodological qualifications",
]
SOURCE_LOG = set()


def read(path, use):
    SOURCE_LOG.add((str(path), use))
    with (PROJECT / path).open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def indexed(rows, key):
    result = {row[key]: row for row in rows}
    assert len(result) == len(rows), key
    return result


def group_membership(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["signature"]].append(row)
    result = {}
    for name, members in groups.items():
        ordered = sorted(members, key=lambda row: int(row["rank"]))
        assert [int(r["rank"]) for r in ordered] == list(range(1, len(ordered) + 1)), name
        assert len({r["gene"] for r in ordered}) == len(ordered), name
        result[name] = {r["gene"]: int(r.get("weight_sign", 1)) for r in ordered}
    return result


def literal(path, name):
    SOURCE_LOG.add((str(path), f"Verify frozen analytical literal {name}"))
    tree = ast.parse((PROJECT / path).read_text())
    for item in tree.body:
        if isinstance(item, ast.Assign) and any(isinstance(v, ast.Name) and v.id == name for v in item.targets):
            return ast.literal_eval(item.value)
    raise ValueError(f"{path}: missing {name}")


def matrix_genes():
    result = {}
    for cohort in TRIALS:
        path = Path("data") / f"{cohort}_expr.csv.gz"
        SOURCE_LOG.add((str(path), "Read exact processed matrix row identifiers for availability; no expression values used"))
        with gzip.open(PROJECT / path, "rt", newline="") as file:
            reader = csv.reader(file)
            next(reader)
            genes = [row[0] for row in reader]
        assert len(set(genes)) == len(genes), cohort
        result[cohort] = set(genes)
    return result


def outcomes(name, source):
    if name.startswith(("Thomas_UC_", "TOP3_")) or name in {"Arijs-5", "Li-5"}:
        return "Yes"
    if name in {"S2", "S3", "IL11", "OSM", "OSMR", "IL13RA2", "Fibroblast_identity_25",
                "Friedrich_M4", "Friedrich_M5", "INFLAMMATORY_MONOCYTE_MACROPHAGE",
                "S2_legacy_dynamic25"} or source.startswith("No. External atlas"):
        return "No"
    return "Unresolved"


def verified_ids(name, literature, row):
    verified = literature.get("doi", "").strip()
    parts = verified.split("; ") if verified.startswith("10.") else []
    if name.startswith("Thomas_UC_"):
        parts.append("GSE282122")
    if name in {"OSM","OSMR"}:
        parts.extend(["PMID 28368383", "PMID 33624092"])
    if name == "TREM1":
        parts.extend(["PMID 29618496", "PMID 42420283"])
    if name in {"S2", "S3", "Fibroblast_identity_25", "INFLAMMATORY_MONOCYTE_MACROPHAGE",
                "S2_legacy_dynamic25"} or row["family"] == "Atlas cell type":
        if not parts:
            parts.append("10.1038/s41467-023-40156-6")
        parts.append("GSE214695")
    return "; ".join(dict.fromkeys(parts)) or "—"


def definition_type(name, family):
    if name.startswith("Thomas_UC_"):
        return "Project-scored unsigned subset of published state-specific differential-expression results."
    if name.startswith("Friedrich_"):
        return "Published WGCNA membership with project mean-z scoring."
    if name in {"Arijs-5", "Li-5"}:
        return "Published response-selected genes with project mean-z scoring."
    if name in {"IL11", "OSM", "OSMR", "IL13RA2"}:
        return "Single-gene measure. Prior response studies motivated some candidates."
    if family == "Atlas cell type" or name in {"S2", "Fibroblast_identity_25", "INFLAMMATORY_MONOCYTE_MACROPHAGE"}:
        return "Project definition derived from published atlas marker ranks. The source-atlas profile is derivation context."
    if name.startswith(("H_", "STAT3H_", "IFNGH_")):
        return "Project-filtered or partitioned pathway programme. Membership follows the frozen local definitions."
    return "Project-derived definition or adaptation."


def study_score(name, row):
    score = row["step6a_scoring_method"]
    if name == "S2_legacy_dynamic25":
        return score
    if name == "SWITCH":
        return "Signed mean of within-baseline z-scores: +OSMR, −IL11RA, then standardized."
    if name in {"S2","S1","OSM","OSMR","OSM_AXIS","Fibroblast_identity_25","INFL_NOFIB","EPITHELIAL_DIFFERENTIATION"}:
        score += ". Steps 9B–9C freeze gene-wise and final-score parameters at the eligible cohort baseline."
    if name in {"S2","Fibroblast_identity_25"}:
        score += " Oxford supplementary candidates use donor pseudobulk log₂(CPM + 1) and a shared reference across cell states."
    return score


def write_csv(name, header, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    literature = indexed(read(STEP2B / "literature_signature_inventory.csv", "Publication, identifier, construction and scoring provenance"), "signature")
    step2b = group_membership(read(STEP2B / "verified_signature_gene_lists.csv", "Verify all 16 Step 2C definitions"))
    step2c = indexed(read(STEP2C / "Figure2_source_tables/panelA_signature_overview.csv", "Determine approved Figure 2 scope and gene counts"), "signature")
    inventory = indexed(read(STEP6A / "molecular_signature_inventory.csv", "Frozen aliases, provenance, description and historical scoring"), "signature")
    members = group_membership(read(STEP6A / "verified_gene_membership.csv", "Definitive membership and signed weights"))
    approval = indexed(read(STEP6B / "approved_signature_inventory.csv", "Preserve approved comparative names, categories and order"), "signature")
    correlations = read(STEP6A / "signature_correlations.csv", "Identify every programme plotted in supplementary concordance heatmaps")
    plotted = {r[k] for r in correlations for k in ("signature_1", "signature_2")}
    assert len(plotted) == 92 and set(step2c) | set(approval) <= plotted

    for name in plotted:
        row = inventory[name]
        assert row["status"] == "Scored"
        assert set(row["gene_membership"].split(";")) == set(members[name])
        assert int(float(row["n_genes"])) == len(members[name])
    for name, row in step2c.items():
        assert members[name] == step2b[name] and int(float(row["n_genes"])) == len(members[name])

    json_path = Path("scripts/gene_sets.json")
    SOURCE_LOG.add((str(json_path), "Verify original mechanism sets, S1 alias and historical inflammation"))
    original = json.loads((PROJECT / json_path).read_text())
    for name in plotted & set(original):
        assert tuple(members[name]) == tuple(original[name]), name
    assert tuple(members["S1"]) == tuple(original["INFLAMMATORY_FIBROBLAST"])
    assert tuple(members["INFL_NOFIB"]) == tuple(literal(
        RESTRUCTURE / "phase2_step5c/build_step5c_inflammation.py", "INFL_GENES"))
    assert tuple(members["INFLAMMATION"]) == tuple(literal(
        RESTRUCTURE / "phase2_step5c_supplementary/build_supplementary.py", "INFL20"))
    markers_path = Path("data/reference/sc_ref_markers.json")
    SOURCE_LOG.add((str(markers_path), "Verify fixed S2 and Generic fibroblasts against their ranked atlas sources"))
    atlas = json.loads((PROJECT / markers_path).read_text())
    assert tuple(members["S2"]) == tuple(atlas["Inflammatory fibroblast"][:25])
    assert tuple(members["Fibroblast_identity_25"]) == tuple(atlas["Fibroblast"][:25])
    principal = ("S1","S2","S3","IL11","Arijs-5","Li-5")
    assert all(not set(members[n]) & set(members["INFL_NOFIB"]) for n in principal)

    available = matrix_genes()
    coverage = read(STEP6A / "platform_coverage.csv", "Validate processed availability and archive missing genes")
    coverage_keys = {(r["cohort"],r["signature"]): r for r in coverage}
    assert all((c,n) in coverage_keys for c in TRIALS for n in plotted)
    for row in coverage:
        name, cohort = row["signature"], row["cohort"]
        if name in plotted:
            genes = set(members[name])
            assert TRIALS[cohort] == row["platform"]
            assert len(genes & available[cohort]) == int(row["n_mapped"])
            assert genes - available[cohort] == set(filter(None,row["missing_genes"].split(";")))
            assert int(row["n_mapped"]) == int(row["n_scored"]), row
    for row in read(STEP2B / "extended_platform_coverage.csv", "Independent approved coverage check for Step 2C"):
        cohort, name = row["representative_cohort"], row["signature"]
        if cohort in TRIALS and name in step2c:
            assert len(set(members[name]) & available[cohort]) == int(row["n_genes_mapped"])
    for row in read(RESTRUCTURE / "phase1_step3/severity_signature_coverage.csv", "Cross-check baseline severity definitions and coverage"):
        name, cohort = row["signature"], row["cohort"]
        name = {"Molecular_inflammation_17":"INFL_NOFIB","Molecular_inflammation_20":"INFLAMMATION",
                "Epithelial_differentiation_10":"EPITHELIAL_DIFFERENTIATION"}.get(name,name)
        if name in members and cohort in TRIALS:
            assert len(members[name]) == int(row["n_genes_defined"])
            assert len(set(members[name]) & available[cohort]) == int(row["n_genes_measured"])
    for step in ("phase4_step9b","phase4_step9c"):
        for row in read(RESTRUCTURE / step / "frozen_gene_reference.csv", "Verify frozen longitudinal referenced genes are within the definitive sets"):
            assert row["gene"] in members[row["signature"]]
    for row in read(RESTRUCTURE / "phase5_step10/frozen_gene_inventory.csv", "Verify the exploratory universe uses existing definitions only"):
        for name in ("S1","S2","S3","Li-5","OSM","OSMR"):
            assert (row["gene"] in members[name]) == (row[name] == "True")

    legacy = "S2_legacy_dynamic25"
    historical_coverage = read(STEP2 / "platform_coverage.csv", "Historical S2 technical comparison, using the exact archived scored lists")
    legacy_rows = [r for r in historical_coverage if r["signature"] == legacy and r["platform"] in {"GPL13158","GPL570","GPL6244"}]
    assert len(legacy_rows) == 3 and len({r["present_genes"] for r in legacy_rows}) == 1
    members[legacy] = dict.fromkeys(legacy_rows[0]["present_genes"].split(";"),1)
    assert len(members[legacy]) == 25 and all(set(members[legacy]) <= a for a in available.values())
    inventory[legacy] = dict(historical_exact_name_or_alias=legacy, family="Historical technical sensitivity",
        provenance="Step 2 platform coverage; GSE214695 ranked IAF atlas list",
        biological_rationale="Historical first 25 available markers from the ranked atlas top-50 list.",
        original_scoring_method="Mean of available within-cohort gene z-scores.",
        outcome_contribution_to_construction="Outcome-free atlas rank and platform availability rule.",
        step6a_scoring_method="Historical reconstruction only, using the exact archived 25 measured genes on these three platforms.")

    order = list(dict.fromkeys([*approval, *step2c, "INFLAMMATION", legacy, *(n for n in inventory if n in plotted)]))
    groups = defaultdict(list)
    for name in order:
        fingerprint = tuple(sorted(members[name].items()))
        groups[fingerprint].append(name)
    aliases = {names[0]: names[1:] for names in groups.values() if len(names) > 1}
    order = [names[0] for names in groups.values()]
    assert len(order) == 89
    assert set(order) | {a for names in aliases.values() for a in names} == plotted | {legacy}
    for path in (RESTRUCTURE / "01_research_framework.md",
                 RESTRUCTURE / "phase7_step13a/proposed_main_figure_panels.md",
                 RESTRUCTURE / "phase7_step13a/supplementary_material_inventory.md"):
        assert (PROJECT/path).is_file()
        SOURCE_LOG.add((str(path), "Manuscript figure scope and placement"))

    for path, role in (
        (Path("results/literature_overlap_v1/literature_overlap.md"), "Verified contextual PMIDs for OSM, OSMR and TREM1; these references do not define project gene lists"),
        (STEP6A / "historical_hallmark_source.gmt", "Archived Hallmark inputs for locally filtered programme definitions"),
        (STEP6A / "build_step6a_inventory.py", "Provenance and scoring for frozen Step 6A definitions"),
        (STEP6B / "build_step6b.py", "Approved comparative inventory"),
    ):
        if (PROJECT/path).is_file():
            SOURCE_LOG.add((str(path), role))

    records=[]
    for name in order:
        row = inventory[name]
        lit = literature.get(name, {})
        also = aliases.get(name, [])
        notes = [definition_type(name,row["family"]), row["outcome_contribution_to_construction"]]
        if lit.get("notes"):
            notes.append(lit["notes"])
        if also:
            notes.append("Identical signed membership in Step 6A under: " + ", ".join(also) + ".")
            notes.extend(f"{a}: {inventory[a]['provenance']}. Historical scoring: {inventory[a]['original_scoring_method']}" for a in also)
        if name in {"OSM","OSMR"}:
            notes.append("West et al. 2017 and Verstockt et al. 2021 provide prior single-transcript clinical context.")
        if name == "TREM1":
            notes.append("Gaujoux et al. 2019 and Andrade et al. 2026 provide pathway context. The v1 list is project-defined.")
        if name == "INFLAMMATION":
            notes.append("Historical 20-gene sensitivity; SAA1 is defined but unavailable in all three matrices.")
        if name == "INFL_NOFIB":
            notes.append("Revised 17-gene covariate excludes MMP1, MMP3 and CHI3L1. SAA1 is unavailable in all three matrices.")
        if name == legacy:
            notes.append("Historical scored implementation substitutes SOX11 for the unavailable AC093772.1. Fixed S2 retains AC093772.1.")
        if name.startswith("Thomas_UC_"):
            notes.append("Source coefficient direction was unresolved and was not used as a scoring weight.")
        placements = ["Supplementary Step 6A concordance"] if name in plotted else ["Step 2 historical technical validation"]
        if name in step2c:
            placements.insert(0,"Figure 2; Steps 3–5 where applicable")
        if name in approval:
            placements.insert(0,"Figure 6; Step 6B")
        if name in {"S2","S1","Li-5"}:
            placements.append("Figures 3–5; Step 5D; Step 7A")
        if name in {"S2","OSM","OSMR","OSM_AXIS"}:
            placements.append("Steps 7A–7B and 8B")
        if name in {"S2","S1","OSM","OSMR","OSM_AXIS","Fibroblast_identity_25","INFL_NOFIB","EPITHELIAL_DIFFERENTIATION"}:
            placements.append("Figure 7; Steps 8A and 9B–9C")
        if name in {"S2","S1","S3","Li-5","OSM","OSMR"}:
            placements.append("Step 10 exploratory gene universe")
        if name in {"INFLAMMATION","INFL_NOFIB"}:
            placements.append("Figure 3 or supplement; Step 5C adjustment/sensitivity as applicable")
        if name == "EPITHELIAL_DIFFERENTIATION":
            placements.append("Figure 3")
        display = {"INFLAMMATION":"Inflammation (historical 20 genes)",legacy:"S2 (historical dynamic 25)"}
        genes = set(members[name])
        records.append([
            approval.get(name,{}).get("display_name",display.get(name,step2c.get(name,{}).get("display_name",name))),
            name, approval.get(name,{}).get("biological_group", "Inflammatory fibroblast-related" if name in principal else row["family"]),
            " / ".join(dict.fromkeys([row["historical_exact_name_or_alias"], *also])),
            lit.get("publication_or_origin") or (
                row["provenance"] + "; West et al. 2017 and Verstockt et al. 2021"
                if name in {"OSM","OSMR"} else row["provenance"]
            ), verified_ids(name,lit,row),
            row["biological_rationale"], outcomes(name,row["outcome_contribution_to_construction"]),
            len(genes), "; ".join(sorted(genes)), row["original_scoring_method"], study_score(name,row),
            *(len(genes & available[c]) for c in TRIALS), "; ".join(placements), " ".join(notes),
        ])

    genes = sorted(set().union(*(members[n] for n in order)))
    matrix = [[g, *(int(g in available[c]) for c in TRIALS), *(int(g in members[n]) for n in order)] for g in genes]
    for j, name in enumerate(order, 4):
        assert sum(r[j] for r in matrix) == len(members[name])
        for k, cohort in enumerate(TRIALS,1):
            assert sum(r[j] * r[k] for r in matrix) == records[j-4][11+k]
    assert "AC093772.1" in genes and "SAA1" in genes
    missing_all = [r[0] for r in matrix if not any(r[1:4])]
    matrix_header = ["Gene", *(f"Available in {c}" for c in TRIALS), *order]

    write_csv(S1+".csv", HEADER, records)
    write_csv(S2+".csv", matrix_header, matrix)
    write_csv("source_manifest.csv", ["Source path (project-relative)", "Role"], sorted(SOURCE_LOG))
    build_workbooks(HEADER, records, matrix_header, matrix)
    verify_workbook(S1, HEADER, records)
    verify_workbook(S2, matrix_header, matrix)
    write_reports(len(genes), missing_all, aliases, inventory)


def build_workbooks(header, records, matrix_header, matrix):
    """Pass the same typed rows written to CSV to the workbook formatter."""
    configured = os.environ.get("CODEX_SPREADSHEET_DEPENDENCIES")
    if not configured:
        raise RuntimeError("Set CODEX_SPREADSHEET_DEPENDENCIES to the Artifact Tool Node dependency directory.")
    deps = Path(configured)
    node = deps/"bin/node"
    tool = deps/"node_modules/@oai/artifact-tool"
    if not node.exists() or not tool.exists():
        raise RuntimeError("Set CODEX_SPREADSHEET_DEPENDENCIES to the Artifact Tool Node dependency directory.")
    javascript = r"""
import fs from 'node:fs/promises';
import {Workbook, SpreadsheetFile} from '@oai/artifact-tool';

const input = JSON.parse(await fs.readFile(process.argv[2], 'utf8'));
const out = process.argv[3];
for (const [pos, spec] of input.entries()) {
  const book = Workbook.create();
  const sheet = book.worksheets.add(pos === 0 ? 'S1 Signature definitions' : 'S2 Membership');
  const data = spec.rows;
  const height = data.length;
  const width = data[0].length;
  sheet.showGridLines = false;
  sheet.getRangeByIndexes(0, 0, height, width).values = data;
  const range = sheet.getRangeByIndexes(0, 0, height, width);
  const title = sheet.getRangeByIndexes(0, 0, 1, width);
  const table = sheet.tables.add(range.address.split('!').at(-1), true,
      pos === 0 ? 'SignatureDefinitions' : 'GeneMembership');
  table.style = 'TableStyleMedium2';
  table.showFilterButton = true;
  range.format.font.name = 'Helvetica Neue';
  range.format.font.size = 10;
  range.format.verticalAlignment = 'center';
  title.format.wrapText = true;
  title.format.font.bold = true;
  title.format.font.color = '#FFFFFF';
  title.format.fill = '#24445D';
  if (pos === 0) {
    range.format.wrapText = true;
    const widths = [30, 30, 27, 38, 51, 35, 55, 22, 16, 86, 54, 60, 16, 16, 16, 41, 70];
    for (const [i, size] of widths.entries()) {
      sheet.getRangeByIndexes(0, i, height, 1).format.columnWidth = size;
    }
    const numeric = [8, 12, 13, 14];
    for (const column of numeric) {
      sheet.getRangeByIndexes(1, column, height - 1, 1).format.horizontalAlignment = 'center';
    }
    for (let i = 1; i < height; i++) {
      const wrapped = Math.max(...data[i].map((v, j) => Math.ceil(String(v).length / (widths[j] * 0.81))));
      sheet.getRangeByIndexes(i, 0, 1, width).format.rowHeight = Math.min(320, Math.max(34, 14 * wrapped + 8));
    }
    title.format.rowHeight = 42;
    sheet.freezePanes.freezeRows(1);
  } else {
    sheet.getRangeByIndexes(0, 0, height, 1).format.columnWidth = 19;
    sheet.getRangeByIndexes(0, 1, height, width - 1).format.columnWidth = 16;
    sheet.getRangeByIndexes(1, 1, height - 1, width - 1).format.horizontalAlignment = 'center';
    sheet.getRangeByIndexes(1, 0, height - 1, width).format.rowHeight = 15;
    title.format.rowHeight = 55;
    sheet.freezePanes.freezeRows(1);
    sheet.freezePanes.freezeColumns(1);
  }
  book.recalculate();
  const file = await SpreadsheetFile.exportXlsx(book);
  await file.save(out + '/' + spec.name + '.xlsx');
}
"""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp/"node_modules").symlink_to(deps/"node_modules", target_is_directory=True)
        (tmp/"format.mjs").write_text(javascript)
        (tmp/"tables.json").write_text(json.dumps([
            {"name": S1, "rows": [header, *records]},
            {"name": S2, "rows": [matrix_header, *matrix]},
        ]))
        subprocess.run([str(node), str(tmp/"format.mjs"), str(tmp/"tables.json"), str(tmp)], check=True)
        for name in (S1, S2):
            shutil.copyfile(tmp/(name+".xlsx"), OUT/(name+".xlsx"))


def verify_workbook(name, header, rows):
    """Verify exported Excel cells, filters and frozen header at the file level."""
    ns = {"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(OUT/(name+".xlsx")) as file:
        sheet = ET.fromstring(file.read("xl/worksheets/sheet1.xml"))
        shared = []
        if "xl/sharedStrings.xml" in file.namelist():
            strings = ET.fromstring(file.read("xl/sharedStrings.xml"))
            shared = ["".join(el.text or "" for el in si.findall(".//s:t", ns)) for si in strings]
        actual = []
        for row in sheet.findall(".//s:sheetData/s:row", ns):
            cells = []
            for cell in row.findall("s:c", ns):
                kind = cell.get("t")
                value = cell.findtext("s:v","",ns)
                if kind == "s":
                    value = shared[int(value)]
                elif kind == "inlineStr":
                    value = "".join(el.text or "" for el in cell.findall(".//s:t",ns))
                elif kind is None or kind == "n":
                    value = int(value) if value else ""
                cells.append(value)
            if cells:
                actual.append(cells)
        assert actual == [header,*rows], name
        pane = sheet.find(".//s:pane", ns)
        assert pane is not None and pane.get("state") == "frozen" and pane.get("ySplit") == "1", name
        assert any(ET.fromstring(file.read(p)).find("s:autoFilter",ns) is not None
                   for p in file.namelist() if re.fullmatch(r"xl/tables/table\d+.xml",p)), name


def write_reports(gene_count, missing_all, aliases, inventory):
    (OUT/"supplementary_table_legends.md").write_text("""# Supplementary gene-set tables

**Supplementary Table S1. Transcriptional signature definitions and provenance.** Definitions are ordered by the approved 22-signature Figure 6 comparison, followed by additional Figure 2 definitions, historical sensitivities and the remaining programmes displayed in the supplementary Step 6A concordance heatmaps. Full biological membership is listed alphabetically using the archived identifiers. Published response-selected features, published co-expression modules, project-derived marker sets and unsigned subsets of published differential-expression results are identified separately. Original scoring and project scoring are presented independently. “Unresolved” indicates that archived documentation does not establish whether treatment outcomes influenced gene selection. A dash indicates no verified publication identifier for the listed definition.

**Supplementary Table S2. Binary gene membership and processed platform availability.** Each row is an exact gene identifier. The three availability columns use 1 for a matching processed expression row and 0 for no exact row. Programme columns use 1 for membership and 0 for non-membership. Availability is independent of membership. Genes absent from all platforms are retained. The signed SWITCH contrast has binary membership in S2 and sign information in S1. Exact signed-membership duplicates in the supplementary heatmaps share a column, with their aliases retained in S1. Historical dynamic S2 is included for the technical comparison only. The shared-gene removal outputs are analysis-specific exclusions from pairs of existing definitions and do not define additional manuscript gene sets.

UNIFI and PURSUIT use GPL13158 and ACT1 uses GPL570. GPL6244 appears in the historical validation for GSE73661 and does not label these randomized matrices. “Genes measured” counts membership/availability matches in the frozen expression matrices and does not imply expression in each biopsy. Derived programme scores use the covariate and reference conventions of their respective approved analyses.
""", encoding="utf-8")
    alias_lines = "\n".join(f"- {name} also represents {', '.join(others)}." for name, others in aliases.items())
    unavailable = ", ".join(sorted(name for name, r in inventory.items() if r.get("status") == "Exact gene list unavailable"))
    (OUT/"validation_report.md").write_text(f"""# Supplementary gene-set table validation

**Validation passed.** The tables comprise 89 distinct definitions and {gene_count} exact gene identifiers. They cover all 16 Step 2C definitions and the 22 approved Step 6B comparisons. The 92 programme labels in the supplementary Step 6A heatmaps resolve to 88 distinct signed memberships. The historical dynamic S2 implementation adds one technical sensitivity entry.

## Verified checks

- Definitive memberships and gene counts matched the frozen Step 6A inventory and the Step 2B/2C sources, with explicit checks of the verified JSON and analytical inflammation literals. Each S2 membership column sums to its S1 definition count.
- Coverage was matched to exact processed matrix row identifiers and checked against the archived Step 6A coverage and missing-gene lists, Step 2B platform coverage and Step 3 coverage for matching definitions. The workbook values were read back and checked against the export rows. Both Excel workbooks include filterable headers and frozen panes. UNIFI and PURSUIT are GPL13158 and ACT1 is GPL570 in the frozen cohort manifest. GPL6244 is a historical supporting-cohort platform and is not an alias for ACT1.
- S1, S2, S3, IL11, Arijs-5 and Li-5 each have zero genes in common with the revised 17-gene inflammation score. The revised definition and historical 20-gene version were separately verified against their analysis scripts.
- Fixed S2 and Generic fibroblasts each retain 25 atlas markers. Fixed S2 has 24 exact measured genes per randomized cohort and retains AC093772.1 in the biological definition. The historical dynamic entry reproduces the saved 25 measured genes, including SOX11, and is restricted to the technical comparison.
- Frozen Step 9B and 9C gene-reference entries map to the corresponding definitive memberships. Step 10 membership matches the six source definitions. All manuscript figure gene sets are represented, including descriptive and exploratory programmes in the planned supplementary heatmaps.

## Documented differences and limitations

{alias_lines}

Equivalent memberships do not erase differences in historical source methods. These methods are reported in S1. The SWITCH weights remain +OSMR and −IL11RA. The historical and revised inflammation scores have 19/20 and 16/17 mapped genes, respectively, and SAA1 remains in both definitions. Genes absent from all three processed matrices are: {", ".join(missing_all)}.

The local literature inventory records seven unavailable exact definitions: {unavailable}. They were not scored in the planned figures and no membership was inferred. The Thomas lists retain the archived unsigned gene membership, with outcome-associated selection and unresolved contrast direction documented. Incomplete project provenance, including S1 selection chronology and the response-informed etrolizumab pair, remains explicit in S1.

This was a documentation build. Expression matrix row identifiers were read for availability. No scores, models, statistical tests or figures were generated or rerun, and existing analytical outputs were preserved.
""",encoding="utf-8")


if __name__ == "__main__":
    main()
