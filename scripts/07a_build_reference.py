"""Build a colon single-cell reference for deconvolution from GSE214695 (Garrido-Trigo et al., Nat Commun 2023;
6 healthy, 6 UC, 6 CD colon biopsies, 10x). Needs internet access to GEO for the download step, so it is run where GEO is
reachable; the small output files are what the rest of the pipeline uses.

Usage: python scripts/07a_build_reference.py <dir with GSM*_matrix.mtx.gz etc. + GSE214695_cell_annotation.csv.gz> <outdir>
Output: <outdir>/sc_ref_signature.csv.gz  (genes x cell groups, mean CPM per cell)
        <outdir>/sc_ref_markers.json      (top marker genes per cell group)
        <outdir>/sc_ref_groups.csv        (author annotation -> coarse cell group, cell counts)

Coarse cell groups are fixed here, before looking at any outcome data. Ribosomal-high ("Ribhi") clusters, cycling cells of
mixed lineage and very rare clusters are excluded from the reference."""
import sys, glob, gzip, json, os, numpy as np, pandas as pd
from scipy import io, sparse

SRC, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

GROUPS = {
    "Colonocyte": ["Colonocyte 1", "Colonocyte 2", "PLCG2 colonocytes", "Laminin colonocytes", "BEST4 OTOP2"],
    "Inflammatory colonocyte": ["Inflammatory colonocyte"],
    "Goblet": ["Goblet", "Mature goblet", "Secretory progenitor"],
    "Cycling TA": ["Cycling TA"],
    "Fibroblast": ["S1", "S1.2", "S2a", "S2b", "S3", "IER fibroblasts", "MT fibroblasts", "FRCs"],
    "Inflammatory fibroblast": ["Inflammatory fibroblasts"],
    "Myofibroblast/pericyte": ["Myofibroblasts", "Pericytes"],
    "Endothelium": ["Endothelium", "Activated endothelium", "Lymphatic endothelium"],
    "Neutrophil": ["Neutrophil 1", "Neutrophil 2", "Neutrophil 3"],
    "Inflammatory monocyte/macrophage": ["Inflammatory monocytes", "M1 ACOD1", "M1 CXCL5", "IDA macrophage"],
    "Resident macrophage": ["M0", "M2", "M2.2"],
    "Dendritic cell": ["DCs CD1c", "DCs CCL22"],
    "Mast cell": ["Mast 1", "Mast 2"],
    "Plasma cell": ["PC IgA 1", "PC IgA 2", "PC IgA 3", "PC IgA 4", "PC IgA IgM", "PC IgA heat shock 1", "PC IgA heat shock 2",
                    "PC IgG 1", "PC IgG 2", "PC IgA Lambda 1", "PC IGLL5", "PC  immediate early response",
                    "Plasmablast IgA Lambda 2", "Plasmablast IgG Lambda", "Plasmablast IgG"],
    "B cell": ["B cell", "Naïve B cell", "Memory B cell", "GC B cell"],
    "CD4 T cell": ["CD4 naïve", "CD4 ANXA1", "ThF", "T cells CCL20"],
    "Treg": ["Tregs"],
    "CD8/cytotoxic T cell": ["CD8 CTL", "CD8 CTL TRM", "CD8 FGFBP2", "gd IEL", "MAIT", "DN TNF", "DN EOMES"],
    "NK/ILC": ["NK", "ILC3"],
}
lab2grp = {l: g for g, ls in GROUPS.items() for l in ls}

ann = pd.read_csv(f"{SRC}/GSE214695_cell_annotation.csv.gz", index_col=0)
ann["group"] = ann.annotation.map(lab2grp)
sums, counts, genes = {}, {}, None
for mtx in sorted(glob.glob(f"{SRC}/GSM*_matrix.mtx.gz")):
    pre = mtx.replace("_matrix.mtx.gz", ""); samp = pre.split("_")[-1].replace("-", "")  # HC-1 -> HC1
    feats = pd.read_csv(pre + "_features.tsv.gz", sep="\t", header=None)
    bc = pd.read_csv(pre + "_barcodes.tsv.gz", sep="\t", header=None)[0].values
    a = ann[(ann["sample"] == samp) & ann.group.notna()]
    if a.empty: continue
    pos = pd.Series(np.arange(len(bc)), index=bc)
    keep = a.cell_id.isin(pos.index); a = a[keep]
    M = sparse.csc_matrix(io.mmread(mtx))[:, pos[a.cell_id].values]  # genes x cells
    lib = np.asarray(M.sum(axis=0)).ravel(); M = M.multiply(1e6 / lib).tocsc()  # CPM per cell
    sym = feats[1].values
    if genes is None: genes = sym
    assert (genes == sym).all()
    for g in a.group.unique():
        idx = np.where(a.group.values == g)[0]
        sums[g] = sums.get(g, 0) + np.asarray(M[:, idx].sum(axis=1)).ravel(); counts[g] = counts.get(g, 0) + len(idx)
    print(samp, len(a), "cells")

sig = pd.DataFrame({g: sums[g] / counts[g] for g in GROUPS}, index=genes)
sig = sig.groupby(level=0).sum()  # duplicated symbols
sig = sig[sig.max(axis=1) > 0]
sig.to_csv(f"{OUT}/sc_ref_signature.csv.gz")

# markers: highest log fold change vs the next-highest group, expressed > 10 CPM in the group
lg = np.log2(sig + 1)
markers = {}
for g in sig.columns:
    other = lg.drop(columns=g).max(axis=1); fc = lg[g] - other
    m = fc[(sig[g] > 10)].sort_values(ascending=False)
    markers[g] = list(m.index[:50])
json.dump(markers, open(f"{OUT}/sc_ref_markers.json", "w"), indent=1)
pd.DataFrame([dict(group=g, labels="; ".join(GROUPS[g]), n_cells=counts[g]) for g in GROUPS]).to_csv(f"{OUT}/sc_ref_groups.csv", index=False)
print(pd.Series(counts).to_string())
print({g: m[:6] for g, m in markers.items()})
