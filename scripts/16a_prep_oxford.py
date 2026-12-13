"""Prepare the Oxford adalimumab single-cell atlas (Thomas et al., Nat Immunol 2024; GSE282122 / Zenodo 14007626)
as compact per-sample tables. Needs the raw downloads (cloud workspace only):
  raw/GSE282122/fibperi_final.h5ad                  author-annotated fibroblasts + pericytes (raw counts)
  raw/GSE282122/TAURUS_all.h5ad                     all cells, raw counts, annotated (optional: whole-tissue pseudo-bulk)
  raw/GSE282122/UMAP_combined_objects.txt.gz        all QC'd cell barcodes (denominator: cells per sample)
  raw/GSE282122/supp_table1.xlsx                    Nat Immunol Supplementary Table 1 (sample metadata, remission)
Outputs (data/oxford/):
  samples.csv          one row per biopsy: metadata, GEO inflammation score, remission, total cells, cells per fibroblast state,
                       IL11+ cells per state
  fib_pseudobulk.csv.gz  fibroblast-compartment pseudo-bulk counts per sample (core IAF markers, INFLAMMATION set, lib size)
  tissue_pseudobulk.csv.gz  whole-tissue pseudo-bulk counts per sample for all genes in gene_sets.json + core markers (if TAURUS_all present)
The inflammatory-fibroblast (IAF) equivalent in this atlas is the author label 'THY1pos FAPpos PDPNpos fibroblast'
(IL11 detected in 26% vs <=3% of every other stromal state; core-marker score 1.15 vs <=0.17), chosen outcome-blind."""
import json, os, re, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

R = "raw/GSE282122"; O = "data/oxford"; os.makedirs(O, exist_ok=True)
IAF = "THY1pos FAPpos PDPNpos fibroblast"
core = json.load(open("data/reference/iaf_core_markers.json"))
sets = {k: v for k, v in json.load(open("scripts/gene_sets.json")).items() if not k.startswith("_")}
want = list(dict.fromkeys(core + [g for v in sets.values() for g in v] + ["IL11", "OSM", "OSMR"]))

# ---- sample metadata + outcome (Supplementary Table 1B / 1A)
meta = pd.read_excel(f"{R}/supp_table1.xlsx", "Supp_Table_1B_SampleMetadataIBD")
uc = pd.read_excel(f"{R}/supp_table1.xlsx", "Supp_Table_1A_iii_UCspecific").dropna(subset=["Treatment"])
cd = pd.read_excel(f"{R}/supp_table1.xlsx", "Supp_Table_1A_ii_CDspecific").dropna(subset=["Treatment"])
cli = pd.concat([uc.assign(Disease="UC"), cd.assign(Disease="CD")])
rem = cli.dropna(subset=["Remission"]).groupby("Patient").Remission.first()
meta["remission"] = meta.Patient.map(rem).map({"Remission": 1, "Non_Remission": 0})
pre = cli[cli.Treatment == "Pre"].set_index("Patient")
for c in ["UCEIS_total", "Nancy", "SSCAI", "Extent", "HBI"]:
    if c in pre: meta[f"pre_{c}"] = meta.Patient.map(pre[c])
# GEO per-sample inflammation score (author-derived) keyed by sample title
geo = open(f"{R}/geo_samples.txt").read().split("^SAMPLE")[1:]
gs = {re.search(r"!Sample_title = (CID\d+-\d+)", b).group(1): float(re.search(r"inflammation score: ([\d.\-eE]+)", b).group(1)) for b in geo}
meta["infl_score_geo"] = meta.sample_id.map(gs)

# ---- cells per sample (all QC'd cells)
u = pd.read_csv(f"{R}/UMAP_combined_objects.txt.gz", sep="\t", index_col=0, usecols=[0])
meta["n_cells"] = meta.sample_id.map(u.index.str.extract(r"-(CID\d+-\d+)$")[0].value_counts())

# ---- fibroblast/pericyte object
a = ad.read_h5ad(f"{R}/fibperi_final.h5ad", backed="r"); o = a.obs
g = pd.Index(a.var.gene_symbol.astype(str)); X = sp.csr_matrix(a.X[:, :])
st = o.final_analysis.astype(str).values; sid = o.sample_id.astype(str).values
il11 = np.asarray((X[:, g.get_loc("IL11")] > 0).todense()).ravel()
cnt = pd.crosstab(sid, st); cnt.columns = ["n_" + c.replace(" ", "_") for c in cnt.columns]
il = pd.crosstab(sid[il11], st[il11]); il.columns = ["n_IL11pos_" + c.replace(" ", "_") for c in il.columns]
meta = meta.join(cnt, on="sample_id").join(il, on="sample_id")
fibmask = pd.Series(st).str.contains("fibroblast", case=False).values
meta["n_fibroblasts"] = meta.sample_id.map(pd.Series(sid[fibmask]).value_counts())
meta.to_csv(f"{O}/samples.csv", index=False)

# fibroblast-compartment pseudo-bulk (fibroblasts only, not pericytes)
keep = [x for x in want if x in g]; ix = [g.get_loc(x) for x in keep]
F = X[fibmask]; S = sp.csr_matrix((np.ones(fibmask.sum()), (pd.factorize(sid[fibmask])[0], np.arange(fibmask.sum()))))
lev = pd.factorize(sid[fibmask])[1]
pb = pd.DataFrame((S @ F[:, ix]).toarray(), index=lev, columns=keep)
pb["_libsize"] = np.asarray(S @ F.sum(1)).ravel()
pb.to_csv(f"{O}/fib_pseudobulk.csv.gz")
# per-state marker profile (justifies the IAF label): % IL11+ cells and mean core-marker score (z of log-normalised expression)
lib = np.asarray(X.sum(1)).ravel(); cg = [x for x in core if x in g]
Lc = pd.DataFrame(np.log1p(X[:, [g.get_loc(x) for x in cg]].toarray() / lib[:, None] * 1e4), columns=cg)
prof = pd.DataFrame({"n_cells": pd.Series(st).value_counts(), "pct_IL11pos": pd.Series(il11).groupby(st).mean() * 100,
                     "core_score": ((Lc - Lc.mean()) / Lc.std()).mean(axis=1).groupby(st).mean()})
for x in ["IL11", "MMP1", "MMP3", "CHI3L1", "CXCL6", "TNFRSF11B"]: prof[f"mean_{x}"] = Lc[x].groupby(st).mean()
prof.sort_values("core_score").to_csv(f"{O}/stromal_state_profile.csv"); print(prof.sort_values("core_score").round(2))
del X, F, a, Lc
print("fibroblast pseudo-bulk:", pb.shape)

# ---- whole-tissue pseudo-bulk (optional, large file)
if os.path.exists(f"{R}/TAURUS_all.h5ad"):
    import h5py
    f = h5py.File(f"{R}/TAURUS_all.h5ad", "r")
    var = f["var"]; key = "gene_symbol" if "gene_symbol" in var else var.attrs["_index"]
    gs_ = var[key]; gs_ = gs_["categories"][:][gs_["codes"][:]] if isinstance(gs_, h5py.Group) else gs_[:]
    G = pd.Index([x.decode() if isinstance(x, bytes) else str(x) for x in gs_])
    cat = lambda k: (f["obs"][k]["categories"][:].astype(str)[f["obs"][k]["codes"][:]] if isinstance(f["obs"][k], h5py.Group) else f["obs"][k][:].astype(str))
    sids = cat("sample_id")
    pd.crosstab(sids, cat("final_analysis")).to_csv(f"{O}/cell_counts_fine.csv.gz")   # all cells x author cell state, per sample
    pd.crosstab(sids, cat("major")).to_csv(f"{O}/cell_counts_major.csv.gz")
    lev, codes = np.unique(sids, return_inverse=True)
    col = {G.get_loc(x): x for x in want if x in G}
    ip = f["X"]["indptr"]; n = len(sids); out = np.zeros((len(lev), len(col))); lib = np.zeros(len(lev))
    cmap = np.full(len(G), -1); cmap[list(col)] = np.arange(len(col))
    step = 20_000
    for s0 in range(0, n, step):
        s1 = min(n, s0 + step); a0, a1 = ip[s0], ip[s1]
        d = f["X"]["data"][a0:a1]; idx = f["X"]["indices"][a0:a1]
        rows = np.repeat(np.arange(s0, s1), np.diff(ip[s0:s1 + 1]))
        np.add.at(lib, codes[rows], d)
        m = cmap[idx] >= 0
        np.add.at(out, (codes[rows[m]], cmap[idx[m]]), d[m])
        if s1 % 200_000 == 0: print(f"  pseudo-bulk {s1}/{n}", flush=True)
    tp = pd.DataFrame(out, index=lev, columns=list(col.values())); tp["_libsize"] = lib
    tp.to_csv(f"{O}/tissue_pseudobulk.csv.gz"); print("tissue pseudo-bulk:", tp.shape)
