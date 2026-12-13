"""Compute mechanism scores: per trial, z-score each gene across UC patients, score = mean z of set genes."""
import json, sys, numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "data"
sets = {k: v for k, v in json.load(open("scripts/gene_sets.json")).items() if not k.startswith("_")}
rows = []; cov = []
for t in ["UNIFI", "PURSUIT", "ACT1"]:
    ex = pd.read_csv(f"{D}/{t}_expr.csv.gz", index_col=0); sm = pd.read_csv(f"{D}/{t}_samples.csv", index_col=0)
    uc = sm.index[sm["arm"].isin(["drug", "placebo"])]
    mu = ex[uc].mean(axis=1); sd = ex[uc].std(axis=1).replace(0, np.nan)
    z = ex.sub(mu, axis=0).div(sd, axis=0)
    sc = pd.DataFrame(index=ex.columns)
    for k, genes in sets.items():
        g = [x for x in genes if x in z.index]
        cov.append(dict(trial=t, set=k, n_genes=len(genes), n_found=len(g), missing=",".join(sorted(set(genes) - set(g)))))
        sc[k] = z.loc[g].mean(axis=0)
    rows.append(sm.join(sc))
out = pd.concat(rows); out.to_csv(f"{D}/scores.csv")
c = pd.DataFrame(cov); c.to_csv("results/gene_set_coverage.csv", index=False)
print(c.pivot(index="set", columns="trial", values="n_found").to_string())
print(c[c.missing != ""][["trial","set","missing"]].to_string())
# correlation with inflammation within UC (UNIFI)
u = out[(out.trial == "UNIFI") & out.arm.isin(["drug", "placebo"])]
print("\nSpearman r with INFLAMMATION (UNIFI UC):")
print(u[list(sets)].corr(method="spearman")["INFLAMMATION"].round(2).sort_values().to_string())
# healthy vs UC sanity
for t in ["UNIFI", "PURSUIT"]:
    x = out[out.trial == t]
    print(t, "mean score healthy vs UC:", x.groupby(x.arm.isin(["drug","placebo"]).map({True:"UC",False:"healthy"}))[["INFLAMMATION","EPITHELIAL_DIFFERENTIATION"]].mean().round(2).to_dict())
