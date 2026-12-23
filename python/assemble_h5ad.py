"""Assemble the files written by scripts/05_export_h5ad.R into one CELLxGENE (schema 7.1) .h5ad.

raw.X = counts (float32 integers), X = log-normalised (counts / total * 1e4, log1p; same as
Seurat LogNormalize). var: Ensembl ID index, feature_is_filtered = False (no genes zeroed in X).
Usage: python assemble_h5ad.py <dir> <out.h5ad>
"""
import json
import sys

import anndata as ad
import pandas as pd
import scanpy as sc
from scipy.io import mmread

d, out = sys.argv[1:3]
obs = pd.read_csv(f"{d}/obs.csv", index_col="cell", dtype={"donor_id": str})
var = pd.read_csv(f"{d}/var.csv", index_col="gene_id")
counts = mmread(f"{d}/counts.mtx").T.tocsr().astype("float32")

a = ad.AnnData(X=counts, obs=obs, var=var)
a.obsm["X_umap"] = pd.read_csv(f"{d}/umap.csv").to_numpy()
a.raw = a.copy()
a.var["feature_is_filtered"] = False  # main var only; not allowed in raw.var
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
a.uns = {**json.load(open(f"{d}/uns.json")), "default_embedding": "X_umap"}  # drops scanpy's log1p entry
for c in a.obs.columns:
    if a.obs[c].dtype == object:
        a.obs[c] = a.obs[c].astype("category")
a.write_h5ad(out, compression="gzip")
print(f"Wrote {out}: {a.n_obs} cells x {a.n_vars} genes")
