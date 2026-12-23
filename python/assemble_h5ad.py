"""Assemble the files written by scripts/05_export_h5ad.R into one .h5ad.

X = log-normalised (counts / total * 1e4, log1p; same as Seurat LogNormalize), raw.X = counts.
Usage: python assemble_h5ad.py <dir> <out.h5ad> <title>
"""
import sys
import anndata as ad
import pandas as pd
import scanpy as sc
from scipy.io import mmread

d, out, title = sys.argv[1:4]
obs = pd.read_csv(f"{d}/obs.csv", index_col="cell", dtype={"donor_id": str})
var = pd.read_csv(f"{d}/var.csv", index_col="gene_id")
counts = mmread(f"{d}/counts.mtx").T.tocsr().astype("float32")

a = ad.AnnData(X=counts, obs=obs, var=var)
a.obsm["X_umap"] = pd.read_csv(f"{d}/umap.csv").to_numpy()
a.raw = a.copy()
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
a.uns = {"title": title, "default_embedding": "X_umap"}  # drop scanpy's log1p entry
for c in a.obs.columns:
    if a.obs[c].dtype == object:
        a.obs[c] = a.obs[c].astype("category")
a.write_h5ad(out, compression="gzip")
print(f"Wrote {out}: {a.n_obs} cells x {a.n_vars} genes")
