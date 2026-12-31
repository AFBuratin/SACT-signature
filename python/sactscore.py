"""SACT signature scoring for AnnData / scanpy. Python port of the R package SACTscore.

    import scanpy as sc, sactscore
    adata = sc.read_h5ad("my_data.h5ad")
    res = sactscore.score(adata, reference=("cell_type", ["CD8+ Cytotoxic"]),
                          cluster="leiden", sample="sample")
    res["clusters"]          # per-cluster table with the specificity check
    adata.obs[["SACT_score", "SACT_high"]]

Same method as the R package: AUCell (genes ranked within each cell, ties broken at random,
AUC over the top 5% of genes), SACT-high = top 25% of the reference cells, expression-matched
random gene sets for the specificity check. Ties are broken by a different random generator than in
R, so borderline cells can differ; cut-offs and group results agree.
Needs numpy, pandas and scipy.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact

SACT_GENES = [
    "GCHFR", "CXCR3", "C6orf226", "EPB41L4A-AS1", "HERPUD1", "FAM177A1", "SLC7A5", "AP3S1",
    "PPDPF", "ARID5A", "DDIT4", "UPP1", "GZMM", "FKBP11", "CIRBP", "SBDSP1",
    "GABARAPL1", "SLC25A3", "FTH1", "SNHG8", "HNRNPH3", "ZFP36", "SARAF", "MALAT1",
    "TXNIP", "PFDN5", "EEF1B2", "TMA7", "FAU", "EEF1A1", "EEF1D", "NACA",
    "EIF1", "PTMA", "HNRNPA1", "HLA-C",
]
SIGNATURE_VERSION = "1.0"


def sact_genes():
    return list(SACT_GENES)


def _aucell(X, sets, rng, block=2000):
    """X: cells x genes (dense or sparse). sets: list of gene-index arrays. Returns sets x cells."""
    n_cells, n_genes = X.shape
    thr = round(np.ceil(0.05 * n_genes))                     # AUCell's aucMaxRank
    max_auc = [np.clip(thr - np.arange(1, len(s) + 1), 0, None).sum() for s in sets]
    out = np.zeros((len(sets), n_cells))
    for start in range(0, n_cells, block):
        m = X[start:start + block]
        m = m.toarray() if sp.issparse(m) else np.asarray(m)
        # rank 1 = highest expression; ties in random order (as AUCell)
        order = np.lexsort((rng.random(m.shape), -m), axis=1)
        ranks = np.empty_like(order)
        np.put_along_axis(ranks, order, np.arange(1, n_genes + 1)[None, :].repeat(m.shape[0], 0), axis=1)
        # area under the recovery curve = sum over set genes ranked above thr of (thr - rank)
        for k, s in enumerate(sets):
            out[k, start:start + m.shape[0]] = np.clip(thr - ranks[:, s], 0, None).sum(1) / max_auc[k]
    return out


def _random_sets(X, genes_idx, n, rng, nbins=25):
    avg = np.asarray(X.mean(0)).ravel()
    expressed = np.where(avg > 0)[0]
    rk = pd.Series(avg[expressed]).rank(method="first").to_numpy()
    bins = np.full(len(avg), -1)
    bins[expressed] = pd.cut(rk, nbins, labels=False)
    sig = set(genes_idx)
    pool = {b: np.array([g for g in expressed[bins[expressed] == b] if g not in sig]) for b in range(nbins)}
    gb = [bins[g] for g in genes_idx if bins[g] >= 0]
    return [np.array([rng.choice(pool[b]) for b in gb]) for _ in range(n)]


def _within_sample_p(high, in_group, sample):
    """One-sided Cochran-Mantel-Haenszel test over samples (same formula as the R package)."""
    a = e = v = 0.0
    for k in np.unique(sample):
        j = sample == k; N = float(j.sum()); n1 = float(in_group[j].sum()); m1 = float(high[j].sum())
        if N < 2 or n1 == 0 or n1 == N:
            continue
        a += (in_group[j] & high[j]).sum(); e += n1 * m1 / N
        v += n1 * (N - n1) * m1 * (N - m1) / (N ** 2 * (N - 1))
    if v <= 0:
        return np.nan
    from scipy.stats import norm
    return float(norm.sf((a - e) / np.sqrt(v)))


def _bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = ~np.isnan(p)
    if ok.any():
        pv = p[ok]; o = np.argsort(pv); n = len(pv)
        adj = np.minimum.accumulate((pv[o] * n / np.arange(1, n + 1))[::-1])[::-1]
        r = np.empty(n); r[o] = np.minimum(adj, 1); q[ok] = r
    return q


def _call(t):
    enr = (t["q_enriched"] < 0.05) & (t["enrichment"] > 1)
    spec = t["p_specific"] < 0.05
    ws = t["p_within_sample"].isna() | (t["p_within_sample"] < 0.05)
    return np.where(~enr, "not enriched",
                    np.where(~spec, "enriched, but random genes too (not SACT-specific)",
                             np.where(~ws, "enriched, but driven by sample (not within samples)", "SACT-enriched")))


def _group_table(g, high, high_r, sc, bg, sample=None):
    overall = high.mean(); rows = []
    for k in sorted(pd.unique(g)):
        i = g == k
        pct = high[i].mean(); pct_r = high_r[:, i].mean(1)
        if i.all():
            pe = np.nan
        else:
            tab = [[(high & i).sum(), (~high & i).sum()], [(high & ~i).sum(), (~high & ~i).sum()]]
            pe = fisher_exact(tab, alternative="greater")[1]
        rows.append(dict(group=k, n_cells=int(i.sum()), pct_high=100 * pct,
                         enrichment=pct / overall if overall > 0 else np.nan,
                         median_score=np.median(sc[i]), median_corrected=np.median(sc[i] - bg[i]),
                         random_pct_high=100 * pct_r.mean(), random_pct_high_95=100 * np.quantile(pct_r, 0.95),
                         p_enriched=pe, p_specific=(1 + (pct_r >= pct).sum()) / (1 + len(pct_r)),
                         p_within_sample=_within_sample_p(high, i, sample) if sample is not None else np.nan))
    t = pd.DataFrame(rows)
    t["q_enriched"] = _bh(t["p_enriched"])
    t["call"] = _call(t)
    return t.sort_values("pct_high", ascending=False).reset_index(drop=True)


def _per_cell(v, obs, what):
    if v is None:
        return None
    if isinstance(v, str):
        if v not in obs.columns:
            raise KeyError(f"{what}: no obs column '{v}'")
        return obs[v].astype(str).to_numpy()
    v = np.asarray(v)
    if len(v) != len(obs):
        raise ValueError(f"{what} must be an obs column name or have one value per cell")
    return v.astype(str)


def score(adata, reference=None, cluster=None, sample=None, quantile=0.75, n_random=100,
          layer=None, use_raw=None, gene_symbols=None, seed=42, add_to_obs=True, verbose=True):
    """Score SACT and test clusters. Returns dict: cells, clusters, samples, cutoff, genes_used.

    reference: boolean array, or (obs column, [values]); cells defining the SACT-high cut-off
               (the manuscript used post-infusion CD8+ cytotoxic T cells). Default: all cells.
    cluster, sample: obs column names or per-cell arrays. sample may also be a list of columns,
               which are combined (e.g. ["donor", "timepoint"]).
    layer / use_raw: which expression to read (counts or log-normalised both work).
    gene_symbols: var column with gene symbols, if var_names are Ensembl IDs.
    """
    rng = np.random.default_rng(seed)
    if use_raw is None:          # scaled X (negative values) cannot be ranked meaningfully: use raw
        x0 = adata.X[:50]
        x0 = x0.toarray() if sp.issparse(x0) else np.asarray(x0)
        use_raw = adata.raw is not None and layer is None and x0.min() < 0
    src = adata.raw if use_raw else adata
    X = src.X if layer is None else adata.layers[layer]
    if gene_symbols is None and np.mean(src.var_names.str.startswith("ENS")) > 0.5:   # Ensembl IDs: find symbols
        found = [k for k in ("gene_symbols", "gene_symbol", "feature_name", "gene_name", "symbol") if k in src.var.columns]
        if not found:
            raise ValueError("var_names are Ensembl IDs and no gene symbol column was found: pass gene_symbols=")
        gene_symbols = found[0]
    names = (src.var[gene_symbols] if gene_symbols else src.var_names).astype(str).to_numpy()
    pos = {g: j for j, g in reversed(list(enumerate(names)))}
    used = [g for g in SACT_GENES if g in pos]
    if len(used) < 25:
        raise ValueError(f"Only {len(used)} of 36 SACT genes found: are var_names gene symbols? (see gene_symbols=)")
    if verbose and len(used) < len(SACT_GENES):
        print(f"{len(used)} of {len(SACT_GENES)} SACT genes found; missing: {', '.join(g for g in SACT_GENES if g not in pos)}")
    gi = np.array([pos[g] for g in used])
    obs = adata.obs
    n = adata.n_obs

    if reference is None:
        ref = np.ones(n, bool)
        if verbose:
            print("No reference given: the SACT-high cut-off uses all cells. The manuscript used CD8+ cytotoxic T cells.")
    elif isinstance(reference, tuple):
        ref = obs[reference[0]].astype(str).isin([str(v) for v in reference[1]]).to_numpy()
    else:
        ref = np.asarray(reference, bool)
    if ref.sum() < 50:
        raise ValueError(f"Only {ref.sum()} reference cells: need at least 50")
    clu = _per_cell(cluster, obs, "cluster")
    if isinstance(sample, (list, tuple)) and all(isinstance(s, str) for s in sample):
        smp = obs[list(sample)].astype(str).agg(" ".join, axis=1).to_numpy()
    else:
        smp = _per_cell(sample, obs, "sample")

    sets = [gi] + _random_sets(X, gi, n_random, rng)
    if verbose:
        print(f"Scoring {n} cells with AUCell (SACT + {n_random} random gene sets)")
    auc = _aucell(X, sets, rng)
    sc, rnd = auc[0], auc[1:]
    cut = np.quantile(sc[ref], quantile)
    cut_r = np.quantile(rnd[:, ref], quantile, axis=1)
    high = sc > cut
    high_r = rnd > cut_r[:, None]
    bg = rnd.mean(0)

    cells = pd.DataFrame({"cell": adata.obs_names, "score": sc, "SACT_high": high, "background": bg,
                          "score_corrected": sc - bg, "reference": ref})
    if clu is not None:
        cells["cluster"] = clu
    if smp is not None:
        cells["sample"] = smp
    res = dict(cells=cells, cutoff=float(cut), genes_used=used,
               genes_missing=[g for g in SACT_GENES if g not in pos],
               settings=dict(quantile=quantile, n_random=n_random, seed=seed, n_reference=int(ref.sum()),
                             signature_version=SIGNATURE_VERSION),
               clusters=_group_table(clu, high, high_r, sc, bg, smp) if clu is not None else None,
               samples=_group_table(smp, high, high_r, sc, bg) if smp is not None else None)
    if add_to_obs:
        adata.obs["SACT_score"] = sc
        adata.obs["SACT_high"] = pd.Categorical(np.where(high, "SACT-high", "SACT-low"))
        adata.obs["SACT_score_corrected"] = sc - bg
    if verbose:
        print(f"Cut-off {cut:.4f} (top {round(100 * (1 - quantile))}% of {int(ref.sum())} reference cells); "
              f"SACT-high: {100 * high.mean():.1f}% of all cells")
    return res
