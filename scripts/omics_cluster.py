"""Build a fresh unintegrated Scanpy atlas from retained cells and all genes."""
import numpy as np
from scipy import sparse


def cluster_cells(adata, *, layer="counts", n_features=2000, n_pcs=20,
                  k=15, resolutions=(0.6,), seed=0, umap=True, batch_key=None):
    """Return an AnnData with counts, log-normalized X, PCA, graph and per-resolution labels.

    Set layer=None only for raw X. batch_key affects HVG selection only.
    Use cluster_<resolution> labels by cell ID.
    """
    import anndata as ad
    import scanpy as sc

    x = adata.X if layer is None else adata.layers[layer]
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Use unique cell and feature IDs")
    values = x.data if sparse.issparse(x) else x
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError("Expected raw non-negative integer counts")
    if (np.asarray(x.sum(axis=1)).ravel() == 0).any():
        raise ValueError("Zero-count cells need review before clustering")
    names = [f"cluster_{v:g}" for v in resolutions]
    if not names or not all(np.isfinite(v) and v > 0 for v in resolutions) or len(set(names)) != len(names):
        raise ValueError("Use distinct positive resolutions")
    if set(names).intersection(adata.obs):
        raise ValueError("Rename existing cluster columns before refitting")
    if not 2 <= k < adata.n_obs or not 1 <= n_pcs < min(adata.n_obs, adata.n_vars, n_features):
        raise ValueError("Reduce k or n_pcs for this data set")

    # Drop old reductions and graphs; retain all genes and an independent count layer.
    b = ad.AnnData(X=x.copy(), obs=adata.obs.copy(), var=adata.var.copy())
    b.layers["counts"] = x.copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.highly_variable_genes(b, flavor="seurat", n_top_genes=n_features, batch_key=batch_key)
    if b.var["highly_variable"].sum() <= n_pcs:
        raise ValueError("Too few variable genes for n_pcs")
    sc.pp.pca(b, n_comps=n_pcs, mask_var="highly_variable", random_state=seed)
    sc.pp.neighbors(b, n_neighbors=k, use_rep="X_pca", random_state=seed)
    for name, res in zip(names, resolutions):
        sc.tl.leiden(b, resolution=res, key_added=name, flavor="igraph",
                     directed=False, n_iterations=2, random_state=seed)
    if umap:
        sc.tl.umap(b, random_state=seed)
    return b
