"""Order cells on an existing Scanpy graph and compare one specified branch."""
import numpy as np
import pandas as pd


def dpt_cells(adata, root_id, *, n_dcs=10, neighbors_key="neighbors"):
    """Fit DPT only on the root component. Keep other cells as missing in the result."""
    import scanpy as sc
    from scipy.sparse.csgraph import connected_components

    ids = adata.obs_names
    if not ids.is_unique or not isinstance(root_id, str) or root_id not in ids:
        raise ValueError("Supply a unique cell ID from this object as root_id")
    key = adata.uns[neighbors_key]["connectivities_key"]
    _, part = connected_components(adata.obsp[key], directed=False)
    selected = part == part[ids.get_loc(root_id)]
    if not 2 < n_dcs < selected.sum():
        raise ValueError("DPT needs at least 3 components and more reachable cells than n_dcs")

    # A stored integer root can designate a different cell after subsetting.
    sub = adata[selected].copy()
    sub.uns["iroot"] = sub.obs_names.get_loc(root_id)
    sc.tl.diffmap(sub, n_comps=n_dcs, neighbors_key=neighbors_key, random_state=0)
    sc.tl.dpt(sub, n_dcs=n_dcs, neighbors_key=neighbors_key)
    values = sub.obs["dpt_pseudotime"]
    if not np.isfinite(values).all():
        raise ValueError("Non-finite DPT in the root component; inspect graph and diffusion map")
    return pd.DataFrame({"cell_id": ids, "method": "DPT", "root_id": root_id,
                         "partition": part, "pseudotime": values.reindex(ids).to_numpy()})


def compare_orders(left, right, branch_ids):
    """Compare ranks within one preselected lineage. Return all requested IDs and Spearman rho."""
    ids = pd.Index(branch_ids, name="cell_id")
    if ids.empty or not ids.is_unique or ids.hasnans:
        raise ValueError("Choose one branch using unique non-missing cell IDs")
    out = pd.DataFrame(index=ids)
    for tag, table in [("left", left), ("right", right)]:
        pt = table.set_index("cell_id", verify_integrity=True)["pseudotime"]
        out[tag] = pd.to_numeric(pt.reindex(ids), errors="raise")
        out[tag + "_status"] = np.select(
            [~ids.isin(pt.index), ~np.isfinite(out[tag])], ["absent", "nonfinite"], default="finite")
    shared = out[["left", "right"]].where(lambda d: np.isfinite(d)).dropna()
    ranks = shared.rank(pct=True, method="average")
    out[["left_rank", "right_rank"]] = ranks
    rho = ranks["left"].corr(ranks["right"]) if ranks.nunique().min() > 1 else np.nan
    return out, rho
