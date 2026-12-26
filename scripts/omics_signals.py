"""Signed target-set activity and coverage of a specified ligand-receptor pair."""
import numpy as np
import pandas as pd


def signed_activity(x, net, min_targets=5):
    """Rows are samples or contrasts. Include every gene from the measured background."""
    import decoupler as dc

    if (not x.index.is_unique or not x.columns.is_unique or x.shape[1] < 3
            or not np.isfinite(x.to_numpy()).all() or (x.nunique(axis=1) < 2).any()):
        raise ValueError("Expected distinct IDs and complete, variable gene profiles")
    net = net[["source", "target", "weight"]].copy()
    if (net.isna().any().any() or net.duplicated(["source", "target"]).any()
            or not np.isfinite(net.weight).all() or (net.weight == 0).any()):
        raise ValueError("Resolve duplicate edges and missing or zero weights first")
    net["measured"] = net.target.isin(x.columns)
    coverage = net.groupby("source", observed=True).measured.agg(["size", "sum"])
    coverage.columns = ["targets", "measured"]
    selected = coverage.index[coverage.measured >= min_targets]
    edges = net.loc[net.source.isin(selected) & net.measured].drop(columns="measured")
    if edges.empty:
        return pd.DataFrame(index=x.index), coverage
    scores, _ = dc.mt.ulm(x, edges, tmin=min_targets, empty=False)
    if not np.isfinite(scores.to_numpy()).all():
        raise ValueError("Inspect constant weights or perfect fits before interpreting scores")
    return scores.loc[x.index, selected], coverage


def interaction_support(cells, tables, source, target, ligand, receptor, score, min_cells):
    """Look up one prespecified directed pair. tables contains only successful runs."""
    if cells[["sample", "cell_type"]].isna().any().any() or min_cells < 1:
        raise ValueError("Need complete labels and a positive cell minimum")
    rows = []
    for sample, frame in cells.groupby("sample", observed=True, sort=False):
        ns = int((frame.cell_type == source).sum())
        nt = int((frame.cell_type == target).sum())
        value = np.nan
        if min(ns, nt) < min_cells:
            status = "too_few_cells"
        elif sample not in tables:
            status = "no_result"
        else:
            table = tables[sample]
            matches = table.loc[(table.source == source) & (table.target == target)
                                & (table.ligand_complex == ligand)
                                & (table.receptor_complex == receptor), score]
            if len(matches) > 1:
                raise ValueError("Choose one resource and one method per table")
            if len(matches):
                value = matches.iloc[0]
                status = "returned" if pd.notna(value) and np.isfinite(value) else "unscored"
            else:
                status = "not_returned"
        rows.append(dict(sample=sample, n_source=ns, n_target=nt, status=status,
                         source=source, target=target, ligand_complex=ligand,
                         receptor_complex=receptor, metric=score, value=value))
    return pd.DataFrame(rows)
