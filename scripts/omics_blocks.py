"""Held-out two-block PLS. X and Y rows must represent the same sampled units."""
import numpy as np
import pandas as pd

from scripts.model_eval import donor_folds


def block_predictions(x, y, samples, folds, ncomp=2):
    from sklearn.cross_decomposition import PLSRegression

    f = donor_folds(samples, folds)
    for block in (x, y):
        if (not block.index.is_unique or set(block.index) != set(f.sample_id)
                or not block.columns.is_unique or not np.isfinite(block.to_numpy()).all()):
            raise ValueError("Use complete blocks, unique features and the exact same sample IDs")
    x, y = x.loc[f.sample_id], y.loc[f.sample_id]
    rows = []
    for fold in sorted(f.fold.unique()):
        held = f.fold.to_numpy() == fold
        tx, ty = x.loc[~held], y.loc[~held]
        keep = tx.nunique() > 1
        if (ty.nunique() < 2).any() or not 1 <= ncomp <= min(keep.sum(), len(tx) - 1):
            raise ValueError("Check training-fold target variation and requested component count")
        fit = PLSRegression(n_components=ncomp, scale=True)
        fit.fit(tx.loc[:, keep], ty)
        pred = fit.predict(x.loc[held, keep]).reshape(held.sum(), y.shape[1])
        for j, name in enumerate(y.columns):
            rows.append(f.loc[held].assign(target=name, observed=y.loc[held, name].to_numpy(),
                                         predicted=pred[:, j], baseline=ty[name].mean()))
    return pd.concat(rows, ignore_index=True)


def block_errors(rows):
    """Compare held-out predictions to predicting each training fold's mean."""
    error = rows.predicted - rows.observed
    null = rows.baseline - rows.observed
    mse = rows.assign(rmse=error**2, baseline_rmse=null**2).groupby(
        "target", sort=False)[["rmse", "baseline_rmse"]].mean()
    return np.sqrt(mse)
