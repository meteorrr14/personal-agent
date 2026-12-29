"""跨组学预测。Held-out two-block PLS on the same sampled units in X and Y."""
import numpy as np
import pandas as pd

from scripts.model_eval import donor_folds
from scripts.omics_ids import unit_ids


def block_predictions(x, y, samples, folds, ncomp=2):
    """用配对样本预测另一层组学。Fit PLS and its mean baseline within each training fold."""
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
    """按测量和供者等权分别比较模型与训练折均值。Use one held-out prediction per sample and target.

    For equal donor weight, average squared errors within each donor, then across
    donors, then take the square root. Both estimates use the same predictions.
    """
    if not np.isfinite(rows[["observed", "predicted", "baseline"]].to_numpy(float)).all():
        raise ValueError("Compare model and baseline on the same complete observations")
    errors = rows[["target"]].assign(
        donor=unit_ids(rows.donor),
        rmse=(rows.predicted - rows.observed)**2,
        baseline_rmse=(rows.baseline - rows.observed)**2,
    )
    samples = errors.groupby("target", sort=False, observed=True)
    per_donor = errors.groupby(["target", "donor"], sort=False, observed=True).mean()
    donors = per_donor.groupby(level="target", sort=False, observed=True)
    out = np.sqrt(samples[["rmse", "baseline_rmse"]].mean())
    out = out.join(np.sqrt(donors.mean()).add_prefix("donor_"))
    return out.assign(n_samples=samples.size(), n_donors=donors.size())
