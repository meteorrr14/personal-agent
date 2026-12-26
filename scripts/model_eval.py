"""Grouped test folds and fixed-pool ranking comparisons. No fitting or tuning."""
import numpy as np
import pandas as pd


def donor_folds(samples, folds=None, *, n_splits=3):
    """Generate or align one exhaustive round of donor-held-out test folds."""
    keys = ["sample_id", "donor"]
    d = samples[keys].reset_index(drop=True).copy()
    for frame in (d,) if folds is None else (d, folds):
        for key in keys:
            ids = frame[key].astype("string")
            if ids.ne(ids.str.strip()).any():
                raise ValueError(f"Remove surrounding whitespace in {key} before splitting")
            if ids.isna().any() or ids.str.upper().isin(["", "NA", "NAN", "N/A"]).any():
                raise ValueError(f"Missing {key}")
        if not frame.sample_id.is_unique:
            raise ValueError("Duplicate sample_id")
    if folds is None:
        from sklearn.model_selection import GroupKFold

        split = GroupKFold(n_splits=n_splits)
        for i, (_, rows) in enumerate(split.split(d, groups=d.donor)):
            d.loc[rows, "fold"] = i
        d["fold"] = d.fold.astype(int)
    else:
        if set(d.sample_id) != set(folds.sample_id):
            raise ValueError("Sample IDs differ from the fold table")
        f = folds.set_index("sample_id").loc[d.sample_id]
        if not np.array_equal(f.donor.to_numpy(), d.donor.to_numpy()):
            raise ValueError("Donor assignments differ")
        if not f.fold.astype(str).str.fullmatch("[0-9]+").all():
            raise ValueError("Use non-negative integer fold IDs; -1 is not a test fold")
        d["fold"] = f.fold.to_numpy(dtype=int)
    if d.fold.nunique() < 2 or d.groupby("donor", observed=True).fold.nunique().gt(1).any():
        raise ValueError("Need at least two folds, with each donor in only one fold")
    return d


def compare_topk(baseline, trial, positives, k):
    """Compare two candidate-indexed score Series for one scope and seed (higher wins).

    All prespecified positives count in the denominator, including those filtered
    out before ranking. Bounds cover all ways of breaking a tie at position k.
    """
    if not isinstance(k, (int, np.integer)) or not 1 <= k <= len(baseline):
        raise ValueError("k must be an integer within the candidate pool")
    truth = pd.Index(positives).unique()
    for ids in (baseline.index, trial.index, truth):
        if not len(ids) or ids.hasnans or not ids.is_unique or (ids.astype(str).str.strip() == "").any():
            raise ValueError("Use nonempty, unique candidate IDs and a nonempty reference set")
    if set(baseline.index) != set(trial.index):
        raise ValueError("Candidate pools differ; do not silently intersect them")

    def evaluate(scores):
        if not pd.api.types.is_numeric_dtype(scores) or scores.isna().any() or not np.isfinite(scores).all():
            raise ValueError("All candidate scores must be finite numbers")
        cutoff = scores.nlargest(k).iloc[-1]
        hits = scores.index.isin(truth)
        above, tied = scores > cutoff, scores == cutoff
        slots = k - int(above.sum())
        fixed = int((above & hits).sum())
        low = fixed + max(0, slots - int((tied & ~hits).sum()))
        high = fixed + min(slots, int((tied & hits).sum()))
        return dict(pool=len(scores), known=len(truth), covered=int(hits.sum()), k=k,
                    at_cutoff=int(tied.sum()), slots=slots, hits_min=low, hits_max=high,
                    recall_min=low / len(truth), recall_max=high / len(truth))

    return pd.DataFrame([evaluate(baseline), evaluate(trial)], index=["baseline", "trial"])
