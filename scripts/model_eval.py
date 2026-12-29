"""Donor-level model evaluation, nested validation and fixed-pool ranking comparisons."""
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


def nested_binary(features, samples, positive, *, outer=5, inner=3, seed=0,
                  technical_median=False):
    """Out-of-fold probabilities for one time-fixed binary outcome per donor.

    Input is samples x numeric features, indexed by sample_id. Collapse repeat
    assays only when they measure the same baseline material. Integers request
    stratified donor folds. A metadata column name requests leave-one-group-out
    for that level (e.g. outer='site', inner='site'). Keep group IDs out of X.
    """
    from sklearn.feature_selection import SelectKBest, VarianceThreshold, f_classif
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import brier_score_loss, roc_auc_score
    from sklearn.model_selection import StratifiedKFold, GridSearchCV, LeaveOneGroupOut
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    if (not features.index.is_unique or features.index.hasnans or not features.columns.is_unique
            or not samples.index.is_unique or set(samples.index) != set(features.index)):
        raise ValueError("Unique, matching sample IDs and unique feature names required")
    m = samples.loc[features.index, ['donor','outcome']]
    if m.isna().any().any() or m.astype(str).apply(lambda s: s.str.strip().eq('')).any().any():
        raise ValueError("Every row needs a donor and outcome")
    y = m.groupby("donor", observed=True).outcome
    if y.nunique().gt(1).any():
        raise ValueError("Changing outcomes need a longitudinal design")
    if not technical_median and m.donor.duplicated().any():
        raise ValueError("Are these technical replicates of the same baseline specimen?")
    x = features.astype(float)
    if np.isinf(x.to_numpy()).any():
        raise ValueError("Resolve infinite values before fitting")
    # No information crosses biological units here. Split before any learned transform.
    x = x.groupby(m.donor, observed=True).median()
    label = y.first().loc[x.index]
    if label.nunique() != 2 or not label.eq(positive).any():
        raise ValueError("Specify the positive class of a binary outcome")
    label = label.eq(positive).astype(int)
    def splits(target, rule, random_state):
        if isinstance(rule, str):
            raw = samples.loc[m.index, rule]
            by_donor = raw.groupby(m.donor, observed=True)
            if (raw.isna().any() or raw.astype(str).str.strip().eq('').any()
                    or by_donor.nunique().gt(1).any()):
                raise ValueError(f"Each donor must belong to one group in {rule}")
            groups = by_donor.first().loc[target.index]
            if groups.nunique() < 2:
                raise ValueError(f"Need at least two groups of {rule} in this training split")
            if target.groupby(groups, observed=True).nunique().lt(2).any():
                raise ValueError("This AUC and log-loss example needs both classes in each group")
            return LeaveOneGroupOut().split(target, groups=groups), groups
        if rule < 2 or target.value_counts().min() < rule:
            raise ValueError("Reduce splits: both classes need independent donors in each test fold")
        cv = StratifiedKFold(n_splits=rule, shuffle=True, random_state=random_state)
        return cv.split(target, target), None

    predictions, fitted = [], []
    outer_cv, groups = splits(label, outer, seed)
    for fold, (train,test) in enumerate(outer_cv):
        xt, yt = x.iloc[train], label.iloc[train]
        xv, yv = x.iloc[test], label.iloc[test]
        inner_cv, _ = splits(yt, inner, seed+fold+1)
        pipeline = make_pipeline(SimpleImputer(strategy="median"), VarianceThreshold(),
                                 StandardScaler(), SelectKBest(f_classif),
                                 LogisticRegression(max_iter=1000))
        search = GridSearchCV(
            pipeline, {"selectkbest__k": [1, "all"], "logisticregression__alpha": [10.,1.,.1]},
            cv=inner_cv, scoring='neg_log_loss', error_score="raise")
        search.fit(xt, yt)
        prob = search.predict_proba(xv)[:,1]
        base = np.full(len(test),yt.mean())
        predictions.append(pd.DataFrame(dict(fold=fold,outcome=yv,probability=prob,
                                             baseline=base),index=xv.index))
        fitted.append(dict(fold=fold,n_train=len(train),n_test=len(test),positive=int(yv.sum()),
                           auc=roc_auc_score(yv,prob), brier=brier_score_loss(yv,prob),
                           baseline_brier=brier_score_loss(yv,base),
                           alpha=search.best_params_["logisticregression__alpha"],
                           k=search.best_params_["selectkbest__k"]))
        if groups is not None:
            fitted[-1]['held_out'] = groups.iloc[test[0]]
    oof = pd.concat(predictions).loc[x.index]
    bins = pd.cut(oof.probability, bins=np.linspace(0,1,6), include_lowest=True)
    calibration = oof.groupby(bins, observed=True).agg(
        n=('outcome','size'), mean_predicted=('probability','mean'), observed=('outcome','mean'))
    return oof, pd.DataFrame(fitted).set_index('fold'), calibration.rename_axis('predicted_bin')
