"""代谢组探索分析。Rows are features and columns are sample IDs."""

import warnings

import numpy as np
import pandas as pd
from scipy import stats

from scripts.omics_ids import unit_ids


def _aligned(x, meta):
    if not x.index.is_unique or not x.columns.is_unique or not meta.index.is_unique:
        raise ValueError("Feature and sample IDs must be unique")
    if x.columns.hasnans or x.index.hasnans or set(x.columns) != set(meta.index):
        raise ValueError("Matrix and metadata IDs must match")
    return meta.loc[x.columns]


def peak_quality(area, meta):
    """单批次峰质控。Use one QC pool and pre-imputation linear areas."""
    m = _aligned(area, meta)
    if 'batch' in m and (m.batch.isna().any() or m.batch.nunique() != 1):
        raise ValueError("Split by analytical batch before comparing pooled QC")
    if not m.role.isin(['sample', 'qc', 'blank']).all():
        raise ValueError("Use role sample, qc or blank")
    if (area < 0).any().any() or np.isinf(area.to_numpy(float)).any():
        raise ValueError("Use non-negative areas. Mark non-detects as missing first")
    qc, blank, samples = (area.loc[:, m.role == k] for k in ('qc', 'blank', 'sample'))
    mean = qc.mean(axis=1)
    result = pd.DataFrame({
        'qc_total': qc.shape[1], 'qc_detected': qc.count(axis=1),
        'qc_cv_pct': 100 * qc.std(axis=1, ddof=1) / mean.where(mean > 0),
        'blank_total': blank.shape[1], 'blank_detected': blank.count(axis=1),
        'blank_median': blank.median(axis=1),
        'sample_total': samples.shape[1], 'sample_detected': samples.count(axis=1),
        'sample_median': samples.median(axis=1),
    })
    return result


def qc_drift_check(logx, meta, *, holdout):
    """Trial a within-batch log2 QC trend; do not substitute predictions for missing data.

    Fit piecewise lines on the specified training QC pool. Compare absolute residuals
    at held-out QC times. Return diagnostics, not a silently corrected study matrix.
    """
    m = _aligned(logx, meta)
    if m.batch.isna().any() or m.batch.nunique() != 1:
        raise ValueError("Use one analytical batch and QC pool at a time")
    order = pd.to_numeric(m['order'])
    if not np.isfinite(order).all() or not order.is_unique:
        raise ValueError("Use the acquisition order, once per injection")
    qc = m.index[m.role.eq('qc')]
    withheld = pd.Index(holdout)
    if not len(withheld) or not withheld.is_unique or not withheld.isin(qc).all():
        raise ValueError("Reserve distinct QC injections for evaluation")
    train = order.loc[qc.difference(withheld)].sort_values()
    if len(train) < 2:
        raise ValueError("Need bracketing QC in the training portion")
    times = order.loc[withheld].to_numpy()
    rows = []
    for values, check in zip(logx[train.index].to_numpy(float),
                             logx[withheld].to_numpy(float), strict=True):
        ok = np.isfinite(values)
        row = dict(train_qc=int(ok.sum()), held_qc=len(times), usable=0,
                   before_mae=np.nan, after_mae=np.nan)
        if ok.sum() >= 2:
            anchor = np.median(values[ok])
            prediction = np.interp(times, train.to_numpy()[ok], values[ok],
                                   left=np.nan, right=np.nan)
            valid = np.isfinite(prediction) & np.isfinite(check)
            if valid.any():
                row.update(usable=int(valid.sum()),
                           before_mae=np.mean(abs(check[valid]-anchor)),
                           after_mae=np.mean(abs(check[valid]-prediction[valid])))
        rows.append(row)
    return pd.DataFrame(rows,index=logx.index)


def log_areas(area, normalization, factors=None):
    """Return log2 signals and divisors. Input must be positive or missing."""
    if not area.columns.is_unique or not area.index.is_unique:
        raise ValueError("Feature and sample IDs must be unique")
    x = area.astype(float)
    if (x <= 0).any().any() or np.isinf(x.to_numpy()).any():
        raise ValueError("Resolve zero, non-detect and negative codes before log2")
    if factors is not None:
        if normalization != 'external':
            raise ValueError("Supply divisors only for external normalization")
        size = _aligned(x, factors).astype(float)
    elif normalization == 'none':
        size = pd.Series(1., index=x.columns)
    elif normalization == 'median_ratio':
        # Common features keep the comparison set constant across injections.
        common = np.log2(x.dropna())
        if common.empty:
            raise ValueError("Median ratios need features observed in every sample")
        ratios = np.exp2(common.sub(common.mean(axis=1), axis=0))
        size = ratios.median(axis=0)
    else:
        raise ValueError("Choose none, median_ratio, or external with a divisor per sample")
    if not np.isfinite(size).all() or (size <= 0).any():
        raise ValueError("Divisors must be finite and positive")
    return np.log2(x).sub(np.log2(size), axis=1), size.rename('divisor')


def pca(x, scale, *, fit_ids=None, missing='complete'):
    """Fit on specified samples and project the rest. Never change the input table."""
    from sklearn.decomposition import PCA

    if not x.index.is_unique or not x.columns.is_unique:
        raise ValueError("Feature and sample IDs must be unique")
    fit = x.columns if fit_ids is None else pd.Index(fit_ids)
    if not fit.is_unique or len(fit) < 3:
        raise ValueError("Need at least three distinct fit samples for a PC1/PC2 plot")
    a = x.T.astype(float)
    if np.isinf(a.to_numpy()).any():
        raise ValueError("Infinite values are not measurements")
    train = a.loc[fit]
    if missing == 'complete':
        a = a.loc[:, train.notna().all()]
    elif missing == 'common':
        # Joint descriptive view only. Projection samples influence which features survive.
        a = a.dropna(axis=1)
    elif missing == 'median':
        a = a.fillna(train.median())
    else:
        raise ValueError("Choose complete, common or median for exploratory PCA")
    sd = a.loc[fit].std(ddof=1)
    sd = sd[sd > 0]
    if len(sd) < 2:
        raise ValueError("Fewer than two usable, variable features")
    a = a[sd.index]
    if a.isna().any().any():
        raise ValueError("Missing projection values: omit incomplete projections or refit on common features for a joint display")
    if scale not in ('center', 'pareto', 'unit'):
        raise ValueError("Choose center, pareto or unit")
    divisor = {'center': sd**0, 'pareto': np.sqrt(sd), 'unit': sd}[scale]
    z = a.div(divisor, axis=1)
    model = PCA(n_components=2, svd_solver='full').fit(z.loc[fit])
    if model.singular_values_[1] <= model.singular_values_[0] * max(z.loc[fit].shape) * np.finfo(float).eps:
        raise ValueError("No independent second component")
    pcs = ['PC1', 'PC2']
    scores = pd.DataFrame(model.transform(z), index=z.index, columns=pcs)
    weights = pd.DataFrame(model.components_.T, index=z.columns, columns=pcs)
    explained = pd.Series(model.explained_variance_ratio_, index=pcs, name='variance_fraction')
    return scores, weights, explained


def contrast(x, meta, reference, test, *, paired=False):
    """Two groups, no covariates. Pass all planned features after QC as one BH family."""
    m = _aligned(x, meta)
    if reference == test or set(m.condition) != {reference, test}:
        raise ValueError("Select exactly the two distinct conditions to compare")
    m["donor"] = unit_ids(m.donor)
    if m.duplicated(['donor', 'condition']).any():
        raise ValueError("Resolve technical replicates before testing; for cross-batch repeats see repeated_contrast")
    if not paired and m.donor.duplicated().any():
        raise ValueError("Repeated donors are not independent")
    if np.isinf(x.to_numpy(float)).any():
        raise ValueError("Exclude infinite values")
    def group(label):
        rows = m.loc[m.condition == label]
        return x.loc[:, rows.index].set_axis(rows.donor, axis=1).astype(float)
    a, b = group(reference), group(test)
    result = pd.DataFrame({'n_reference': a.count(axis=1), 'n_test': b.count(axis=1)})
    if paired:
        if set(a.columns) != set(b.columns):
            raise ValueError("Resolve unmatched donors before paired testing")
        delta = b - a
        n = delta.count(axis=1)
        result['n_pairs'] = n
        effect, se, df = delta.mean(axis=1), delta.sem(axis=1), n - 1
        enough = n >= 2
    else:
        na, nb = result.n_reference, result.n_test
        va, vb = a.var(axis=1) / na, b.var(axis=1) / nb
        effect = b.mean(axis=1) - a.mean(axis=1)
        se = np.sqrt(va + vb)
        df = (va + vb)**2 / (va**2 / (na - 1) + vb**2 / (nb - 1))
        enough = (na >= 2) & (nb >= 2)
    valid = enough & (se > 0) & np.isfinite(df)
    result['effect'] = effect
    result['status'] = np.where(~enough, 'too_few', np.where(valid, 'tested', 'no_variance'))
    result[['low95', 'high95', 'p']] = np.nan
    if valid.any():
        ci = se[valid] * stats.t.ppf(.975, df[valid])
        p = 2 * stats.t.sf((effect[valid] / se[valid]).abs(), df[valid])
        result.loc[valid, 'low95'] = effect[valid] - ci
        result.loc[valid, 'high95'] = effect[valid] + ci
        result.loc[valid, 'p'] = p
    return _adjust(result)


def paired_changes(x, meta, before, after):
    """两组变化量之差的输入。Align two visits per donor and return after − before, plus group labels.

    Keep absent peak values missing. Report coverage in the supplied peak table per donor.
    Require one specimen per visit and a fixed group per person.
    Pass the result to contrast for independent groups without covariates.
    """
    m = _aligned(x, meta)
    if np.isinf(x.to_numpy(float)).any():
        raise ValueError("配对前发现无穷值，请核对取对数前的零值和未检出编码")
    m["donor"] = unit_ids(m.donor)
    m["visit"] = unit_ids(m.visit)
    if (before == after or set(m.visit) != {before, after}
            or m.duplicated(["donor", "visit"]).any() or len(m) != 2 * m.donor.nunique()):
        raise ValueError("Need exactly one sample per donor and visit. Check missing visits and replicates.")
    if m.condition.isna().any() or m.groupby("donor", observed=True).condition.nunique().ne(1).any():
        raise ValueError("Each donor needs a fixed condition for comparing changes")
    first, last = (m.loc[m.visit == visit] for visit in (before, after))
    people = first[["donor", "condition"]].set_index("donor", drop=False)
    baseline = x.loc[:, first.index].astype(float).set_axis(first.donor, axis=1)
    followup = x.loc[:, last.index].astype(float).set_axis(last.donor, axis=1)
    delta = (followup - baseline).loc[:, people.index]
    people["n_peaks_before"] = baseline.count()
    people["n_peaks_after"] = followup.count()
    people["n_peaks_paired"] = delta.count()
    empty = [f"{donor}/{visit}" for visit, counts in
             ((before, people.n_peaks_before), (after, people.n_peaks_after))
             for donor in counts.index[counts.eq(0)]]
    if empty:
        warnings.warn("当前峰表中整次访视全空（供者/访视）" + "、".join(empty)
                      + "。请核对原表和进样记录。", UserWarning, stacklevel=2)
    return delta, people


def repeated_contrast(x, meta, reference, test):
    """同一标本跨批重测，调整批次后的组间比较。

    Use log2 intensities without filled-in values. Fit a random intercept per donor
    and fixed batch effects per feature. Wald inference is asymptotic. Pass a whole
    planned BH family after QC. A review_fit estimate is diagnostic only.
    """
    from statsmodels.regression.mixed_linear_model import MixedLM
    from statsmodels.tools.sm_exceptions import ConvergenceWarning

    m = _aligned(x, meta)
    if reference == test or set(m.condition) != {reference, test}:
        raise ValueError("Choose two distinct biological groups")
    for key in ('donor', 'batch'):
        m[key] = unit_ids(m[key])
    if "visit" in m and m.groupby("donor", observed=True).visit.nunique().gt(1).any():
        raise ValueError("Multiple visits per donor: use paired_changes or a longitudinal design")
    if m.groupby('donor', observed=True).condition.nunique().gt(1).any():
        raise ValueError("A donor changes condition: use a paired or longitudinal design")
    if m.duplicated(['donor','batch']).any():
        raise ValueError("Resolve same-donor, same-batch technical replicates first")
    if not m.donor.duplicated().any():
        raise ValueError("No repeated donors: use an independent-sample model")
    if np.isinf(x.to_numpy(float)).any():
        raise ValueError("Exclude infinite measurements")

    donor = pd.factorize(m.donor)[0]
    batch = pd.factorize(m.batch)[0]
    group = m.condition.eq(test).to_numpy(dtype=int)
    def fit_peak(values):
        present = np.isfinite(values)
        ids, arm, runs = donor[present], group[present], batch[present]
        y = values[present]
        n_a, n_b = (len(np.unique(ids[arm == k])) for k in (0, 1))
        batches = np.unique(runs)
        row = dict(n_reference=n_a, n_test=n_b, observations=len(y),
                   batches=len(batches), status='too_few', fit_note='', effect=np.nan,
                   low95=np.nan, high95=np.nan, p=np.nan, donor_var=np.nan)
        if min(n_a, n_b) < 2:
            return row
        if len(batches) < 2 or len(y) == n_a + n_b:
            return dict(row, status='no_repeats')
        design = np.column_stack((np.ones(len(y)), arm, runs[:, None] == batches[1:]))
        if np.linalg.matrix_rank(design) < design.shape[1]:
            return dict(row, status='confounded')
        if len(y) <= design.shape[1] + 1:
            return row
        if np.linalg.matrix_rank(np.column_stack((design,y))) == design.shape[1]:
            return dict(row, status='no_residual_variance')
        try:
            with warnings.catch_warnings(record=True) as notes:
                warnings.simplefilter("always", ConvergenceWarning)
                warnings.simplefilter("always", RuntimeWarning)
                model = MixedLM(y, design, groups=ids)
                result = model.fit(reml=True, method='powell', disp=False)
                se = result.bse_fe[1]
                variance = result.cov_re[0,0]
                estimate = result.fe_params[1]
        except np.linalg.LinAlgError:
            return dict(row, status='singular')
        row['donor_var'] = variance
        row['fit_note'] = ' | '.join(dict.fromkeys(
            str(w.message) for w in notes
            if issubclass(w.category, (ConvergenceWarning, RuntimeWarning))
            or 'singular' in str(w.message).lower()))
        if not result.converged:
            return dict(row, status='not_converged')
        # A boundary warning can be scale-dependent. Preserve a converged contrast
        # for diagnosis, without implying that its uncertainty is trustworthy.
        if np.isfinite(estimate):
            row['effect'] = estimate
        if not np.isfinite([estimate, se, variance]).all() or se <= 0 or variance <= 0:
            return dict(row, status='review_fit', fit_note=row['fit_note'] or 'Invalid estimate or variance')
        if row['fit_note']:
            return dict(row, status='review_fit')
        half = stats.norm.ppf(.975)*se
        return dict(row, status='tested', low95=estimate-half,
                    high95=estimate+half, p=2*stats.norm.sf(abs(estimate/se)))

    rows = [fit_peak(y) for y in x.to_numpy(float)]
    return _adjust(pd.DataFrame(rows, index=x.index))


def _adjust(result):
    valid = result.status == 'tested'
    result['p_bh'] = np.nan
    if valid.any():
        # Keep the prespecified family size, including failed fits. The 1s are
        # internal placeholders for adjustment only, never reported as p-values.
        planned = result.p.where(valid, 1.).to_numpy()
        adjusted = stats.false_discovery_control(planned, method='bh')
        result.loc[valid, 'p_bh'] = adjusted[valid.to_numpy()]
    return result
