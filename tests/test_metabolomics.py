"""Analytical checks on small, explicitly labelled examples."""
import unittest

from importlib.util import find_spec

AVAILABLE = all(find_spec(k) for k in ("pandas", "numpy", "scipy", "sklearn"))
if AVAILABLE:
    import numpy as np
    import pandas as pd
    from scipy import stats

    from scripts.metabolomics import contrast, log_areas, pca, peak_quality, repeated_contrast


@unittest.skipUnless(AVAILABLE, "requires the omics environment")
class Metabolomics(unittest.TestCase):
    def test_donor_ids_across_assays_keep_leading_zeros(self):
        x = pd.DataFrame([[2., 3., 4., 6.]], columns=list("abcd"))
        m = pd.DataFrame({"donor": ["01", "1", "1 ", " 01"], "condition": list("AABB")}, index=x.columns)
        r = contrast(x, m.iloc[::-1], "A", "B", paired=True)
        self.assertEqual(r.loc[0, "n_pairs"], 2)
        self.assertAlmostEqual(r.loc[0, "effect"], 2.5)
        self.assertEqual(m.donor.iloc[2], "1 ")
        for missing in (" NA ", "N/A", "nan", None):
            with self.assertRaisesRegex(ValueError, "donor"):
                contrast(x, m.assign(donor=["01", missing, "02", "03"]), "A", "B")
        with self.assertRaisesRegex(ValueError, "technical"):
            contrast(x, m.assign(donor=["01", " 01 ", "02", "03"]), "A", "B")

    def test_changes_use_same_person_not_row_position(self):
        from scripts.metabolomics import paired_changes
        m = pd.DataFrame({"donor":["01","1","2","3","3","2"," 01","1 "],
                          "condition":list("AABBBBAA"), "visit":[0]*4 + [1]*4}, index=list("abcdefgh"))
        x = pd.DataFrame([[5,7,4,6,9,5,7,11], [5,7,4,6,9,5,np.nan,11]], columns=m.index)
        delta, people = paired_changes(x, m.iloc[::-1], 0, 1)
        r = contrast(delta, people, "B", "A")
        self.assertEqual(delta.loc[0].to_dict(), {"01":2, "1":4, "2":1, "3":3})
        self.assertEqual(r.loc[0, "effect"], 1.)
        self.assertEqual(r.loc[1, "n_test"], 1)
        self.assertEqual(r.loc[1, "status"], "too_few")
        with self.assertRaisesRegex(ValueError, "visit"):
            paired_changes(x.iloc[:, :-1], m.iloc[:-1], 0, 1)
        with self.assertRaisesRegex(ValueError, "condition"):
            paired_changes(x, m.assign(condition=list("AABBBBAB")), 0, 1)

    def test_infinite_log_signals_cannot_cancel_before_the_pair_check(self):
        from scripts.metabolomics import paired_changes
        meta = pd.DataFrame({"donor": ["A", "A", "B", "B"], "condition": ["a", "a", "b", "b"],
                             "visit": ["pre", "post", "pre", "post"]})
        for bad in [-np.inf, np.inf]:
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "infinite|无穷"):
                paired_changes(pd.DataFrame([[bad, bad, 0., 1.]]), meta, "pre", "post")
        valid = pd.DataFrame([[0., np.nan, 0., 1.], [np.nan, 0., 1., 3.]])
        delta, people = paired_changes(valid, meta, "pre", "post")
        self.assertEqual(people.loc["A", ["n_peaks_before", "n_peaks_after", "n_peaks_paired"]].tolist(),
                         [1, 1, 0])
        self.assertTrue(delta["A"].isna().all())
        self.assertEqual(delta["B"].tolist(), [1., 2.])

    def test_missing_peak_and_wholly_empty_visit_are_different(self):
        import warnings
        from scripts.metabolomics import paired_changes
        m = pd.DataFrame([(f"{g}{i:02}", g, visit) for g in "AB" for i in range(10)
                          for visit in ("pre", "post")], columns=["donor", "condition", "visit"])
        x = pd.DataFrame(np.random.default_rng(21).normal(size=(2, 40)), index=["X", "Y"])
        missing = m.donor.isin(["A08", "A09"]) & m.visit.eq("post")
        x.loc["X", missing] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            delta, people = paired_changes(x, m, "pre", "post")
        self.assertEqual(list(contrast(delta, people, "B", "A").n_test), [8, 10])
        self.assertEqual(people.loc["A08", "n_peaks_paired"], 1)
        x.loc["Y", missing] = np.nan
        with self.assertWarnsRegex(UserWarning, "A08.*post"):
            delta, people = paired_changes(x, m.iloc[::-1], "pre", "post")
        self.assertEqual(len(people), 20)
        self.assertEqual(people.index[people.n_peaks_after == 0].tolist(), ["A08", "A09"])
        self.assertEqual(people.loc["A08", "n_peaks_before"], 2)
        self.assertEqual(people.loc["A08", "n_peaks_paired"], 0)
        self.assertTrue(delta[["A08", "A09"]].isna().all().all())
        r = contrast(delta, people, "B", "A")
        self.assertEqual(list(r.n_test), [8, 8])
        self.assertEqual(list(r.n_reference), [10, 10])

    @unittest.skipUnless(find_spec("statsmodels"), "requires statsmodels")
    def test_remeasurement_respects_donor_batch_and_visit(self):
        x = pd.DataFrame([[2., 3., 4., 6.]])
        m = pd.DataFrame({"donor":["01","01 ","02","02"], "condition":list("AABB"),
                          "batch":["x"," x","x","y"]})
        with self.assertRaisesRegex(ValueError, "same-batch"):
            repeated_contrast(x, m, "A", "B")
        m["batch"] = list("xyxy")
        with self.assertRaisesRegex(ValueError, "visit"):
            repeated_contrast(x, m.assign(visit=[0,1,0,1]), "A", "B")
        with self.assertRaisesRegex(ValueError, "donor"):
            repeated_contrast(x, m.assign(donor=["NA","01","02","02"]), "A", "B")

    def test_qc_uses_actual_pool_and_preserves_unknowns(self):
        x = pd.DataFrame({'q1': [1., 0, np.nan], 'q2': [3., 0, 8], 'b': [10, 20, 2],
                          's': [2, 3, 4]})
        m = pd.DataFrame({'role': ['blank', 'sample', 'qc', 'qc'], 'batch': 'a'},
                         index=['b', 's', 'q1', 'q2'])
        out = peak_quality(x, m)
        self.assertAlmostEqual(out.loc[0, 'qc_cv_pct'], 100 / np.sqrt(2))
        self.assertEqual(out.loc[0, 'blank_median'], 10)
        self.assertEqual(out.loc[2, 'qc_detected'], 1)
        self.assertTrue(out.qc_cv_pct.iloc[1:].isna().all())
        m.loc['q2', 'batch'] = 'b'
        with self.assertRaises(ValueError):
            peak_quality(x, m)
        no_qc = peak_quality(x[['s']], m.loc[['s']])
        self.assertTrue(no_qc.qc_cv_pct.isna().all())

    def test_held_qc_not_used_for_fit_and_no_extrapolation(self):
        from scripts.metabolomics import qc_drift_check
        m = pd.DataFrame({'batch':1,'role':['qc']*6+['sample'],'order':range(7)}, index=list('abcdefg'))
        x = pd.DataFrame([[0,1,2,3,4,5,1000],[0,1,np.nan,3,4,5,6]],columns=m.index)
        r = qc_drift_check(x,m.iloc[::-1],holdout=['b','d','f'])
        self.assertEqual(r.loc[0,'usable'],2)
        self.assertAlmostEqual(r.loc[0,'after_mae'],0.)
        self.assertAlmostEqual(r.loc[0,'before_mae'],1.)
        x.loc[0,'b'] = 4
        self.assertAlmostEqual(qc_drift_check(x,m,holdout=['b','d','f']).loc[0,'after_mae'],1.5)
        with self.assertRaises(ValueError):
            qc_drift_check(x,m,holdout=['g'])

    def test_size_factors_do_not_depend_on_column_order(self):
        x = pd.DataFrame({'a': [1, 3, np.nan], 'b': [4, 12, 7]})
        log, factors = log_areas(x, 'median_ratio')
        np.testing.assert_allclose(factors, [.5, 2.])
        self.assertAlmostEqual(log.loc[1,'b'], np.log2(6))
        self.assertTrue(np.isnan(log.loc[2,'a']))
        z, _ = log_areas(x, 'external', pd.Series({'b': 4., 'a': 1.}))
        self.assertAlmostEqual(z.loc[0, 'a'], z.loc[0,'b'])
        with self.assertRaises(ValueError):
            log_areas(x.fillna(0), 'none')

    def test_projection_does_not_determine_axes(self):
        x = pd.DataFrame([[1, 3, 4, 5], [1, 2, 1, 2], [0, 8, 2, 2], [3, 3, 3, 3]],
                         columns=list('abcd'), index=list('WXYZ'))
        for mode in ('center', 'unit', 'pareto'):
            s, load, explained = pca(x, mode)
            with_extra = x.assign(qc=[200, 200, 10, 500])
            other, w, v = pca(with_extra, mode, fit_ids=x.columns)
            np.testing.assert_allclose(other.loc[s.index], s, atol=1e-12)
            pd.testing.assert_frame_equal(w, load)
            self.assertEqual(list(w.index), list('WXY'))
            scale = {'center': 0, 'unit': 1, 'pareto': .5}[mode]
            z = x.iloc[:3].T
            z = (z - z.mean()) / z.std()**scale
            expected = np.linalg.eigvalsh(z.cov())[::-1]
            np.testing.assert_allclose(v, expected[:2] / expected.sum())
        x.loc['Y','a'] = np.nan
        self.assertNotIn('Y', pca(x, 'unit')[1].index)
        self.assertIn('Y', pca(x, 'unit', missing='median')[1].index)
        self.assertTrue(np.isnan(x.loc['Y','a']))

    def test_projection_with_a_hole_has_explicit_observation_set(self):
        x = pd.DataFrame([[1, 2, 3, 5], [4, 9, 3, 7], [2, 3, 5, 4]], columns=list("abcd"))
        extended = x.assign(qc=[3., np.nan, 4.])
        with self.assertRaisesRegex(ValueError, "Missing projection"):
            pca(extended, 'pareto', fit_ids=x.columns)
        projected, load, _ = pca(extended, 'pareto', fit_ids=x.columns, missing='common')
        self.assertEqual(list(load.index), [0,2])
        direct, _, _ = pca(x.iloc[[0,2]], 'pareto')
        np.testing.assert_allclose(projected.loc[x.columns],direct)
        self.assertTrue(np.isnan(extended.loc[1,'qc']))

    @unittest.skipUnless(find_spec("statsmodels"), "requires statsmodels")
    def test_repeated_batches_count_animals_and_respect_estimability(self):
        m = pd.DataFrame([(i, 'B' if i>=10 else 'A', b)
                          for i in range(20) for b in range(4)],
                         columns=['donor','condition','batch'])
        rng = np.random.default_rng(2)
        y = (rng.normal(size=20)[m.donor] + 1.7*(m.condition=='B') +
             .36*m.batch + rng.normal(0,.25,len(m)))
        x = pd.DataFrame({'complete':y, 'sparse': y.mask((m.donor+m.batch)%5==3),
                          'confounded':y.where((m.donor<10)==(m.batch<2)),
                          'single':y.where(m.batch==0), 'one_side':y.where(m.donor<10),
                          'constant':1.}).T
        r = repeated_contrast(x,m.iloc[::-1],'A','B')
        self.assertEqual(list(r.status), ['tested','tested','confounded',
                                          'no_repeats','too_few','no_residual_variance'])
        # Balanced repeats: the group contrast equals the difference of donor means.
        subject_means = y.groupby(m.donor).mean()
        expected = subject_means.iloc[10:].mean() - subject_means.iloc[:10].mean()
        self.assertAlmostEqual(r.loc['complete','effect'],expected,places=6)
        self.assertEqual(list(r.n_test[:2]),[10,10])
        self.assertEqual(list(r.observations[:2]),[80,64])
        self.assertTrue(r.p_bh.iloc[2:].isna().all())
        rev = repeated_contrast(x.iloc[:2],m,'B','A')
        np.testing.assert_allclose(rev.effect,-r.effect.iloc[:2],atol=1e-6)
        with self.assertRaises(ValueError):
            repeated_contrast(x,m.assign(batch=1),'A','B')
        with self.assertRaises(ValueError):
            repeated_contrast(x,m.assign(donor=m.donor % 10),'A','B')

    @unittest.skipUnless(find_spec("statsmodels"), "requires statsmodels")
    def test_review_keeps_finite_effect_and_planned_family(self):
        m = pd.DataFrame([(i, 'A' if i < 10 else 'B', b)
                          for i in range(20) for b in range(4)],
                         columns=['donor', 'condition', 'batch'])
        rng = np.random.default_rng(7)
        y = (rng.normal(size=20)[m.donor] + 1.3*(m.condition == 'B') +
             .1*m.batch + rng.normal(0, .3, len(m)))
        # Same well-behaved data, rescaled to trigger the statsmodels boundary warning.
        x = pd.DataFrame({'normal': y, 'small': y / 100, 'again': y / 100}).T
        r = repeated_contrast(x, m, 'A', 'B')
        self.assertEqual(list(r.status), ['tested','review_fit','review_fit'])
        self.assertTrue(r.fit_note.iloc[1:].str.contains('boundary').all())
        np.testing.assert_allclose(r.effect.iloc[1:], r.effect.iloc[0] / 100, atol=1e-7)
        self.assertTrue(r.loc[['small','again'], ['p','p_bh','low95','high95']].isna().all().all())
        self.assertAlmostEqual(r.p_bh.iloc[0], min(1, 3 * r.p.iloc[0]))

    def test_welch_direction_unobserved_and_bh(self):
        x = pd.DataFrame([[1,2,4,3,8,11], [2,5,np.nan,1,8,8],
                          [np.nan,1,np.nan,2,3,4], [2,2,2,2,2,2]], columns=list('abcdef'))
        m = pd.DataFrame({'donor': list('123456'), 'condition':list('AAABBB')}, index=x.columns)
        r = contrast(x, m.iloc[::-1], 'A','B')
        ps = []
        for i in (0,1):
            test = stats.ttest_ind(x.iloc[i,3:], x.iloc[i,:3], equal_var=False, nan_policy='omit')
            np.testing.assert_allclose(r.loc[i, ['low95','high95']].values.astype(float),
                                       test.confidence_interval())
            ps.append(test.pvalue)
        np.testing.assert_allclose(r.p_bh[:2], [min(4*ps[0], 2*ps[1], 1.), min(2*ps[1], 1.)])
        self.assertEqual(list(r.status[2:]), ['too_few','no_variance'])
        self.assertTrue(r.p_bh[2:].isna().all())
        np.testing.assert_allclose(contrast(x,m,'B','A').effect, -r.effect)

    def test_paired_missing_is_feature_specific(self):
        x = pd.DataFrame([[2., 6., 9., 10., 4., 9.], [2., 6., 9., np.nan, 4., 9.]],
                         columns=list('abcdef'))
        m = pd.DataFrame({'donor':list('123312'), 'condition':list('AAABBB')}, index=x.columns)
        with self.assertRaises(ValueError):
            contrast(x,m,'A','B')
        r = contrast(x,m,'A','B',paired=True)
        self.assertEqual(list(r.n_pairs),[3,2])
        self.assertAlmostEqual(r.effect[1], 2.5)
        self.assertAlmostEqual(r.p[0], stats.ttest_1samp([2,3,1],0).pvalue)
        with self.assertRaises(ValueError):
            contrast(x.iloc[:, :-1],m.iloc[:-1],'A','B',paired=True)
