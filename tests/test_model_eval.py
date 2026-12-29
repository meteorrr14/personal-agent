from importlib.util import find_spec
from itertools import permutations
import unittest


@unittest.skipUnless(find_spec("pandas") and find_spec("sklearn"), "needs the omics environment")
class ModelEvaluation(unittest.TestCase):
    def setUp(self):
        import pandas as pd
        self.samples = pd.DataFrame({"sample_id": [f"{i:03}" for i in range(8)],
                                     "donor": ["01", "02", "03", "04"] * 2})

    def test_nested_cv_preserves_donors_and_training_only_transforms(self):
        import numpy as np
        import pandas as pd
        from scripts.model_eval import nested_binary
        g = np.tile(np.arange(24), 2)
        lab = pd.DataFrame({'donor':g, 'outcome':g%2})
        x = pd.DataFrame(np.random.default_rng(8).normal(size=(48,4)))
        x.iloc[2,0] = np.nan
        with self.assertRaises(ValueError):
            nested_binary(x, lab, 1)
        def fit(features):
            return nested_binary(features,lab.iloc[::-1],1,outer=3,inner=2,technical_median=True)
        p, f, cal = fit(x)
        self.assertEqual(len(p), 24)
        self.assertEqual(cal.n.sum(),24)
        self.assertEqual(set(f.n_train),{16})
        self.assertEqual(set(f.n_test),{8})
        # If the held-out donors were used for selection this could change fold zero.
        changed = x.copy()
        changed.loc[lab.donor.isin(p.index[p.fold.eq(0)]),:] = 999
        _, g2, _ = fit(changed)
        self.assertEqual(f.loc[0,'alpha'],g2.loc[0,'alpha'])
        self.assertEqual(f.loc[0,'k'],g2.loc[0,'k'])
        wrong = lab.copy()
        wrong.loc[0,'outcome'] = 1
        with self.assertRaisesRegex(ValueError,"longitudinal"):
            nested_binary(x, wrong, 1, technical_median=True)

    def test_hold_out_a_whole_domain_for_selection_and_testing(self):
        import numpy as np
        import pandas as pd
        from scripts.model_eval import nested_binary
        lab = pd.DataFrame({'donor': np.arange(32), 'outcome': [0, 1] * 16,
                            'site': np.repeat(list("ABCD"), 8)})
        x = pd.DataFrame(np.random.default_rng(71).normal(size=(32, 5)))
        def fit(m):
            return nested_binary(x, m.iloc[::-1], 1, outer='site', inner='site')
        p, scores, _ = fit(lab)
        self.assertEqual(set(scores.held_out), set(lab.site))
        for i, f in scores.iterrows():
            self.assertEqual(set(p.index[p.fold.eq(i)]), set(lab.donor[lab.site.eq(f.held_out)]))
        # Random donor folds can still run with two sites. Nested site holdout cannot.
        with self.assertRaisesRegex(ValueError, 'groups'):
            fit(lab.assign(site=np.repeat(['A','B'],16)))
        with self.assertRaisesRegex(ValueError, 'class'):
            fit(lab.assign(outcome=lab.outcome.where(lab.site.ne('B'),0)))
        m = lab.copy()
        m.loc[8, 'donor'] = 0
        with self.assertRaisesRegex(ValueError, 'one group'):
            nested_binary(x, m, 1, outer='site', inner='site', technical_median=True)

    def test_donor_spelling_cannot_create_independent_validation_rows(self):
        from scripts.model_eval import nested_binary
        import pandas as pd
        m = pd.DataFrame({"donor":["01"," 01","1","2"], "outcome":[0,0,1,1]})
        x = pd.DataFrame({"a":[1.,2.,3.,4.]})
        with self.assertRaisesRegex(ValueError, "technical"):
            nested_binary(x, m, 1)
        with self.assertRaisesRegex(ValueError, "donor"):
            nested_binary(x, m.assign(donor=["01"," NA ","1","2"]), 1)

    def test_reuse_by_id_and_exhaustive_holdout(self):
        from scripts.model_eval import donor_folds
        from sklearn.model_selection import PredefinedSplit
        d = self.samples
        f = donor_folds(d, n_splits=2)
        aligned = donor_folds(d, f.iloc[::-1].astype(str))
        self.assertTrue(f.equals(aligned))
        tested = []
        for train, test in PredefinedSplit(aligned.fold).split():
            self.assertFalse(set(d.iloc[train].donor) & set(d.iloc[test].donor))
            tested.extend(test)
        self.assertEqual(sorted(tested), list(range(len(d))))

    def test_reject_wrong_population_or_training_only_rows(self):
        import pandas as pd
        from scripts.model_eval import donor_folds
        labels = pd.Categorical(["01", " 02", "03", "04"] * 2)
        with self.assertRaisesRegex(ValueError, "whitespace"):
            donor_folds(self.samples.assign(donor=labels), n_splits=2)
        d = self.samples
        f = donor_folds(d, n_splits=2)
        for field, value in [("sample_id", "other"), ("donor", "wrong"), ("fold", -1),
                             ("fold", None), ("fold", 1 - f.fold.iat[0])]:
            broken = f.copy()
            broken.loc[0, field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                donor_folds(d, broken)
        with self.assertRaises(ValueError):
            donor_folds(d.iloc[:-1], f)

    def test_rank_bounds_against_all_tie_breaks(self):
        import pandas as pd
        from scripts.model_eval import compare_topk
        a = pd.Series([9, 8, 8, 8, 3, 2], index=list("ABCDEF"))
        b = pd.Series([1, 3, 2, 7, 8, 9], index=list("FEDCBA"))
        known = {"B", "C", "X"}
        bounds = compare_topk(a, b, sorted(known), 3)
        hits = [len(set(order[:2]) & known) for order in permutations("BCD")]
        self.assertEqual(bounds.hits_min.tolist(), [min(hits), 2])
        self.assertEqual(bounds.hits_max.tolist(), [max(hits), 2])
        self.assertEqual(bounds.covered.tolist(), [2, 2])
        self.assertEqual(bounds.recall_min.tolist(), [1/3, 2/3])
        with self.assertRaisesRegex(ValueError, "pools differ"):
            compare_topk(a, b.rename(index={"A": "X"}), sorted(known), 3)
        with self.assertRaisesRegex(ValueError, "finite"):
            compare_topk(a, b.mask(b == 9), sorted(known), 3)
