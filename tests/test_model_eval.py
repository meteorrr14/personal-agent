from importlib.util import find_spec
from itertools import permutations
import unittest


@unittest.skipUnless(find_spec("pandas") and find_spec("sklearn"), "needs the omics environment")
class ModelEvaluation(unittest.TestCase):
    def setUp(self):
        import pandas as pd
        self.samples = pd.DataFrame({"sample_id": [f"{i:03}" for i in range(8)],
                                     "donor": ["01", "02", "03", "04"] * 2})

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
        from scripts.model_eval import donor_folds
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
