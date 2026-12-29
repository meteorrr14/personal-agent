import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("sklearn") and find_spec("pandas"), "needs the omics environment")
class Blocks(unittest.TestCase):
    def test_saved_predictions_keep_visits_and_targets_but_reject_bad_handoffs(self):
        import numpy as np
        import pandas as pd
        from scripts.omics_blocks import block_errors

        p = pd.DataFrame({
            "sample_id": ["01", "1", "c", "b", "d"], "donor": list("AACBD"),
            "fold": [0, 0, 0, 1, 1], "target": "lipid",
            "observed": [0, 0, 3, 0, 4], "predicted": [5.25, 0, 3, 0, 4],
            "baseline": [2, 2, 2, 1, 1],
        })
        good = pd.concat([p, p.assign(target="protein")], ignore_index=True)
        errors = block_errors(good.astype(str))
        self.assertEqual(errors.n_samples.tolist(), [5, 5])
        self.assertEqual(errors.n_donors.tolist(), [4, 4])
        np.testing.assert_allclose(errors.donor_rmse, np.sqrt(5.25**2 / 8))
        np.testing.assert_allclose(errors.donor_baseline_rmse, np.sqrt(15 / 4))
        # Counting the high-error first visit twice would reverse the comparison.
        with self.assertRaisesRegex(ValueError, "sample_id.*target"):
            block_errors(pd.concat([p, p.iloc[:1]], ignore_index=True))
        with self.assertRaisesRegex(ValueError, "donor|供者"):
            block_errors(p.assign(fold=[0, 1, 0, 1, 1]))
        with self.assertRaisesRegex(ValueError, "fold|折"):
            block_errors(pd.concat([p, p.assign(target="protein").iloc[:3]]))
        with self.assertRaisesRegex(ValueError, "target"):
            block_errors(p.assign(target=p.target.mask(p.index == 0)))
        with self.assertRaisesRegex(ValueError, "fold"):
            block_errors(p.drop(columns="fold"))
        with self.assertRaisesRegex(ValueError, "sample_id|donor|供者"):
            block_errors(pd.concat([p, p.assign(target="protein", donor=list("XXCBD"))]))

    def test_holdout_never_sets_training_scale_or_baseline(self):
        import numpy as np
        import pandas as pd
        from scripts.omics_blocks import block_predictions, block_errors
        rng = np.random.default_rng(21)
        ids = [f"s{i}" for i in range(12)]
        f = pd.DataFrame({"sample_id": ids, "donor": ids, "fold": np.arange(12) % 3})
        x = pd.DataFrame(rng.normal(size=(12, 6)), index=ids)
        y = pd.DataFrame(rng.normal(size=(12, 2)), index=ids, columns=["p", "q"])
        pred = block_predictions(x, y.iloc[::-1], f, f)
        self.assertEqual(len(pred), 24)
        err = block_errors(pred)
        self.assertEqual(len(err), 2)
        np.testing.assert_allclose(err.rmse, err.donor_rmse)
        np.testing.assert_allclose(err.baseline_rmse, err.donor_baseline_rmse)
        with self.assertRaisesRegex(ValueError, "complete observations"):
            block_errors(pred.assign(predicted=pred.predicted.mask(pred.index == 0)))
        y.iloc[::3] += 100
        again = block_predictions(x, y, f, f)
        cols = ["predicted", "baseline"]
        np.testing.assert_allclose(pred.loc[pred.fold == 0, cols], again.loc[again.fold == 0, cols])
        with self.assertRaisesRegex(ValueError, "sample IDs"):
            block_predictions(x, y.iloc[:-1], f, f)

    def test_repeated_visits_can_reverse_comparison_to_training_mean(self):
        import numpy as np
        import pandas as pd
        from scripts.omics_blocks import block_predictions, block_errors

        visits = [.85, .90, .94, .98, 1.02, 1.06, 1.10, 1.15]
        d = pd.DataFrame({"donor": list("AAAAAAAABCDEF"),
                          "sample_id": [f"v{i}" for i in range(13)]})
        folds = d.assign(fold=[0]*10 + [1]*3)
        x = pd.DataFrame({"x": visits + [-1, 1, -1, 0, 1]}, index=d.sample_id)
        y = pd.DataFrame({"y": visits + [1, -1, -1, 0, 1]}, index=d.sample_id)
        pred = block_predictions(x, y, d, folds, ncomp=1)
        e = block_errors(pred.sample(frac=1, random_state=2)).loc["y"]
        self.assertEqual((e.n_samples, e.n_donors), (13, 6))
        self.assertLess(e.rmse, e.baseline_rmse)
        self.assertGreater(e.donor_rmse, e.donor_baseline_rmse)
        np.testing.assert_allclose([e.rmse, e.baseline_rmse, e.donor_rmse, e.donor_baseline_rmse],
                                   [.98641, 1.03749, 1.451956, 1.074641], atol=1e-5)
