import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("sklearn") and find_spec("pandas"), "needs the omics environment")
class Blocks(unittest.TestCase):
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
        self.assertEqual(len(block_errors(pred)), 2)
        y.iloc[::3] += 100
        again = block_predictions(x, y, f, f)
        cols = ["predicted", "baseline"]
        np.testing.assert_allclose(pred.loc[pred.fold == 0, cols], again.loc[again.fold == 0, cols])
        with self.assertRaisesRegex(ValueError, "sample IDs"):
            block_predictions(x, y.iloc[:-1], f, f)
