from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("pandas"), "needs the omics environment")
class Signals(unittest.TestCase):
    def test_keep_samples_that_lack_a_score(self):
        import pandas as pd
        from scripts.omics_signals import interaction_support
        cells = pd.DataFrame(dict(sample=list("AABBCCD"), cell_type=list("xyxyxyx")))
        tab = pd.DataFrame([dict(source="x", target="y", ligand_complex="p",
                                 receptor_complex="q_r", rank=0.)])
        ans = interaction_support(cells, {"A": tab, "B": tab.iloc[:0]},
                                  "x", "y", "p", "q_r", "rank", 1)
        self.assertEqual(ans.status.tolist(), ["returned", "not_returned", "no_result", "too_few_cells"])
        self.assertEqual(ans.value.iloc[0], 0)
        self.assertTrue(ans.value.iloc[1:].isna().all())

    @unittest.skipUnless(find_spec("decoupler"), "needs decoupler")
    def test_signed_weights_and_target_coverage(self):
        import decoupler as dc
        import numpy as np
        from scripts.omics_signals import signed_activity
        a, net = dc.ds.toy(seed=42)
        x = a.to_df()
        forward, coverage = signed_activity(x, net, 3)
        reverse, _ = signed_activity(x, net.assign(weight=-net.weight), 3)
        np.testing.assert_allclose(forward, -reverse)
        self.assertAlmostEqual(forward.at["C01", "T1"], 5.233404, places=5)
        few, coverage = signed_activity(x.drop(columns="G01"), net, 3)
        self.assertEqual(coverage.at["T1", "measured"], 2)
        self.assertNotIn("T1", few.columns)
        with self.assertRaises(ValueError):
            signed_activity(x, net.loc[[0, 0]], 1)
