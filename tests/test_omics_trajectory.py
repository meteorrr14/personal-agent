from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("pandas") and find_spec("scipy"), "requires pandas and scipy")
class CellOrder(unittest.TestCase):
    def test_order_comparison_uses_shared_finite_cells_in_one_branch(self):
        import pandas as pd
        from scripts.omics_trajectory import compare_orders

        left = pd.DataFrame({"cell_id": list("abcdefg"), "pseudotime": [0, 2, 1, 3, 4, 5, 6]})
        right = pd.DataFrame({"cell_id": list("gcedba"), "pseudotime": [0, 7, None, float("inf"), 6, 8]})
        out, rho = compare_orders(left, right, list("fedcba"))
        self.assertEqual(out.index.tolist(), list("fedcba"))
        self.assertEqual(out.right_status.tolist(), ["absent", "nonfinite", "nonfinite"] + ["finite"] * 3)
        self.assertEqual(out.left_rank.notna().sum(), 3)
        self.assertAlmostEqual(out.at["c", "left_rank"], 2 / 3)
        self.assertAlmostEqual(rho, -1.)
        with self.assertRaises(ValueError):
            compare_orders(pd.concat([left, left]), right, ["a"])

    @unittest.skipUnless(find_spec("scanpy"), "requires scanpy")
    def test_root_is_relocated_and_other_components_are_not_late_cells(self):
        import anndata as ad
        import numpy as np
        import scanpy as sc
        from scripts.omics_trajectory import dpt_cells

        x = np.r_[np.arange(30), 100 + np.arange(30)].astype(float)
        a = ad.AnnData(np.column_stack([x, np.sin(x)]))
        a.obs_names = [f"c{i}" for i in range(len(x))]
        sc.pp.neighbors(a, n_neighbors=6, use_rep="X", key_added="custom")
        a.uns["iroot"] = 0
        out = dpt_cells(a, "c59", n_dcs=5, neighbors_key="custom").set_index("cell_id")
        self.assertEqual(out.at["c59", "pseudotime"], 0)
        self.assertTrue(out.pseudotime.iloc[:30].isna().all())
        self.assertTrue(np.isfinite(out.pseudotime.iloc[30:]).all())
        self.assertEqual(a.uns["iroot"], 0)
        self.assertNotIn("dpt_pseudotime", a.obs)
        with self.assertRaises(ValueError):
            dpt_cells(a, "absent", neighbors_key="custom")
