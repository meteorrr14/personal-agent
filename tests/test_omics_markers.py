import importlib.util
from pathlib import Path
import tempfile
import unittest

from scripts.omics_markers import collect


@unittest.skipUnless(importlib.util.find_spec("anndata"), "requires anndata")
class MarkerEvidence(unittest.TestCase):
    def setUp(self):
        import anndata as ad
        import numpy as np
        import pandas as pd

        out = tempfile.TemporaryDirectory()
        self.addCleanup(out.cleanup)
        self.path = Path(out.name) / "cells.h5ad"
        obs = pd.DataFrame(dict(donor=list("AAABBC"), group=list("xxyxyx")), index=list("abcdef"))
        self.data = ad.AnnData(X=np.zeros((6, 2)), obs=obs, var=pd.DataFrame(index=["MPO", "GATA1"]))
        self.raw = np.array([[0, 1], [np.nan, 0], [2, 0], [0, 3], [0, 1], [0, 1]])

    def test_within_unit_background_missing_gene_and_missing_control(self):
        from scipy.sparse import csc_matrix, csr_matrix

        self.data.obs.loc["b", "donor"] = "A "
        for matrix in (self.raw, csr_matrix(self.raw), csc_matrix(self.raw)):
            with self.subTest(layout=type(matrix).__name__):
                self.data.layers["counts"] = matrix
                self.data.write_h5ad(self.path)
                table = collect(self.path, "donor", "group", ["GATA1", "absent"], ["MPO"])
                rows = table.set_index(["unit", "cluster", "gene"])
                a = rows.loc["A", "x", "GATA1"]
                self.assertEqual((a.fraction_in, a.fraction_out), (0.5, 0))
                self.assertEqual(rows.loc[("B", "x", "GATA1"), "fraction_out"], 1)
                self.assertTrue(rows.loc["C", "x", "GATA1"].isna().fraction_out)
                self.assertTrue(rows.loc["A", "x", "absent"].isna().fraction_in)
                m = rows.loc["A", "x", "MPO"]
                self.assertEqual((m.role, m.cells_in, m.measured_in, m.fraction_in), ("competing", 2, 1, 0))

    def test_matched_cells_with_identical_marginal_fractions(self):
        import numpy as np
        from scipy.sparse import csc_matrix, csr_matrix

        # In both units each gene is detected in half of the jointly measured cells.
        self.data.obs["group"] = "x"
        counts = np.array([[1, 1], [0, 0], [np.nan, 1], [0, 1], [2, 0], [1, np.nan]])
        for matrix in (counts, csr_matrix(counts), csc_matrix(counts)):
            with self.subTest(layout=type(matrix).__name__):
                self.data.layers["counts"] = matrix
                self.data.write_h5ad(self.path)
                rows = collect(self.path, "donor", "group", pair=["GATA1", "MPO"]).set_index("unit")
                a, b = rows.loc["A"], rows.loc["B"]
                self.assertEqual((a.cells, a.measured_both, a.neither, a.both, a.fraction_both), (3, 2, 1, 1, 0.5))
                self.assertEqual((b.a_only, b.b_only, b.fraction_both), (1, 1, 0))
                self.assertTrue(np.isnan(rows.loc["C", "fraction_both"]))
        missing = collect(self.path, "donor", "group", pair=["GATA1", "absent"])
        self.assertTrue(missing.fraction_both.isna().all())
        self.assertEqual(missing.measured_both.sum(), 0)

    def test_repeated_donors_keep_visits_separate_for_pairs_and_background(self):
        self.data.obs["visit"] = ["pre", "post", "pre", "post", "post", "pre"]
        counts = self.raw.copy()
        counts[1] = [1, 1]
        self.data.layers["counts"] = counts
        self.data.write_h5ad(self.path)
        keys = ["donor", "visit"]
        pair = collect(self.path, keys, "group", pair=["MPO", "GATA1"])
        both = pair.set_index(keys + ["cluster"]).fraction_both
        self.assertEqual(both.loc["A", "pre", "x"], 0)
        self.assertEqual(both.loc["A", "post", "x"], 1)
        markers = collect(self.path, keys, "group", ["MPO", "GATA1"]).set_index(keys + ["cluster", "gene"])
        self.assertEqual(markers.loc[("A", "pre", "x", "MPO"), "cells_out"], 1)
        self.assertEqual(markers.loc[("A", "post", "x", "MPO"), "cells_out"], 0)

    def test_dot_values_include_zero_cells_and_off_panel_counts(self):
        import numpy as np
        from scipy.sparse import csc_matrix, csr_matrix

        raw = np.array([[0, 10], [1, 9], [2, 18], [0, 1], [0, 1], [0, 1]])
        for matrix in (raw, csr_matrix(raw), csc_matrix(raw)):
            self.data.layers["counts"] = matrix
            self.data.write_h5ad(self.path)
            rows = collect(self.path, "donor", "group", ["MPO", "absent"], dot_values=True)
            self.assertAlmostEqual(rows.iloc[0].mean_log1p_10k, np.log1p(1000)/2)
            self.assertTrue(np.isnan(rows.iloc[1].mean_log1p_10k))
            self.assertAlmostEqual(rows.iloc[2].mean_log1p_10k, np.log1p(1000))
        for bad in (np.nan, 0):
            matrix = raw.astype(float)
            matrix[0, 1] = bad
            self.data.layers["counts"] = matrix
            self.data.write_h5ad(self.path)
            with self.assertRaises(ValueError):
                collect(self.path, "donor", "group", ["MPO"], dot_values=True)

    def test_does_not_infer_counts_from_x_or_use_fractional_expression(self):
        self.data.write_h5ad(self.path)
        with self.assertRaisesRegex(ValueError, "counts"):
            collect(self.path, "donor", "group", ["GATA1"])
        self.raw[0, 1] = 0.2
        self.data.layers["counts"] = self.raw
        self.data.write_h5ad(self.path)
        with self.assertRaisesRegex(ValueError, "非负整数"):
            collect(self.path, "donor", "group", ["GATA1"])
