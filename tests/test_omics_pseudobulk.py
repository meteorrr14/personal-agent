import unittest
from importlib.util import find_spec

from scripts.omics_pseudobulk import aggregate_counts


@unittest.skipUnless(find_spec("anndata"), "Optional omics environment requires anndata")
class Pseudobulk(unittest.TestCase):
    def setUp(self):
        import anndata
        import numpy as np
        import pandas as pd

        self.by = ["sample_id", "cell_type"]
        obs = pd.DataFrame(
            {"sample_id": ["A_B", "A", "A_B", "A", "A_B"],
             "cell_type": ["C", "B_C", "C", "B_C", "D"],
             "condition": ["before", "after", "before", "after", "before"]},
            index=list("abcde"),
        )
        raw = np.array([[1, 2], [0, 4], [3, 2], [2, 3], [6, 0]], dtype="float32")
        self.adata = anndata.AnnData(X=np.zeros_like(raw), obs=obs,
                                    var=pd.DataFrame(index=["g1", "g2"]), layers={"counts": raw})

    def test_sparse_sum_and_alignment(self):
        from scipy import sparse

        self.adata.layers["counts"] = sparse.csr_matrix(self.adata.layers["counts"])
        counts, samples = aggregate_counts(self.adata, self.by, metadata=["condition"], min_cells=2)
        self.assertTrue(counts.columns.equals(samples.index))
        self.assertEqual(samples["sample_id"].tolist(), ["A_B", "A"])
        self.assertEqual(samples["condition"].tolist(), ["before", "after"])
        self.assertEqual(samples["n_cells"].tolist(), [2, 2])
        self.assertEqual(counts.to_numpy().tolist(), [[4, 2], [4, 7]])
        self.assertEqual(counts.index.tolist(), ["g1", "g2"])
        self.assertIsNone(self.adata.var_names.name)
        self.assertEqual(self.adata.layers["counts"].sum(), 23)

    def test_inconsistent_condition_requires_explicit_stratification(self):
        self.adata.obs.loc["c", "condition"] = "after"
        with self.assertRaisesRegex(ValueError, "condition"):
            aggregate_counts(self.adata, self.by, metadata=["condition"])
        counts, samples = aggregate_counts(self.adata, self.by + ["condition"])
        self.assertEqual(len(samples), 4)
        self.assertEqual(counts.sum(axis=1).tolist(), [12, 11])

    def test_trim_group_ids_before_cell_threshold_without_modifying_input(self):
        self.adata.obs.loc["c", "sample_id"] = " A_B "
        self.adata.obs["sample_id"] = self.adata.obs.sample_id.astype("category")
        counts, samples = aggregate_counts(self.adata, self.by, min_cells=2)
        self.assertEqual(samples.sample_id.tolist(), ["A_B", "A"])
        self.assertEqual(counts.to_numpy().tolist(), [[4, 2], [4, 7]])
        self.assertEqual(self.adata.obs.loc["c", "sample_id"], " A_B ")

    def test_no_silent_fallback_or_rounding(self):
        self.adata.X = self.adata.layers.pop("counts")
        with self.assertRaisesRegex(ValueError, "counts"):
            aggregate_counts(self.adata, self.by)
        counts, _ = aggregate_counts(self.adata, self.by, layer=None)
        self.assertEqual(counts.sum(axis=1).tolist(), [12, 11])
        self.adata.X[0, 0] = 0.5
        with self.assertRaisesRegex(ValueError, "原始计数"):
            aggregate_counts(self.adata, self.by, layer=None)

    def test_repeated_barcode_needs_a_unique_cell_key(self):
        self.adata.obs_names = list("aabcd")
        with self.assertRaisesRegex(ValueError, "细胞标识"):
            aggregate_counts(self.adata, self.by)

    def test_invalid_group_labels(self):
        self.adata.obs.loc["a", "cell_type"] = None
        with self.assertRaisesRegex(ValueError, "cell_type"):
            aggregate_counts(self.adata, self.by)
