"""Test cell alignment and count preservation, not agreement with another algorithm."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("scanpy") and find_spec("igraph"), "requires Scanpy and igraph")
class ClusterTest(unittest.TestCase):
    def setUp(self):
        import anndata as ad
        import numpy as np
        from scipy.sparse import csr_matrix

        rng = np.random.default_rng(7)
        raw = rng.poisson(2, (80, 160))
        self.a = ad.AnnData(X=csr_matrix(np.log1p(raw)), layers={"counts": csr_matrix(raw)})
        self.a.obs["batch"] = ["one", "two"] * 40
        self.a.obsm["X_pca"] = np.zeros((80, 3))

    def test_one_graph_several_partitions(self):
        from scripts.omics_cluster import cluster_cells

        a = self.a
        b = cluster_cells(a, n_features=80, n_pcs=8, k=8, resolutions=[0.4, 1],
                          umap=False, batch_key="batch")
        self.assertTrue(b.obs_names.equals(a.obs_names))
        self.assertTrue(b.var_names.equals(a.var_names))
        self.assertEqual((b.layers["counts"] != a.layers["counts"]).nnz, 0)
        self.assertEqual(b.obsm["X_pca"].shape, (80, 8))
        self.assertEqual(b.obsp["connectivities"].shape, (80, 80))
        self.assertIn("highly_variable_nbatches", b.var)
        self.assertFalse(b.obs[["cluster_0.4", "cluster_1"]].isna().any().any())
        self.assertNotIn("cluster_1", a.obs)
        self.assertEqual(a.obsm["X_pca"].shape, (80, 3))
        self.assertNotIn("X_umap", b.obsm)

    def test_no_implicit_reuse_of_normalized_or_empty_cells(self):
        from scripts.omics_cluster import cluster_cells

        with self.assertRaisesRegex(ValueError, "integer"):
            cluster_cells(self.a, layer=None)
        x = self.a.layers["counts"]
        x.data[:x.indptr[1]] = 0
        with self.assertRaisesRegex(ValueError, "Zero-count"):
            cluster_cells(self.a)
