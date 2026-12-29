import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from scripts.omics_qc import measure, prepare, summarize
from scripts.figure_diagnostics import qc as plot


@unittest.skipUnless(importlib.util.find_spec("anndata"), "requires anndata")
class CaptureQC(unittest.TestCase):
    def setUp(self):
        import pandas as pd
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dest = Path(tmp.name)
        self.rows = pd.DataFrame(dict(library=["A&B"]*3+["C"]*2, cell_id=list("abcab"),
                                      n_counts=[2, 3, 6, 1, 5], n_genes=[1, 1, 2, 1, 2],
                                      pct_mt=[0, 10, None, None, None],
                                      retain=["1", "0", "NA", "1", "1"],
                                      outlier=[True, True, True, False, False],
                                      tested_pass=[1, 1, 1, None, None]))

    def test_untested_is_not_zero_and_flag_is_not_exclusion(self):
        table = summarize(prepare(self.rows, "library", "retain", "outlier", "tested_pass"))
        a, c = table.itertuples(index=False)
        self.assertEqual((a.kept, a.excluded, a.undecided, a.flagged_kept), (1, 1, 1, 1))
        self.assertEqual((a.droplet_failed, a.droplet_assessed, c.droplet_assessed), (0, 3, 0))
        self.assertTrue(table.droplet_failed.isna().iloc[1])
        self.assertEqual((a.mt_measured, c.mt_measured), (2, 0))
        self.assertTrue(table.pct_mt_median.isna().iloc[1])
        path = self.dest/"qc.svg"
        plot(table, path)
        labels = list(ElementTree.parse(path).getroot().itertext())
        self.assertIn("0/3", labels)
        self.assertIn("—", labels)
        self.assertIn("A&B", labels)

    def test_count_layer_and_missing_mitochondrial_symbols(self):
        import anndata as ad
        import numpy as np
        import pandas as pd
        from scipy.sparse import csr_matrix
        raw = np.array([[1, 3], [0, 0], [2, 0]], dtype=float)
        path = self.dest/"x.h5ad"
        for matrix in (raw, csr_matrix(raw)):
            a = ad.AnnData(X=raw/2, layers={"counts": matrix},
                           var=pd.DataFrame({"symbol": ["mt-A", "B"]}, index=["id1", "id2"]))
            a.write_h5ad(path)
            self.assertTrue(measure(path, "counts").pct_mt.isna().all())
            table = measure(path, "counts", "symbol")
            np.testing.assert_allclose(table.pct_mt, [25, np.nan, 100])
            self.assertEqual(table.n_genes.tolist(), [2, 0, 1])
        with self.assertRaisesRegex(ValueError, "未找到"):
            measure(path, "unknown")
        with self.assertRaisesRegex(ValueError, "非负整数"):
            measure(path)

    def test_unknown_status_and_duplicate_keys_need_resolution(self):
        with self.assertRaisesRegex(ValueError, "布尔值"):
            prepare(self.rows.assign(retain="unclear"), "library", keep="retain")
        with self.assertRaisesRegex(ValueError, "唯一"):
            prepare(self.rows.assign(library="same"), "library")
