from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.omics_de import count_test, load_contrast, protein_test


@unittest.skipUnless(find_spec("pandas"), "requires pandas")
class GroupComparison(unittest.TestCase):
    def setUp(self):
        import pandas as pd

        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.matrix = Path(directory.name) / "counts.csv"
        self.samples = Path(directory.name) / "samples.csv"
        donors = [f"{i:03}" for i in range(8)]
        self.meta = pd.DataFrame(
            {"donor": donors * 2, "condition": (["A"] * 4 + ["B"] * 4) * 2,
             "cell_type": ["pDC"] * 8 + ["NK"] * 8},
            index=pd.Index([f"pb{i}" for i in range(16)], name="pseudobulk_id"))
        self.meta.to_csv(self.samples)
        self.x = pd.DataFrame([range(16)], index=["0012"], columns=self.meta.index)
        self.x.to_csv(self.matrix)

    def test_protein_coverage_pairs_by_donor_not_column_position(self):
        import pandas as pd
        from scripts.omics_de import protein_coverage
        meta = pd.DataFrame({"donor": ["1", "2", "2", "1"], "condition": list("AABB")})
        x = pd.DataFrame([[0., None, 2., None], [0., None, None, 3.]])
        samples, coverage = protein_coverage(x, meta, "A", "B", paired=True)
        self.assertEqual(coverage.complete_pairs.tolist(), [0, 1])
        self.assertEqual(coverage.reference_observed.tolist(), [1, 1])
        self.assertEqual(samples.missing_fraction.tolist(), [0, 1, .5, .5])

    def select(self, paired=False):
        return load_contrast(self.matrix, self.samples, "A", "B", "pDC", paired)

    def paired_input(self):
        self.meta.iloc[4:8, 0] = ["002", "000", "003", "001"]
        self.meta.index = self.meta.index.str.replace("pb", "").str.zfill(4)
        self.x.columns = self.meta.index
        self.x.to_csv(self.matrix)
        self.meta.to_csv(self.samples)
        return self.select(paired=True)

    def test_pairing_requires_complete_unique_pairs_within_type(self):
        x, meta = self.paired_input()
        self.assertEqual(x.columns[0], "0000")
        self.assertEqual(meta.donor.tolist(), ["000", "001", "002", "003", "002", "000", "003", "001"])
        with self.assertRaisesRegex(ValueError, "重复"):
            self.select()
        for value in ["005", "000"]:  # missing partner, repeated condition
            self.meta.loc["0004", "donor"] = value
            self.meta.to_csv(self.samples)
            with self.assertRaisesRegex(ValueError, "配对"):
                self.select(paired=True)

    def test_explicit_columns_preserve_donor_ids_and_reject_incomplete_pairs(self):
        self.paired_input()
        custom = self.meta.rename(columns={"donor": "patient", "condition": "treatment",
                                           "cell_type": "cellclass"})
        custom.to_csv(self.samples)
        options = dict(donor_col="patient", condition_col="treatment", cell_type_col="cellclass")
        args = self.matrix, self.samples, "A", "B", "pDC", True
        x, meta = load_contrast(*args, **options)
        self.assertEqual(meta.donor.iloc[0], "000")
        self.assertEqual(list(x.columns), list(self.meta.index[:8]))
        self.assertEqual(set(meta.cell_type), {"pDC"})
        custom.loc["0004", "patient"] = "005"
        custom.to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "配对"):
            load_contrast(*args, **options)
        custom["donor"] = self.meta.donor
        custom.to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "同时存在"):
            load_contrast(*args, **options)

    def test_two_missing_donor_ids_are_not_a_pair(self):
        self.paired_input()
        self.meta.loc[self.meta.donor == "002", "donor"] = "NA"
        self.meta.to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "donor"):
            self.select(paired=True)

    def test_donor_whitespace_does_not_create_a_replicate_or_split_a_pair(self):
        self.meta.loc["pb1", "donor"] = " 000 "
        self.meta.to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "重复"):
            self.select()
        self.meta.loc["pb1", "donor"] = "0"
        self.meta.to_csv(self.samples)
        self.assertEqual(self.select()[1].donor.tolist()[:2], ["000", "0"])
        self.meta.loc["pb1", "donor"] = "001"
        self.paired_input()
        self.meta.loc["0004", "donor"] = "002 "
        self.meta.to_csv(self.samples)
        self.x = self.x.astype(object)
        self.x.loc["0012", "0004"] = "N/A"
        self.x.to_csv(self.matrix)
        x, meta = self.select(paired=True)
        self.assertEqual(meta.donor.nunique(), 4)
        self.assertTrue(x.isna().loc["0012", "0004"])

    def test_select_one_type_and_reject_repeated_donors(self):
        x, meta = self.select()
        self.assertEqual(list(x.loc["0012"]), list(range(8)))
        self.assertEqual(list(x.columns), list(meta.index))
        self.assertEqual(meta.donor.iloc[0], "000")
        with self.assertRaisesRegex(ValueError, "cell-type"):
            load_contrast(self.matrix, self.samples, "A", "B")
        self.meta.loc["pb7", "donor"] = "000"
        self.meta.to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "重复"):
            self.select()

    def test_misaligned_samples_are_not_silently_relabelled(self):
        self.meta.iloc[::-1].to_csv(self.samples)
        with self.assertRaisesRegex(ValueError, "顺序"):
            self.select()

    @unittest.skipUnless(find_spec("pydeseq2"), "requires pydeseq2")
    def test_raw_counts_use_requested_direction(self):
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(43)
        _, meta = self.select()
        means = rng.uniform(20, 150, size=(300, 1)) * np.ones((1, 8))
        means[:5, 4:] *= 8
        means[5:10, :4] *= 8
        x = pd.DataFrame(rng.negative_binomial(15, 15 / (15 + means)),
                         columns=meta.index, index=[f"gene{i}" for i in range(len(means))])
        x.iloc[-1] = 0
        tab = count_test(x, meta, "A", "B")
        self.assertTrue(tab.index.equals(x.index[:-1]))
        self.assertTrue((tab.log2FoldChange.iloc[:5] > 0).all())
        self.assertTrue((tab.log2FoldChange.iloc[5:10] < 0).all())
        self.assertTrue((meta.size_factor > 0).all())
        self.assertTrue((meta.design_df_residual == 6).all())
        with self.assertRaisesRegex(ValueError, "原始"):
            count_test(x + 0.5, meta, "A", "B")
        _, paired = self.paired_input()
        x.columns = paired.index
        tab = count_test(x, paired, "A", "B", paired=True)
        self.assertTrue((paired.design_df_residual == 3).all())
        self.assertTrue((tab.log2FoldChange.iloc[:5] > 0).all())
        self.assertTrue((tab.log2FoldChange.iloc[5:10] < 0).all())

    @unittest.skipUnless(find_spec("pylimma"), "requires pylimma")
    def test_log_intensity_difference_is_not_a_count_ratio(self):
        import numpy as np
        import pandas as pd

        _, meta = self.select()
        x = pd.DataFrame(np.random.default_rng(5).normal(20, 1, (70, 8)),
                         columns=meta.index, index=[f"P{i}" for i in range(70)])
        x.iloc[:8, 4:] += 2
        tab = protein_test(x, meta, "B")
        self.assertTrue(tab.index.equals(x.index))
        np.testing.assert_allclose(tab.log_fc, x.iloc[:, 4:].mean(axis=1) - x.iloc[:, :4].mean(axis=1))
        _, paired = self.paired_input()
        x.columns = paired.index
        contrast = protein_test(x, paired, "B", paired=True)
        within = x.iloc[:, [5, 7, 4, 6]].to_numpy() - x.iloc[:, :4].to_numpy()
        np.testing.assert_allclose(contrast.log_fc, within.mean(axis=1))
        np.testing.assert_allclose(contrast.residual_sd, within.std(axis=1, ddof=1) / np.sqrt(2))
        self.assertTrue((paired.design_df_residual == 3).all())
        x.iloc[0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "缺失"):
            protein_test(x, meta, "B")
