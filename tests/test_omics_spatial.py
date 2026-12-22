import importlib.util
import unittest
from io import StringIO

from scripts.omics_spatial import analyze


def cells(rows):
    table = "donor\tsection\tcell_id\tx_um\ty_um\tcell_type\tregion\n"
    return StringIO(table + "".join("\t".join(map(str, row)) + "\n" for row in rows))


RING = [("D", "A", i, x, y, t, t) for i, ((x, y), t) in enumerate(zip(
    [(0, 0), (8, 0), (12, 7), (8, 14), (0, 14), (-4, 7)], "HEHEHE"))]


@unittest.skipUnless(all(importlib.util.find_spec(m) for m in ("numpy", "pandas", "scipy")),
                     "requires numpy, pandas and scipy")
class SpatialPair(unittest.TestCase):
    def test_alternating_ring_and_fixed_regional_labels(self):
        ring = analyze(cells(RING), ["H", "E"], 10, 3999, seed=42).iloc[0]
        self.assertEqual((ring.n_cells, ring.n_edges, ring.observed, ring.status), (6, 6, 6, "ok"))
        # Exactly 2 of 20 assignments alternate. Mean crossing count is 6 * 3/5.
        self.assertAlmostEqual(ring.null_mean, 3.6, delta=0.1)
        self.assertAlmostEqual(ring.p_upper, 0.1, delta=0.02)
        fixed = analyze(cells(RING), ["H", "E"], 10, 99, within_region=True).iloc[0]
        self.assertEqual((fixed.observed, fixed.null_mean, fixed.status), (6, 6, "no_variation"))
        self.assertIsNone(fixed.p_upper)

    def test_donor_section_boundaries_and_plus_one(self):
        rows = [(d, s, i, 10 * i, 0, t, "") for d, s in [("01", "A"), ("01", "B"), ("02", "A")]
                for i, t in enumerate("HEH")]
        table = analyze(cells(rows), ["H", "E"], 10, 99)
        self.assertEqual(list(zip(table.donor, table.section)), [("01", "A"), ("01", "B"), ("02", "A")])
        for row in table.itertuples():
            self.assertEqual((row.n_edges, row.observed), (2, 2))
            # Three-node paths have either one or two cross edges.
            n_as_extreme = round((row.null_mean - 1) * 99)
            self.assertAlmostEqual(row.p_upper, (n_as_extreme + 1) / 100)

    def test_incomplete_and_uninformative_sections(self):
        rows = [("D", s, 1, 0, 0, "H", "a") for s in "ABCDEF"]
        rows.extend([("D", "A", 2, "", 0, "E", "a"), ("D", "B", 2, 5, 0, "H", "a"),
                     ("D", "C", 2, 12, 0, "E", "a"), ("D", "D", 1, 5, 0, "E", "a"),
                     ("D", "E", 2, 5, 0, "E", ""), ("D", "F", 2, 5, 0, "Unknown", "a")])
        table = analyze(cells(rows), ["H", "E"], 10, within_region=True)
        self.assertEqual(table.status.tolist(), ["missing_input", "missing_type", "no_edges",
                                                 "duplicate_cell_id", "missing_input", "missing_input"])
        self.assertTrue(table.p_upper.isna().all())

    def test_other_known_types_remain_in_the_graph_and_shuffle(self):
        rows = [("D", "A", i, i, 0, t, "") for i, t in enumerate("HTE")]
        row = analyze(cells(rows), ["H", "E"], 1, 99).iloc[0]
        self.assertEqual((row.n_edges, row.observed, row.p_upper), (2, 0, 1))
        self.assertGreater(row.null_mean, 0)
