import importlib.util
import unittest
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

from scripts.omics_spatial import analyze
from scripts.figure_diagnostics import spatial as plot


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
        self.assertEqual((ring.type_a, ring.type_b, ring.radius_um, ring["mode"], ring.seed),
                         ("H", "E", 10, "section", 42))
        self.assertEqual((ring.n_draws, ring.p_upper), (3999, (1 + ring.n_ge) / 4000))
        fixed = analyze(cells(RING), ["H", "E"], 10, 99, within_region=True).iloc[0]
        self.assertEqual((fixed.observed, fixed.null_mean, fixed.status), (6, 6, "no_variation"))
        self.assertEqual((fixed["mode"], fixed.n_draws), ("within_region", 0))
        self.assertIsNone(fixed.p_upper)

    def test_singleton_block_keeps_label_at_region_boundary(self):
        # H,T are exchangeable, E is fixed. Only the T-E boundary can become H-E.
        rows = [("01", "A", i, i, 0, t, "inner" if i < 2 else "outer")
                for i, t in enumerate("HTE")]
        row = analyze(cells(rows), ["H", "E"], 1, 999, within_region=True).iloc[0]
        self.assertEqual((row.n_edges, row.observed, row.n_draws, row.p_upper), (2, 0, 999, 1))
        self.assertAlmostEqual(row.null_mean, 0.5, delta=0.06)
        parts = analyze(cells(rows), ["H", "E"], 1, 999, by_region=True)
        self.assertEqual(parts.status.tolist(), ["missing_type", "missing_type"])
        self.assertEqual(parts.n_edges.tolist(), [1, 0])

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

    def test_separate_regions_drop_boundary_edges_but_keep_section_identity(self):
        # The alternating ring has six cross-region edges, but no within-region edges.
        table = analyze(cells(RING), ["H", "E"], 10, 99, by_region=True)
        self.assertEqual(table.region.tolist(), ["H", "E"])
        self.assertEqual(table.n_edges.tolist(), [0, 0])
        self.assertTrue(table.p_upper.isna().all())
        overlap = RING + [("D", "A", 0, 10, 11, "E", "E")]
        table = analyze(cells(overlap), ["H", "E"], 10, 99, by_region=True)
        self.assertEqual(table.status.tolist(), ["duplicate_cell_id", "duplicate_cell_id"])

    def test_svg_keeps_measured_zero_and_skips_untestable_rows(self):
        rows = [("D&1", "A", i, i, 0, t, "zone 1") for i, t in enumerate("HTE")]
        rows += [("D&1", "A", i + 3, i, 0, t, "zone 2") for i, t in enumerate("HE")]
        table = analyze(cells(rows), ["H", "E"], 1, 99, by_region=True)
        self.assertEqual(table.status.tolist(), ["ok", "no_variation"])
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "diagnostic.svg"
            plot(table, path)
            svg = ET.parse(path).getroot()
            self.assertEqual(len(svg.findall("{*}circle")), 1)
            labels = [t.text for t in svg.findall("{*}text")]
            self.assertIn("D&1 / A / zone 1", labels)
            self.assertIn("未估计 · 置换无变化", labels)
            self.assertEqual(labels.count("0"), 2)  # axis and observed edge count

    def test_row_standardized_moran_excludes_isolates_before_centering(self):
        import pandas as pd
        from scripts.omics_spatial import moran_section
        d = pd.DataFrame(dict(donor="d", section="s", cell_id=list("abcde"),
                              x=[0,1,2,3,10], y=0, value=[-1,-1,1,1,99]))
        z = moran_section(d, 1, permutations=39)
        self.assertEqual((z["n"],z["isolated"],z["edges"],z["components"]), (4,1,3,1))
        self.assertAlmostEqual(z["moran_i"], .5)
        with self.assertRaises(ValueError):
            moran_section(d.assign(value=1), 1)
        with self.assertRaises(ValueError):
            moran_section(d.assign(section=list("sssst")), 1)
