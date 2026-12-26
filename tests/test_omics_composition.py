import unittest
from io import StringIO
from xml.etree import ElementTree

from scripts.omics_composition import plot, summarize


def counts(body):
    data = StringIO("cell_id\tdonor\tvisit\tlabel\n" + body)
    return summarize(data, ["donor", "visit"], "label", "A")


class Composition(unittest.TestCase):
    def test_observed_units_keep_zeros_and_unassigned_cells(self):
        rows = counts("1\tD1\tV1\tA\n2\tD1\tV1\tUnknown\n3\tD1\tV2\tB\n4\tD2\tV2\tA\n")
        actual = {(r["donor"], r["visit"]): (r["n_target"], r["n_parent"], r["fraction"]) for r in rows}
        self.assertEqual(actual, {("D1", "V1"): (1, 2, 0.5), ("D1", "V2"): (0, 1, 0.0),
                                  ("D2", "V2"): (1, 1, 1.0)})

    def test_ambiguous_inputs_do_not_create_false_zeroes(self):
        with self.assertRaisesRegex(ValueError, "细胞键重复"):
            counts("1\tD1\tV1\tA\n1\tD2\tV1\tA\n")
        with self.assertRaisesRegex(ValueError, "缺少"):
            counts("1\tD1\tV1\tA\n2\tD1\tV1\t\n")
        with self.assertRaisesRegex(ValueError, "未见目标"):
            counts("1\tD1\tV1\tB\n")

    def test_svg_shows_correct_denominators(self):
        rows = counts("1\tA&B\t1\tA\n2\tA&B\t1\tB\n3\tC\t1\tB\n")
        image = StringIO()
        plot(rows, ["donor", "visit"], image)
        svg = ElementTree.fromstring(image.getvalue())
        labels = [node.text for node in svg.findall("{*}text")]
        self.assertIn("A&B / 1", labels)
        self.assertIn("50.00%  (1 / 2)", labels)
        self.assertIn("0.00%  (0 / 1)", labels)

    def test_rare_type_is_not_labeled_absent(self):
        image = StringIO()
        plot([dict(donor="D", target="A", n_target=1, n_parent=50000, fraction=1/50000)],
             ["donor"], image)
        self.assertIn("<0.01%  (1 / 50000)", list(ElementTree.fromstring(image.getvalue()).itertext()))
