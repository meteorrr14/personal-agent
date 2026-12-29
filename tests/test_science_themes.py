"""Offline regression cases for the list comparison entry point."""
import csv
import io
import json
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import science, science_enrichment


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class EnrichmentLists(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.out = self.root / "result"
        self.gmt = self.root / "sets.gmt"
        self.gmt.write_text(
            "P\tref-P\tA\tB\tC\tD\tE\nQ\tna\tA\tB\tC\tD\tG\n"
            "Other\tna\tI\tJ\tK\tL\tM\tN\tO\tP\tQ\tR\n"
            "Zero\tna\tS\tT\nOutside\tna\tUNTESTED\n", encoding="utf-8")
        self.bg = set("ABCDEFGHIJKLMNOPQRSTXZ") | {f"n{i}" for i in range(178)}
        self.groups = {"left": set("ABCDEXIJKLM"), "right": set("ABCDGZNOPQR")}
        for name, genes in {**self.groups, "eligible": self.bg}.items():
            (self.root / f"{name}.txt").write_text("\n".join(sorted(genes)), encoding="utf-8")
        self.args = ["science.py", "enrich", "--background", str(self.root / "eligible.txt"),
                     "--gmt", str(self.gmt), "--species", "human", "--hits",
                     str(self.root / "left.txt"), "--hits", str(self.root / "right.txt")]

    def test_repeating_hits_never_silently_uses_only_last_list(self):
        with patch("sys.argv", self.args), self.assertRaisesRegex(SystemExit, "--out"):
            science.main()
        with patch("sys.argv", self.args + ["--out", str(self.out), "--hits", self.args[-1]]), \
                self.assertRaisesRegex(SystemExit, "组名"):
            science.main()

    def test_single_json_keeps_all_tests_for_a_larger_redraw(self):
        from scripts.figure_diagnostics import ora_bars
        args = self.args[:-2] + ["--limit", "1"]
        saved = self.root/"all.json"
        with patch("sys.argv", args+["--json", str(saved)]), patch("sys.stdout", new_callable=io.StringIO) as stream:
            science.main()
            preview = json.loads(stream.getvalue())
        full = json.loads(saved.read_text(encoding="utf-8"))
        self.assertEqual(len(preview["terms"]), 1)
        self.assertEqual(len(full["terms"]), full["tests"])
        self.assertEqual(full["terms"][0], preview["terms"][0])
        self.assertEqual(sum(r["hits"] == 0 for r in full["terms"]), 1)
        with patch("sys.argv", args), patch("sys.stdout", new_callable=io.StringIO) as stream:
            science.main()
            self.assertEqual(json.loads(stream.getvalue())["terms"], full["terms"])
        path = self.root/"redraw.svg"
        ora_bars(full, path, limit=3)
        svg = path.read_text(encoding="utf-8")
        self.assertIn(">Other<", svg)
        self.assertNotIn(">Zero<", svg)

    @unittest.skipUnless(find_spec("scipy") and find_spec("pandas"), "needs the omics environment")
    def test_compare_candidate_outputs_without_renaming_and_check_the_actual_background(self):
        from scripts.science_lists import candidates
        names = ("CD8", "NK")
        for name in names:
            path = self.root/(name+".csv")
            path.write_text("gene,log2FoldChange,padj\nA,3,.01\nB,2,.02\nC,1,.01\nD,0,.8\nE,0,.9\nF,0,.9\n")
            candidates(path, "gene", "log2FoldChange", "padj", self.root/name)
        left, right = [str(self.root/name/"up.txt") for name in names]
        cmd = ["science.py", "enrich", "--species", "human", "--gmt", str(self.gmt), "--hits"]
        def run(args):
            with patch("sys.argv", args), patch("sys.stdout", new_callable=io.StringIO) as stream:
                science.main()
                return json.loads(stream.getvalue())
        report = run(cmd+[left, right, "--out", str(self.out)])
        self.assertEqual(set(report["lists"]), {"CD8_up","NK_up"})
        self.assertEqual(report["background"], 6)
        run(["science.py","overlap","--hits","T="+left,"N="+right,"--out",str(self.root/"overlap")])
        self.assertEqual(table(self.root/"overlap"/"pairs.tsv")[0]["source"], "T")
        with self.assertRaisesRegex(SystemExit, "背景"):
            run(cmd+[left, "--background", str(self.root/"eligible.txt")])
        # Same size and all hits present, but a different set of eligible genes.
        (self.root/"NK"/"eligible.txt").write_text("A\nB\nC\nD\nE\nG\n")
        bad = self.root/"bad"
        with self.assertRaisesRegex(SystemExit, "背景"):
            run(cmd+["T="+left,"N="+right,"--out",str(bad)])
        self.assertFalse(bad.exists())
        with self.assertRaisesRegex(SystemExit, "背景"):
            run(cmd+[str(self.root/"left.txt")])

    @unittest.skipUnless(find_spec("scipy"), "needs the omics environment")
    def test_theme_representative_does_not_borrow_significance_from_other_member(self):
        args = self.args + ["--out", str(self.out), "--limit", "1", "--min-hits", "5"]
        with patch("sys.argv", args), patch("sys.stdout", new_callable=io.StringIO) as stream:
            science.main()
            report = json.loads(stream.getvalue())
        self.assertEqual((report["themes"], report["selected_terms"], len(report["representatives"])), (2, 3, 1))
        terms = table(self.out / "terms.tsv")
        self.assertEqual(len(terms), 8)
        self.assertEqual(sum(r["hits"] == "0" for r in terms), 2)
        members = {r["term"]: r for r in table(self.out / "themes.tsv")}
        self.assertEqual(members["P"]["gmt_description"], "ref-P")
        self.assertEqual(members["Other"]["n_passing"], "2")
        self.assertEqual(members["P"]["passing_lists"], "left")
        self.assertEqual(members["Q"]["passing_lists"], "right")
        self.assertEqual(members["Q"]["representative"], "P")
        self.assertEqual(members["Other"]["n_shared"], "0")
        self.assertEqual(members["P"]["n_shared"], "")
        self.assertEqual(len(table(self.out / "edges.tsv")), 1)
        self.assertNotIn("Zero", members)
        for name, hits in self.groups.items():
            single = science_enrichment.enrich(hits, self.bg, self.gmt, "human", 10)
            all_tests = {r["term"]: float(r["p_bh"]) for r in terms if r["list"] == name}
            self.assertEqual({r["term"]: r["p_bh"] for r in single["terms"]}, all_tests)
            for row in single["terms"]:
                if row["term"] in members:
                    self.assertEqual(row["p_bh"], float(members[row["term"]]["BH_" + name]))
        self.assertFalse(list(self.out.glob("representatives.*")))

    @unittest.skipUnless(find_spec("scipy"), "needs the omics environment")
    def test_no_selected_terms_and_mismatched_background(self):
        from scripts.science_themes import compare
        bad = {"right": {"A", "UNTESTED"}}
        with self.assertRaisesRegex(ValueError, "right.*背景"):
            compare(bad, self.bg, self.gmt, "human", self.out)
        report = compare(self.groups, self.bg, self.gmt, "human", self.out, min_hits=6)
        self.assertEqual(report["themes"], 0)
        self.assertEqual(len(table(self.out / "terms.tsv")), 8)
        self.assertEqual(table(self.out / "themes.tsv"), [])
        self.assertFalse((self.out / "representatives.png").exists())

    @unittest.skipUnless(find_spec("scipy"), "needs the omics environment")
    def test_identical_full_profiles_are_grouped_without_claiming_defined_kappa(self):
        from scripts.science_themes import cluster_terms
        fg = set("ABC")
        reps, edges = cluster_terms(["one", "two"], {"one": fg, "two": fg | {"D"}}, fg, .3)
        self.assertEqual(reps, {"one": "one", "two": "one"})
        self.assertEqual(edges, [])
