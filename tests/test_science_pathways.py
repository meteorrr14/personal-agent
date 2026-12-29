"""Small known answers for independent list, graph, ranking and drawing steps."""
import csv
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@unittest.skipUnless(find_spec("networkx") and find_spec("pandas"), "needs the omics environment")
class Pathways(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def file(self, name, text):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_full_contrast_excludes_filtered_genes_but_retains_them_for_review(self):
        from scripts.science_lists import candidates
        data = self.file("input.csv", "id,log2FoldChange,padj\nA,2,.05\nB,-1,.01\nC,.2,.01\n"
                         "D,3,\nE,0,.9\nF,,.01\n")
        out = self.root/"selection"
        report = candidates(data, "id", "log2FoldChange", "padj", out, min_abs=1)
        self.assertEqual(report["eligible"], 4)
        for key, expected in [("up", "A"), ("down", "B"), ("eligible", "ABCE")]:
            self.assertEqual((out / f"{key}.txt").read_text().splitlines(), list(expected))
        self.assertEqual(len(rows(out/"features.tsv")), 6)
        data.write_text("gene,log_fc,adj_p_value\nA,1,0.1\nA,2,0.1\n")
        with self.assertRaisesRegex(ValueError, "唯一"):
            candidates(data, "gene", "log_fc", "adj_p_value", self.root/"dup")

    def test_exact_membership_distinguishes_triple_from_pair(self):
        from scripts.science_lists import overlap
        out = self.root/"lists"
        stats = overlap({"a": set("ABC"), "b": set("BCD"), "c": set("CE")}, out)
        self.assertEqual((stats["union"], stats["intersection"]), (5, 1))
        self.assertEqual(rows(out/"pairs.tsv")[0]["genes"], "B|C")
        patterns = {tuple(r[k] for k in ("in_a","in_b","in_c")): int(r["count"])
                    for r in rows(out/"patterns.tsv")}
        self.assertEqual(patterns[("1","1","0")], 1)
        self.assertEqual(patterns[("1","1","1")], 1)

    def test_string_mapping_resolves_reciprocals_not_ambiguous_or_missing_names(self):
        from scripts.science_network import ppi
        info = self.file("info", "#string_protein_id\tpreferred_name\n9606.1\tA\n9606.2\tB\n"
                         "9606.3\tC\n9606.4\tD\n9606.5\tD\n10090.6\tE\n")
        links = self.file("protein.physical.links.txt",
                          "protein1 protein2 combined_score\n9606.1 9606.2 700\n9606.2 9606.1 800\n"
                          "9606.1 9606.1 999\n9606.1 9606.3 699\n9606.1 9606.5 900\n")
        out = self.root/"net"
        stats = ppi(set("ABCDE"), info, links, 9606, out)
        self.assertEqual(stats["physical_edges"], 1)
        self.assertEqual(rows(out/"ppi.tsv")[0]["combined_score"], "800")
        nodes = {r["gene"]: r for r in rows(out/"nodes.tsv")}
        self.assertEqual(nodes["C"]["degree"], "0")
        self.assertEqual(nodes["D"]["status"], "ambiguous")
        self.assertEqual(nodes["E"]["degree"], "")

    def test_two_dense_cores_bridge_leaf_and_kappa_rejection(self):
        import networkx as nx
        from scripts.science_network import mcode, from_edges
        graph = nx.compose(nx.complete_graph("ABCD"), nx.complete_graph("EFG"))
        graph.add_edges_from([("D", "X"), ("X", "E"), ("B", "Y"), ("Y", "Y")])
        graph.add_node("unlinked")
        scores, clusters = mcode(graph)
        self.assertEqual([r["genes"] for r in clusters], [list("ABCD"), list("EFG")])
        self.assertEqual([r["score"] for r in clusters], [4, 3])
        self.assertEqual((scores["A"],scores["Y"],scores["unlinked"]), (3, 0, 0))
        self.assertEqual(len(mcode(graph, min_core=3)[1]), 1)
        self.assertEqual(mcode(nx.path_graph(6))[1], [])
        with self.assertRaisesRegex(ValueError, "相似度"):
            from_edges(self.file("edges.tsv","source\ttarget\tkappa\nT1\tT2\t0.6\n"))

    def test_mean_rank_ties_and_missing_values(self):
        from scripts.science_lists import rank_evidence
        a = self.file("one.tsv", "gene\tvalue\nA\t4\nB\t4\nC\t0\nD\t9\n")
        b = self.file("two.tsv", "gene\tp\nA\t.2\nB\t.1\nC\t.3\nD\t\n")
        source = ("one", a, "value", "high")
        out = self.root/"rank"
        rank_evidence([source, ("two", b, "p", "low")], out)
        t = rows(out/"ranking.tsv")
        self.assertEqual([r["gene"] for r in t], list("BACD"))
        self.assertEqual(float(t[0]["mean_rank"]), 1.25)
        self.assertEqual(t[-1]["priority"], "")
        self.assertEqual(t[-1]["value_one"], "9")
        with self.assertRaisesRegex(ValueError, "证据列"):
            rank_evidence([source, ("copy", a, "value", "high")], self.root/"bad")

    def test_full_table_and_features_agree_on_rankable_genes(self):
        from scripts.science_lists import candidates, rank_evidence
        data = self.file("results.csv", "gene_id,log2FoldChange,padj\n"
                         "01,2,.01\n1,3,.01\nX,20,\nY,1,.8\nZ,2,.9\n")
        other = self.file("other.csv", "gene,score\n 01 ,2\n1,4\nX,50\nY,0\nZ,N/A\n")
        selection = self.root/"selected"
        candidates(data, "gene_id", "log2FoldChange", "padj", selection)
        self.assertFalse((selection/"down.txt").exists())
        for path, field in [(data, "log2FoldChange"), (selection/"features.tsv", "effect")]:
            out = self.root/field
            sources = [("de", path, field, "high"), ("validation", other, "score", "high")]
            summary = rank_evidence(sources, out)
            tab = {r["gene"]: r for r in rows(out/"ranking.tsv")}
            self.assertEqual(summary["ranked"], 3)
            self.assertEqual([tab[g]["priority"] for g in ["1","01","Y","X","Z"]], ["1","2","3","",""])
            self.assertEqual(tab["X"]["status"], "ineligible")
            self.assertEqual(tab["X"]["value_de"], "20")
            self.assertEqual(tab["Z"]["status"], "missing")
        rank_evidence(sources, self.root/"up", genes={"1","01"})
        self.assertEqual([r["gene"] for r in rows(self.root/"up"/"ranking.tsv")], ["1","01"])

    def test_protein_csv_does_not_rank_filtered_effects_or_unmapped_ids(self):
        from scripts.science_lists import rank_evidence
        table = self.file("de.csv", "gene,log_fc,adj_p_value\nA,2,.1\nB,3,.4\nC,9,N/A\n")
        other = self.file("other.tsv", "gene\tscore\nC\t7\nA\t0\nB\t6\n")
        sources = [("protein", table, "log_fc", "high"), ("assay", other, "score", "high")]
        self.assertEqual(rank_evidence(sources, self.root/"r")["ranked"], 2)
        table.write_text("protein_group,log_fc,adj_p_value\nP1,2,.1\nP2,3,.4\n")
        with self.assertRaisesRegex(ValueError, "gene"):
            rank_evidence(sources, self.root/"bad")

    @unittest.skipUnless(find_spec("matplotlib") and find_spec("scipy"), "needs plotting libraries")
    def test_redraw_preserves_numeric_term_identifiers(self):
        from scripts.figure_pathways import read_themes, representative_matrix
        path = self.file("themes.tsv", "cluster\tterm\trepresentative\tBH_A\n"
                         "1\t01\t01\t0.002\n2\t1\t1\t0.02\n")
        values = representative_matrix(read_themes(path, 2))
        self.assertEqual(values.index.tolist(), ["01", "1"])
        self.assertEqual(values.loc["01", "A"], .002)

    @unittest.skipUnless(find_spec("matplotlib") and find_spec("scipy"), "needs plotting libraries")
    def test_redraw_only_keeps_labels_attached_to_each_adjusted_value(self):
        import pandas as pd
        import numpy as np
        from scripts.figure_pathways import heatmap
        q = pd.DataFrame([[.1, 1e-15], [1., .01], [.2, .9]],
                         index=["term A", "term B", "term C"], columns=["X", "Y"])
        fig = heatmap(q)
        ax = next(ax for ax in fig.axes if len(ax.get_yticklabels()) == 3 and ax.collections)
        x = [s.get_text() for s in ax.get_xticklabels()]
        y = [s.get_text() for s in ax.get_yticklabels()]
        np.testing.assert_allclose(ax.collections[0].get_array(), -np.log10(q.loc[y, x]))
        self.assertFalse(fig.texts or ax.texts or any(a.get_title() for a in fig.axes))
        fig.savefig(self.root / "heat.svg", bbox_inches="tight")
        self.assertNotIn("<image", (self.root / "heat.svg").read_text(encoding="utf-8"))
        self.assertEqual(len(heatmap(q.iloc[:1, :1]).axes), 4)
        with self.assertRaisesRegex(ValueError, "缺测"):
            heatmap(q.mask(q == .1))
