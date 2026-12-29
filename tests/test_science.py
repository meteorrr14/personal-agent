import io
import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

from scripts.figure_diagnostics import ora_bars
from scripts import science, science_evidence, science_enrichment, science_papers


class Evidence(unittest.TestCase):
    def test_mouse_skips_human_data_and_keeps_inferred_pathways(self):
        mouse = dict(symbol="Gata1", taxon=10090, species="mouse", uniprot="P17679")
        rows = [dict(stId="R-MMU-11", speciesName="Mus musculus", displayName="mouse", isInferred=True),
                dict(stId="R-HSA-11", speciesName="Homo sapiens", displayName="human", isInferred=False)]
        with patch("scripts.science_gene.resolve", return_value=mouse), patch("scripts.science_evidence.get", return_value=rows):
            out = science.gene_evidence("Gata1", "mouse", "reactome,hpa,gtex,opentargets")
        self.assertEqual(set(out["skipped"]), {"hpa", "gtex", "opentargets"})
        paths = out["evidence"]["reactome"]["pathways"]
        self.assertEqual([x["id"] for x in paths], ["R-MMU-11"])
        self.assertTrue(paths[0]["inferred"])

    def test_failure_is_not_a_negative_result(self):
        with patch("scripts.science_gene.resolve", return_value=dict(uniprot=None)), \
             patch("scripts.science_gene.orthologs", return_value=[]), \
             patch.dict(science.PROVIDERS, {"hpa": Mock(side_effect=RuntimeError("offline"))}):
            out = science.gene_evidence("GATA1", "human", "quickgo,hpa,orthologs")
        self.assertEqual(out["evidence"], {"orthologs": []})
        self.assertIn("quickgo", out["skipped"])
        self.assertEqual(out["errors"], {"hpa": "offline"})

    def test_go_retains_qualifier_and_evidence(self):
        row = dict(geneProductId="UniProtKB:P15976", taxonId=9606, qualifier="NOT|enables", goEvidence="IDA")
        with patch("scripts.science_evidence.get", return_value={"numberOfHits": 1, "results": [row]}):
            result = science_evidence.quickgo(dict(uniprot="P15976", taxon=9606), 1)
        self.assertEqual(result["annotations"][0]["qualifier"], "NOT|enables")
        self.assertEqual(result["annotations"][0]["goEvidence"], "IDA")


class LocalMatches(unittest.TestCase):
    def run_gene(self, *options):
        argv = ["science.py", "gene", "--species", "human", *options]
        with patch.object(sys, "argv", argv), patch("sys.stdout", new_callable=io.StringIO) as output:
            science.main()
        return output.getvalue()

    def test_gene_lookup_is_opt_in_and_keeps_hits_on_library_failure(self):
        doi = "10.1000/j"
        def search(*args):
            return {"papers": [{"doi": doi, "sources": {"pubmed": "url"}}], "errors": {"europepmc": "busy"}}

        options = ("GATA1", "--sources", "ids,papers")
        with patch("scripts.science_gene.resolve", return_value={"symbol": "GATA1"}) as resolve, \
             patch("scripts.science_papers.search_papers", side_effect=search), \
             patch("scripts.zotero_lookup.read_library", return_value=({1: {"key": "TEST", "DOI": doi}}, {})) as read:
            with self.assertRaisesRegex(SystemExit, "papers"):
                self.run_gene("GATA1", "--zotero")
            resolve.assert_not_called()
            default = json.loads(self.run_gene(*options))
            read.assert_not_called()
            hit = json.loads(self.run_gene(*options, "--zotero"))["evidence"]["papers"]["papers"][0]
            self.assertEqual(hit["zotero_candidates"], {"zotero://select/library/items/TEST": ["doi"]})
            read.side_effect = OSError("offline")
            failed = json.loads(self.run_gene(*options, "--zotero"))
        self.assertEqual(failed["evidence"], default["evidence"])
        self.assertIn("offline", failed["errors"]["zotero"])
        self.assertNotIn("zotero_candidates", failed["evidence"]["papers"]["papers"][0])

    def test_batch_checks_shared_preprint_once_without_merging_gene_results(self):
        doi = "10.1101/2024.01.01.123456"
        hits = [{"papers": [{"doi": doi, "venue": "bioRxiv", "sources": {source: "url"}}],
                 "errors": {"other": "busy"}} for source in ("pubmed", "europepmc")]
        history = {"versions": [], "publication_candidates": [{"doi": "10.1000/j"}], "errors": {}}
        genes = [{"symbol": "A"}, ValueError("missing"), {"symbol": "B"}]
        with patch("scripts.science.read_symbols", return_value=["A", "BAD", "B"]), \
             patch("scripts.science_gene.resolve", side_effect=genes), \
             patch("scripts.science_papers.search_papers", side_effect=hits) as search, \
             patch("scripts.science_papers.preprint_history", return_value=history) as versions, \
             patch("scripts.zotero_lookup.read_library", return_value=({1: {"key": "TEST", "DOI": "10.1000/j"}}, {})) as read:
            output = self.run_gene("--file", "genes.txt", "--sources", "papers", "--zotero")
        read.assert_called_once()
        versions.assert_called_once_with(doi, "biorxiv")
        self.assertEqual(search.call_count, 2)
        rows = [json.loads(line) for line in output.splitlines()]
        self.assertEqual([row["input"] for row in rows], ["A", "BAD", "B"])
        self.assertEqual(rows[1]["errors"], {"gene": "missing"})
        for row, source in zip(rows[::2], ("pubmed", "europepmc")):
            evidence = row["evidence"]["papers"]
            self.assertEqual(evidence["errors"], {"other": "busy"})
            hit, = evidence["papers"]
            self.assertEqual(hit["sources"], {source: "url"})
            self.assertEqual(hit["zotero_candidates"], {"zotero://select/library/items/TEST": ["publication_doi"]})

    def test_title_change_and_arxiv_journal_doi_find_same_record_without_merging(self):
        local = {"key": "TEST", "DOI": "10.1000/j", "title": "Original title"}
        rows = [{"doi": "10.1101/2024.01.01.123456", "title": "Later title", "sources": {"biorxiv": "url"}},
                {"arxiv": "2601.00001", "sources": {"arxiv": "url"}, "journal_doi": "10.1000/j"}]
        history = {"versions": [{"version": 1, "title": "Original title"}],
                   "publication_candidates": [], "errors": {}}
        with patch("scripts.zotero_lookup.read_library", return_value=({1: local}, {})), \
             patch("scripts.science_papers.preprint_history", return_value=history):
            science_papers.check_zotero({"papers": rows})
        self.assertEqual(len(rows), 2)
        matches = [x["zotero_candidates"]["zotero://select/library/items/TEST"] for x in rows]
        self.assertEqual(matches, [["title_v1"], ["publication_doi"]])

    def test_lookup_input_doi_even_without_versions(self):
        doi = "10.1101/2024.01.01.123456"
        result = dict(doi=doi, versions=[], publication_candidates=[], errors={"details": "offline"})
        with patch("scripts.zotero_lookup.read_library", return_value=({1: {"key": "TEST", "DOI": doi}}, {})):
            science_papers.check_zotero(result)
        self.assertEqual(result["zotero_candidates"]["zotero://select/library/items/TEST"], ["doi"])


class Enrichment(unittest.TestCase):
    def test_plot_compares_to_eligible_background_and_handles_no_hits(self):
        from xml.etree import ElementTree
        with TemporaryDirectory() as root:
            gmt = Path(root) / "a.gmt"
            gmt.write_text("A & B\tna\tA\tB\tX\n", encoding="utf-8")
            for hits, expected in [("A", "0.5"), ("CD", "无交集")]:
                result = science_enrichment.enrich(set(hits), set("ABCD"), gmt, "human", 1)
                path = Path(root) / (hits + ".svg")
                ora_bars(result, path)
                self.assertIn(expected, "".join(ElementTree.parse(path).getroot().itertext()))

    def test_adjust_before_display_limit_and_omit_unmeasurable_terms(self):
        with TemporaryDirectory() as root:
            gmt = Path(root) / "sets.gmt"
            gmt.write_text("one\tna\tA\tB\nother\tna\tC\tD\noutside\tna\tE\n", encoding="utf8")
            result = science_enrichment.enrich(set("AB"), set("ABCD"), gmt, "human", 1)
            self.assertEqual(result["tests"], 2)
            self.assertAlmostEqual(result["terms"][0]["p"], 1/6)
            self.assertAlmostEqual(result["terms"][0]["p_bh"], 1/3)
            with self.assertRaises(ValueError):
                science_enrichment.enrich(set("AE"), set("ABCD"), gmt, "human", 1)

    def test_duplicate_members_count_once_and_ambiguous_term_names_fail(self):
        with TemporaryDirectory() as root:
            gmt = Path(root) / "sets.gmt"
            gmt.write_text("one\tna\tB\tA\tA\tX\nzero\tna\tC\tD\n", encoding="utf-8")
            result = science_enrichment.enrich(set("AB"), set("ABCDE"), gmt, "human", 1)
            self.assertEqual(result["terms"][0]["genes"], ["A", "B"])
            self.assertEqual(result["annotated_background"], 4)
            self.assertAlmostEqual(result["terms"][0]["p_bh"], 0.2)
            gmt.write_text("one\tna\tA\none\tna\tC\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "唯一"):
                science_enrichment.enrich(set("AB"), set("ABCDE"), gmt, "human", 1)

    def test_tail_sums_all_overlaps_including_the_observed_one(self):
        self.assertAlmostEqual(science_enrichment.upper_tail(6, 3, 3, 2), 0.5)
        self.assertEqual(science_enrichment.upper_tail(6, 5, 3, 2), 1.0)
