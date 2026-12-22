import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import science
import science_evidence
import science_enrichment
import science_papers


class Evidence(unittest.TestCase):
    def test_mouse_skips_human_data_and_keeps_inferred_pathways(self):
        mouse = dict(symbol="Gata1", taxon=10090, species="mouse", uniprot="P17679")
        rows = [dict(stId="R-MMU-11", speciesName="Mus musculus", displayName="mouse", isInferred=True),
                dict(stId="R-HSA-11", speciesName="Homo sapiens", displayName="human", isInferred=False)]
        with patch("science_gene.resolve", return_value=mouse), patch("science_evidence.get", return_value=rows):
            out = science.gene_evidence("Gata1", "mouse", "reactome,hpa,gtex,opentargets")
        self.assertEqual(set(out["skipped"]), {"hpa", "gtex", "opentargets"})
        paths = out["evidence"]["reactome"]["pathways"]
        self.assertEqual([x["id"] for x in paths], ["R-MMU-11"])
        self.assertTrue(paths[0]["inferred"])

    def test_failure_is_not_a_negative_result(self):
        with patch("science_gene.resolve", return_value=dict(uniprot=None)), \
             patch("science_gene.orthologs", return_value=[]), \
             patch.dict(science.PROVIDERS, {"hpa": Mock(side_effect=RuntimeError("offline"))}):
            out = science.gene_evidence("GATA1", "human", "quickgo,hpa,orthologs")
        self.assertEqual(out["evidence"], {"orthologs": []})
        self.assertIn("quickgo", out["skipped"])
        self.assertEqual(out["errors"], {"hpa": "offline"})

    def test_go_retains_qualifier_and_evidence(self):
        row = dict(geneProductId="UniProtKB:P15976", taxonId=9606, qualifier="NOT|enables", goEvidence="IDA")
        with patch("science_evidence.get", return_value={"numberOfHits": 1, "results": [row]}):
            result = science_evidence.quickgo(dict(uniprot="P15976", taxon=9606), 1)
        self.assertEqual(result["annotations"][0]["qualifier"], "NOT|enables")
        self.assertEqual(result["annotations"][0]["goEvidence"], "IDA")


class LocalMatches(unittest.TestCase):
    def test_title_change_and_arxiv_journal_doi_find_same_record_without_merging(self):
        local = {"key": "TEST", "DOI": "10.1000/j", "title": "Original title"}
        rows = [{"doi": "10.1101/2024.01.01.123456", "title": "Later title", "sources": {"biorxiv": "url"}},
                {"arxiv": "2601.00001", "sources": {"arxiv": "url"}, "journal_doi": "10.1000/j"}]
        history = {"versions": [{"version": 1, "title": "Original title"}],
                   "publication_candidates": [], "errors": {}}
        with patch("zotero_lookup.read_library", return_value=({1: local}, {})), \
             patch("science_papers.preprint_history", return_value=history):
            science_papers.check_zotero({"papers": rows})
        self.assertEqual(len(rows), 2)
        matches = [x["zotero_candidates"]["zotero://select/library/items/TEST"] for x in rows]
        self.assertEqual(matches, [["title_v1"], ["publication_doi"]])

    def test_lookup_input_doi_even_without_versions(self):
        doi = "10.1101/2024.01.01.123456"
        result = dict(doi=doi, versions=[], publication_candidates=[], errors={"details": "offline"})
        with patch("zotero_lookup.read_library", return_value=({1: {"key": "TEST", "DOI": doi}}, {})):
            science_papers.check_zotero(result)
        self.assertEqual(result["zotero_candidates"]["zotero://select/library/items/TEST"], ["doi"])


class Enrichment(unittest.TestCase):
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

    def test_tail_sums_all_overlaps_including_the_observed_one(self):
        self.assertAlmostEqual(science_enrichment.upper_tail(6, 3, 3, 2), 0.5)
        self.assertEqual(science_enrichment.upper_tail(6, 5, 3, 2), 1.0)
