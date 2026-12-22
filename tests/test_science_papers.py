import argparse
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import science_papers as papers


def run(*argv):
    parser = argparse.ArgumentParser()
    papers.add_commands(parser.add_subparsers())
    args = parser.parse_args(argv)
    return args.run(args)


class Literature(unittest.TestCase):
    def test_join_identifiers_without_merging_the_arxiv_preprint(self):
        records = []
        for source, identifiers in [
            ("pubmed", dict(pmid="123")), ("europepmc", dict(doi="10.1/x")),
            ("openalex", dict(pmid="123", doi="10.1/x")),
            ("arxiv", dict(arxiv="2401.01234", journal_doi="10.1/x")),
            ("openalex", dict(doi="10.48550/arxiv.2401.01234")),
        ]:
            papers._merge(records, source, dict(title="Same title", url=source, **identifiers))
        self.assertEqual(len(records), 2)
        self.assertEqual(set(records[0]["sources"]), {"pubmed", "europepmc", "openalex"})
        self.assertEqual(set(records[1]["sources"]), {"arxiv", "openalex"})
        self.assertTrue(records[1]["preprint"])

    def test_non_oa_topic_and_incomplete_sources(self):
        def fake_get(url, *, params, **kwargs):
            if "eutils" in url:
                return {"esearchresult": {"idlist": []}}
            if "ebi.ac.uk" in url:
                self.assertNotIn("OPEN_ACCESS", params["query"])
                self.assertIn("FIRST_PDATE", params["query"])
                return {"resultList": {"result": [
                    {"source": "PPR", "id": "PPR1", "title": "Paper", "doi": "10.1101/12345",
                     "bookOrReportDetails": {"publisher": "bioRxiv"}, "isOpenAccess": "N"}]}}
            raise RuntimeError("rate limited")

        with patch.object(papers, "get", fake_get):
            result = run("papers", "GATA1", "--since", "2025-01-01", "--sources", "pubmed,europepmc,biorxiv,openalex")
        self.assertEqual(result["counts"], {"pubmed": 0, "europepmc": 1, "biorxiv": 1})
        self.assertEqual(result["errors"], {"openalex": "rate limited"})
        self.assertEqual(len(result["papers"]), 1)
        self.assertIn("Europe PMC", result["biorxiv_via"])

    def test_arxiv_keeps_published_doi_separate(self):
        feed = ET.fromstring("""<feed xmlns="http://www.w3.org/2005/Atom"
            xmlns:arxiv="http://arxiv.org/schemas/atom"><entry>
            <title>Paper</title><id>https://arxiv.org/abs/2401.01234v2</id>
            <arxiv:doi>https://doi.org/10.1000/X</arxiv:doi>
            <published>2024-01-02T00:00:00Z</published></entry></feed>""")
        with patch.object(papers, "get", return_value=feed):
            hit = run("papers", "topic", "--sources", "arxiv")["papers"][0]
        self.assertEqual(hit["arxiv"], "2401.01234")
        self.assertEqual(hit["journal_doi"], "10.1000/x")
        self.assertNotIn("doi", hit)

    def test_version_order_and_publication_sources(self):
        doi = "10.1101/2024.01.25.577152"
        details = {"messages": [{"status": "ok"}], "collection": [
            dict(doi=doi, date="2024-12-11", title="New title", version="2", published="10.1234/ABC"),
            dict(doi=doi, date="2024-01-29", title="Old title", version="1", published="NA")]}
        pubs = {"messages": [{"status": "ok"}], "collection": [
            dict(preprint_doi=doi, published_doi="10.1234/abc"),
            dict(preprint_doi="10.1101/999999", published_doi="10.1234/other")]}
        with patch.object(papers, "get", side_effect=[details, pubs]):
            data = run("preprint", f"https://doi.org/{doi}v1")
        self.assertEqual(data["doi"], doi)
        self.assertEqual([x["version"] for x in data["versions"]], [1, 2])
        self.assertEqual(len(data["publication_candidates"]), 1)
        self.assertEqual(data["publication_candidates"][0]["sources"], ["details", "pubs"])
