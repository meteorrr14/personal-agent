import argparse
import unittest
import xml.etree.ElementTree as ET
from unittest.mock import patch

from scripts import science_papers as papers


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

    def test_versioned_dois_join_across_sources_without_hiding_publication(self):
        base = "10.1101/380089"
        for pmid in ("", "42"):
            with self.subTest(pmid=pmid):
                records = []
                for src, doi in [("biorxiv", base + "v1"), ("openalex", base),
                                 ("europepmc", base + "v3")]:
                    papers._merge(records, src, dict(doi=doi, pmid=pmid, url=src))
                self.assertEqual(len(records), 1)
                item = records[0]
                self.assertEqual(item["doi"], base)
                self.assertEqual(item["version_dois"], [base + "v1", base + "v3"])
                self.assertEqual(len(item["sources"]), 3)
                self.assertNotIn("conflicting_ids", item)
                papers._merge(records, "pubmed", dict(doi="10.1101/gad.010101.123", url="publication"))
                self.assertEqual(len(records), 2)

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
        crossref = {"message": {"DOI": doi, "relation": {
            "is-preprint-of": [{"id-type": "doi", "id": "10.1234/ABC"}],
            "has-preprint": [{"id-type": "doi", "id": "10.1234/other"}]}}}
        with patch.object(papers, "get", side_effect=[details, pubs, crossref]):
            data = run("preprint", f"https://doi.org/{doi}v1")
        self.assertEqual(data["doi"], doi)
        self.assertEqual([x["version"] for x in data["versions"]], [1, 2])
        self.assertEqual(len(data["publication_candidates"]), 1)
        self.assertEqual(data["publication_candidates"][0]["sources"], ["details", "pubs", "crossref"])

    def test_keep_dates_and_conflicts_visible(self):
        rows = []
        for src, date, doi in [("a", "2025-10", "10.1/p"), ("b", "2025-09-01", "10.1/p"),
                               ("c", "2026-01", "10.1/different")]:
            papers._merge(rows, src, dict(pmid="42", doi=doi, date=date, url=src))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["source_dates"], {"a": "2025-10", "b": "2025-09-01"})
        self.assertTrue(all("doi" in row["conflicting_ids"] for row in rows))

    def test_crossref_only_lead_with_partial_coverage(self):
        doi = "10.1101/380089"
        result = {"message": {"DOI": doi, "relation": {
            "is-preprint-of": [{"id-type":"doi", "id":"10.1016/j.neuroimage.2019.01.011"}]}}}
        with patch.object(papers, "get", side_effect=[RuntimeError("unavailable"),
                          {"messages":[{"status":"ok"}], "collection":[]}, result]):
            x = papers.preprint_history(doi)
        self.assertIn("details", x["errors"])
        self.assertEqual(x["publication_candidates"][0]["sources"], ["crossref"])
