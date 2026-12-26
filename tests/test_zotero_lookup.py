"""Read-only identifier and version checks. No access to an actual library."""
from importlib.util import find_spec
import unittest
from unittest.mock import patch

from scripts import zotero_lookup as z


class LibraryCandidates(unittest.TestCase):
    def test_archive_id_and_versioned_preprint_find_parent_without_title(self):
        papers = {1: dict(key="A", archiveID="2401.01234v3"),
                  2: dict(key="B", DOI="https://doi.org/10.1101/380089v2")}
        rows = [dict(arxiv="2401.01234"), dict(doi="10.1101/380089")]
        with patch.object(z, "read_library", return_value=(papers, {})):
            z.flag_matches(rows)
        self.assertEqual(rows[0]["zotero_candidates"], {"zotero://select/library/items/A":["arxiv"]})
        self.assertEqual(rows[1]["zotero_candidates"], {"zotero://select/library/items/B":["doi"]})
        self.assertEqual(z.doi_key("10.1000/CODEv2"), "10.1000/codev2")

    def test_search_hit_uses_same_preprint_doi_key_as_library(self):
        papers = {1: dict(key="A", DOI="10.1101/2024.01.25.577152"),
                  2: dict(key="B", DOI="10.1000/code")}
        rows = [dict(doi="https://doi.org/10.1101/2024.01.25.577152v3"),
                dict(doi="10.1000/codev2")]
        with patch.object(z, "read_library", return_value=(papers, {})):
            z.flag_matches(rows)
        self.assertEqual(rows[0]["zotero_candidates"], {"zotero://select/library/items/A": ["doi"]})
        self.assertTrue(rows[0]["doi"].endswith("v3"))
        self.assertEqual(rows[1]["zotero_candidates"], {})

    def test_preprint_urls_and_arxiv_doi_find_local_records_without_titles(self):
        papers = {1: dict(key="BIO", url="https://www.biorxiv.org/content/10.1101/380089v2.full.pdf"),
                  2: dict(key="MED", DOI="10.1101/2024.01.25.577152/v2"),
                  3: dict(key="AX", archiveID="2401.01234v1"),
                  4: dict(key="PUB", DOI="10.1000/abc", url="https://medrxiv.org/content/10.1101/380089v1")}
        rows = [dict(doi="10.1101/380089"), dict(doi="10.1101/2024.01.25.577152"),
                dict(doi="10.48550/arXiv.2401.01234"), dict(arxiv="arXiv:2401.01234v2")]
        with patch.object(z, "read_library", return_value=(papers, {})):
            z.flag_matches(rows)
        for row, key in zip(rows, ["BIO", "MED", "AX", "AX"]):
            self.assertEqual(list(row["zotero_candidates"]), ["zotero://select/library/items/" + key])

    @unittest.skipUnless(find_spec("pymupdf"), "uses the PDF interpreter")
    def test_old_numeric_preprint_not_every_10_1101_journal(self):
        papers = {i: dict(key=str(i), DOI=d, type="journalArticle", pdf=[])
                  for i,d in enumerate(["10.1101/380089", "10.1101/gad.010101.123",
                                         "10.1101/2024.01.25.577152", "10.21203/rs-12345/v1"])}
        z.identifiers(papers)
        self.assertEqual([p["key"] for p in z.preprints(papers)["check_publication"]], ["0","2","3"])

    def test_same_title_different_dois_only_creates_a_review_group(self):
        papers = {i: dict(key=str(i), doi=d, title="Example", collections=["Group"])
                  for i,d in enumerate(["10.1101/380089","10.1016/j.neuroimage.2019.01.011"])}
        out = z.audit(papers)
        self.assertEqual(out["same_doi"], {})
        self.assertEqual(out["check_title"], [["0", "1"]])
