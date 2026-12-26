import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from science_status import paper_status


def article(relation="", flag="Journal Article", doi="10.5555/main"):
    return ET.fromstring(f"""<PubmedArticleSet><PubmedArticle><MedlineCitation>
      <PMID>10</PMID><Article><ArticleTitle>Example <i>title</i></ArticleTitle>
      <PublicationTypeList><PublicationType>{flag}</PublicationType></PublicationTypeList></Article>
      <CommentsCorrectionsList><CommentsCorrections RefType="{relation}">
      <RefSource>linked record</RefSource><PMID>20</PMID></CommentsCorrections>
      </CommentsCorrectionsList></MedlineCitation><PubmedData><ArticleIdList>
      <ArticleId IdType="doi">{doi}</ArticleId></ArticleIdList></PubmedData>
      </PubmedArticle></PubmedArticleSet>""")


@patch("science_status.get")
class PaperStatus(unittest.TestCase):
    def test_separate_self_doi_retraction_and_publisher_update(self, get):
        same = {"DOI": "10.5555/MAIN", "source": "retraction-watch", "type": "retraction"}
        other = {"DOI": "10.5555/note", "source": "publisher", "type": "erratum"}
        get.side_effect = [article("RetractionIn", "Retracted Publication"), {"message": {
            "DOI": same["DOI"], "updated-by": [same, other], "update-to": [same]}}]
        out = paper_status("10")
        self.assertEqual(out["result"], "review_links")
        pm = out["records"]["pubmed"]
        self.assertEqual(pm["flags"], ["Retracted Publication"])
        self.assertEqual(pm["title"], "Example title")
        self.assertEqual(pm["updated_by"][0]["pmid"], "20")
        cr = out["records"]["crossref"]
        self.assertEqual([e["same_doi"] for e in cr["updated_by"]], [True, False])
        self.assertFalse(cr["updates"])

    def test_notice_is_not_retracted_original(self, get):
        get.side_effect = [article("RetractionOf", "Retraction Notice"),
                           {"message": {"DOI": "10.5555/main", "update-to": [
                               {"type": "retraction", "DOI": "10.5555/original"}]}}]
        for record in paper_status("10")["records"].values():
            self.assertFalse(record["updated_by"])
            self.assertEqual(len(record["updates"]), 1)

    def test_doi_matches_exactly_and_preserves_partial_evidence(self, get):
        lookup = {"esearchresult": {"idlist": ["10"], "count": "1"}}
        get.side_effect = [lookup, article("ExpressionOfConcernIn"), RuntimeError("offline")]
        out = paper_status("https://doi.org/10.5555/MAIN")
        self.assertEqual(out["records"]["pubmed"]["updated_by"][0]["type"], "ExpressionOfConcernIn")
        self.assertIn("crossref", out["errors"])
        self.assertEqual(out["result"], "review_links")
        get.side_effect = [lookup, article("RetractionIn", doi="10.5555/other"),
                           {"message": {"DOI": "10.5555/main"}}]
        out = paper_status("10.5555/main")
        self.assertIn("pubmed", out["unavailable"])
        self.assertNotIn("pubmed", out["records"])
        self.assertEqual(out["result"], "unverified")

    def test_coverage_and_service_failures_are_not_negative_evidence(self, get):
        get.side_effect = [article("CommentIn"), {"message": {"DOI": "10.5555/main"}}]
        self.assertEqual(paper_status("10")["result"], "no_indexed_notice")
        get.side_effect = [ET.fromstring("<PubmedArticleSet/>")]
        out = paper_status("10")
        self.assertEqual(out["result"], "unverified")
        self.assertEqual(set(out["unavailable"]), {"pubmed", "crossref"})
        get.side_effect = [RuntimeError("offline"), RuntimeError("timeout")]
        out = paper_status("10.5555/main")
        self.assertEqual(out["result"], "unverified")
        self.assertEqual(set(out["errors"]), {"pubmed", "crossref"})

    def test_public_id_only(self, get):
        with self.assertRaises(ValueError):
            paper_status("internal sample label")
        get.assert_not_called()
