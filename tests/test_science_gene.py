import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import science_gene as gene


HUMAN = {"id": "ENSG00000102145", "display_name": "GATA1", "object_type": "Gene",
         "assembly_name": "GRCh38", "species": "homo_sapiens"}


def protein(accession, gene_id, taxon=9606):
    return {"primaryAccession": accession, "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "organism": {"taxonId": taxon},
            "uniProtKBCrossReferences": [{"database": "Ensembl",
                                         "properties": [{"key": "GeneId", "value": gene_id}]}]}


class GeneMapping(unittest.TestCase):
    def test_versioned_gene_and_nonmatching_cross_references(self):
        records = [protein("OTHER", "ENSG00000000001"),
                   protein("MOUSE", HUMAN["id"], 10090),
                   protein("P15976", HUMAN["id"] + ".16")]
        with patch.object(gene, "get", side_effect=[HUMAN, {"results": records}]) as get:
            result = gene.resolve(HUMAN["id"] + ".17", "human")
        self.assertIn("/lookup/id/ENSG00000102145?", get.call_args_list[0].args[0])
        self.assertEqual(result["requested_id"], HUMAN["id"] + ".17")
        self.assertIn("version_note", result)
        self.assertEqual(result["uniprot"], "P15976")
        self.assertEqual(result["symbol"], "GATA1")

    def test_no_silent_species_or_alias_substitution(self):
        with patch.object(gene, "get", return_value=HUMAN):
            with self.assertRaises(ValueError):
                gene.resolve(HUMAN["id"], "mouse")
            with self.assertRaises(ValueError):
                gene.resolve("ALIAS", "human")

    def test_protein_missing_ambiguous_or_failed(self):
        hits = [protein("A", HUMAN["id"]), protein("B", HUMAN["id"])]
        for response, reason in [({"results": []}, "未检出"), ({"results": hits}, "多个"),
                                 (RuntimeError("HTTP 503"), "HTTP 503")]:
            with self.subTest(reason=reason), patch.object(gene, "get", side_effect=[HUMAN, response]):
                result = gene.resolve("GATA1", "human")
                self.assertEqual(result["ensembl"], HUMAN["id"])
                self.assertIsNone(result["uniprot"])
                self.assertIn(reason, result["issues"][0])
                self.assertIn("uniprot_search", result["sources"])

    def test_one_to_many_is_not_collapsed(self):
        origin = {"species": "human", "ensembl": "ENSG1"}
        hits = [{"species": "mus_musculus", "id": gid, "type": "ortholog_one2many"}
                for gid in ("ENSMUSG1", "ENSMUSG2")]
        hits.append({"species": "other", "id": "OTHER", "type": "ortholog_one2one"})
        data = [{"id": "ENSG1", "homologies": hits}]
        with patch.object(gene, "get", return_value={"data": data}):
            result = gene.orthologs(origin)
        self.assertEqual([r["ensembl"] for r in result], ["ENSMUSG1", "ENSMUSG2"])
        self.assertEqual({r["type"] for r in result}, {"ortholog_one2many"})
