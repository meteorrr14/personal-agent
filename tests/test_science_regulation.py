import io
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import science_regulation as reg


HUMAN = {"symbol": "GATA1", "species": "human", "taxon": 9606}
MOUSE = {"symbol": "Gata1", "species": "mouse", "taxon": 10090}


@patch.object(reg, "get")
class Regulation(unittest.TestCase):
    def test_exact_species_and_tf(self, get):
        get.return_value = {"results": [{"matrix_id": "MA0035.5", "name": "GATA1"},
                                        {"matrix_id": "MA0100.4", "name": "MYB"}]}
        result = reg.jaspar(HUMAN, 3)
        params = get.call_args.kwargs["params"]
        self.assertEqual((params["name"], params["tax_id"]), ("GATA1", 9606))
        self.assertEqual([item["matrix_id"] for item in result["records"]], ["MA0035.5"])

    def test_mouse_unibind_uses_uppercase_tf(self, get):
        get.return_value = {"results": [{"tf_name": "GATA1", "url": "https://unibind.uio.no/api/v1/datasets/sample/"}]}
        result = reg.unibind(MOUSE, 1)
        self.assertEqual(get.call_args.kwargs["params"]["species"], "Mus musculus")
        self.assertEqual(result["records"][0]["dataset"], "sample")

    def test_encode_target_label_differs_from_symbol(self, get):
        get.return_value = {"@graph": [{"target": {"label": "GATA1", "genes": [{"symbol": "Gata1"}]},
                                        "accession": "ENCSR000EUG", "@id": "/experiments/ENCSR000EUG/"}]}
        result = reg.encode(MOUSE, 1)
        self.assertEqual(get.call_args.kwargs["params"]["target.genes.symbol"], "Gata1")
        self.assertEqual(result["records"][0]["accession"], "ENCSR000EUG")

    def test_encode_empty_search_vs_real_error(self, get):
        for body in (b'{"total": 0, "@graph": []}', b'{"error": "Not Found"}'):
            error = RuntimeError("HTTP 404")
            error.__cause__ = HTTPError("search", 404, "Not Found", {}, io.BytesIO(body))
            get.side_effect = error
            if b'"total"' in body:
                self.assertEqual(reg.encode(HUMAN, 2)["records"], [])
            else:
                with self.assertRaises(RuntimeError):
                    reg.encode(HUMAN, 2)
