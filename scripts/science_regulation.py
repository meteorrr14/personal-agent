"""Read-only evidence for a transcription factor. No sequence data are requested."""
import json
from urllib.error import HTTPError
from urllib.parse import urlencode, urljoin

from scripts.science_http import get


SPECIES = {9606: "Homo sapiens", 10090: "Mus musculus"}


def _evidence(gene, url, params, records, note):
    return {"taxon": gene["taxon"], "species": gene["species"],
            "source": url + "?" + urlencode(params, doseq=True),
            "records": records, "interpretation": note}


def jaspar(gene, limit):
    url = "https://jaspar.elixir.no/api/v1/matrix/"
    # Free text also returns other TFs, e.g. a GATA1 search matches MYB.
    params = {"name": gene["symbol"], "tax_id": gene["taxon"], "collection": "CORE",
              "version": "latest", "format": "json", "page_size": limit}
    rows = get(url, params=params)["results"]
    records = [{"matrix_id": r["matrix_id"], "name": r["name"],
                "url": f"https://jaspar.elixir.no/matrix/{r['matrix_id']}/"}
               for r in rows if r["name"].casefold() == gene["symbol"].casefold()]
    return _evidence(gene, url, params, records[:limit],
                     "精确匹配的 CORE 基序档案描述结合偏好，不能证明特定细胞中的实际结合。")


def unibind(gene, limit):
    url = "https://unibind.uio.no/api/v1/datasets/"
    params = {"tf_name": gene["symbol"], "species": SPECIES[gene["taxon"]],
              "page_size": limit, "format": "json"}
    rows = get(url, params=params)["results"]
    records = [{"dataset": r["url"].rstrip("/").rsplit("/", 1)[-1],
                "tf": r["tf_name"], "url": r["url"]}
               for r in rows if r["tf_name"].casefold() == gene["symbol"].casefold()]
    return _evidence(gene, url, params, records[:limit],
                     "UniBind 结合数据集整合了 ChIP-seq 与基序信息。仅有数据集不能判定具体靶基因或调控方向。")


def encode(gene, limit):
    url = "https://www.encodeproject.org/search/"
    # Mouse Gata1 has target label GATA1. Query the gene symbol, not the label.
    params = {"type": "Experiment", "target.genes.symbol": gene["symbol"],
              "replicates.library.biosample.donor.organism.scientific_name": SPECIES[gene["taxon"]],
              "assay_title": "TF ChIP-seq", "status": "released", "format": "json", "limit": limit,
              "field": ["accession", "target.genes.symbol", "biosample_ontology.term_name"]}
    try:
        data = get(url, params=params)
    except RuntimeError as error:
        # ENCODE uses 404 for a successful search with zero hits. Confirm the body.
        cause = error.__cause__
        if not isinstance(cause, HTTPError) or cause.code != 404:
            raise
        try:
            data = json.load(cause)
        except ValueError:
            raise error
        if data.get("total") != 0 or data.get("@graph") != []:
            raise
    records = [{"accession": r["accession"], "url": urljoin(url, r["@id"]),
                "biosample": r.get("biosample_ontology", {}).get("term_name")}
               for r in data["@graph"] if any(x["symbol"] == gene["symbol"] for x in r["target"]["genes"])]
    return _evidence(gene, url, params, records[:limit],
                     "已发布的 TF ChIP-seq 实验目录。未核对具体结合峰、调控元件或靶基因。")


PROVIDERS = {"jaspar": jaspar, "unibind": unibind, "encode": encode}
