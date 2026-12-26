"""Resolve human and mouse genes, reviewed proteins, and Ensembl orthologues."""
import re
from urllib.parse import quote, urlencode

from scripts.science_http import get


ENSEMBL = "https://rest.ensembl.org"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
SPECIES = {"human": ("homo_sapiens", 9606), "mouse": ("mus_musculus", 10090)}
GENE_ID = re.compile(r"ENS(?:MUS)?G\d+(?:\.\d+)?", re.I)


def _reviewed_accessions(gene):
    """Use the stable GeneId, not the transcript ID or the first cross-reference."""
    gid, taxon = gene["ensembl"], gene["taxon"]
    params = {"query": f"reviewed:true AND organism_id:{taxon} AND xref:ensembl-{gid}",
              "fields": "accession,reviewed,organism_id,xref_ensembl", "format": "json"}
    gene["sources"]["uniprot_search"] = f"{UNIPROT}/search?{urlencode(params)}"
    rows = get(f"{UNIPROT}/search", params=params)["results"]
    matches = set()
    for row in rows:
        if row["organism"]["taxonId"] != taxon or row["entryType"] != "UniProtKB reviewed (Swiss-Prot)":
            continue
        # Ensembl and UniProt releases can carry different versions of the same gene.
        if any(p["key"] == "GeneId" and p["value"].split(".")[0] == gid
               for x in row.get("uniProtKBCrossReferences", []) if x["database"] == "Ensembl"
               for p in x.get("properties", [])):
            matches.add(row["primaryAccession"])
    return sorted(matches)


def resolve(symbol, species):
    """Resolve an official symbol or a stable gene ID. Do not silently resolve aliases."""
    name, taxon = SPECIES[species]
    symbol = symbol.strip()
    by_id = GENE_ID.fullmatch(symbol)
    term = symbol.upper().split(".")[0] if by_id else quote(symbol, safe="")
    path = f"id/{term}" if by_id else f"symbol/{name}/{term}"
    url = f"{ENSEMBL}/lookup/{path}?content-type=application/json"
    record = get(url)
    if record.get("species") != name or record.get("object_type") != "Gene":
        raise ValueError(f"{symbol} 的 Ensembl 记录不是 {species} 的基因")
    gid = record["id"].split(".")[0]
    official = record.get("display_name") or gid
    if by_id and term != gid:
        raise ValueError(f"请求的基因 {term} 与 Ensembl 返回的 {gid} 不同")
    if not by_id and symbol.casefold() != official.casefold():
        raise ValueError(f"{symbol} 可能是别名，Ensembl 返回 {official}，请核实标准基因名或使用 {gid}")

    gene = {"symbol": official, "species": species, "taxon": taxon, "ensembl": gid,
            "assembly": record["assembly_name"], "biotype": record.get("biotype"),
            "uniprot": None, "sources": {"ensembl": url}}
    if record.get("version") is not None:
        gene["ensembl_version"] = record["version"]
    if by_id and "." in symbol:
        gene["requested_id"] = symbol
        current = gene.get("ensembl_version")
        if current is None or str(current) != symbol.split(".")[1]:
            gene["version_note"] = "当前查询未复现输入的注释版本，请对照原始 GTF 或 Ensembl 存档"
    try:
        matches = _reviewed_accessions(gene)
    except RuntimeError as exc:
        gene["issues"] = [f"UniProt 查询失败：{exc}"]
        return gene
    if len(matches) == 1:
        gene["uniprot"] = matches[0]
        gene["sources"]["uniprot"] = f"https://www.uniprot.org/uniprotkb/{matches[0]}/entry"
    elif matches:
        gene["issues"] = ["多个已审阅的 UniProt 条目，未自动选择：" + ", ".join(matches)]
    else:
        gene["issues"] = ["未检出物种和 Ensembl 基因 ID 均匹配的已审阅 UniProt 条目"]
    return gene


def orthologs(gene):
    """Retain the relationship type from Ensembl even if only one target is returned."""
    origin = SPECIES[gene["species"]][0]
    other = "mouse" if gene["species"] == "human" else "human"
    target, taxon = SPECIES[other]
    url = (f"{ENSEMBL}/homology/id/{origin}/{gene['ensembl']}?target_species={target}"
           ";type=orthologues;format=condensed;content-type=application/json")
    records = get(url)["data"]
    return [{"species": other, "taxon": taxon, "ensembl": hit["id"].split(".")[0],
             "type": hit["type"], "source": url}
            for record in records if record["id"] == gene["ensembl"]
            for hit in record["homologies"]
            if hit["species"] == target and hit["type"].startswith("ortholog_")]
