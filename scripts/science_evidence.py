"""Small, source-specific evidence summaries for resolved human and mouse genes."""
import time
from urllib.parse import urlencode

from scripts.science_http import get


def reactome(gene, limit):
    ref = "UniProt/" + gene["uniprot"] if gene["uniprot"] else "Ensembl/" + gene["ensembl"]
    url = f"https://reactome.org/ContentService/data/mapping/{ref}/pathways"
    species = {"human": "Homo sapiens", "mouse": "Mus musculus"}[gene["species"]]
    pathways = [p for p in get(url) if p["speciesName"] == species]
    return {"source": url, "total": len(pathways), "scope": "单基因通路注释，未进行富集检验",
            "pathways": [{"id": p["stId"], "name": p["displayName"], "inferred": p["isInferred"],
                          "url": "https://reactome.org/content/detail/" + p["stId"]}
                         for p in pathways[:limit]]}


def quickgo(gene, limit):
    params = {"geneProductId": "UniProtKB:" + gene["uniprot"], "taxonId": gene["taxon"],
              "includeFields": "goName", "limit": limit}
    url = "https://www.ebi.ac.uk/QuickGO/services/annotation/search?" + urlencode(params)
    data = get(url)
    fields = ("goId", "goName", "qualifier", "goEvidence", "evidenceCode", "reference", "assignedBy")
    rows = [{k: x.get(k) for k in fields} for x in data["results"]
            if x["geneProductId"] == params["geneProductId"] and x["taxonId"] == gene["taxon"]]
    return {"source": url, "total": data["numberOfHits"], "annotations": rows,
            "scope": "数据库返回的首批注释，保留否定限定词、证据代码和文献标识"}


def string_partners(gene, limit):
    base = "https://string-db.org/api/json/"
    taxon = gene["taxon"]
    params = dict(identifiers=gene["uniprot"], species=taxon, caller_identity="personal_agent")
    hits = get(base + "get_string_ids", params={**params, "limit": 5})
    ids = {x["stringId"] for x in hits if x["ncbiTaxonId"] == taxon
           and x["preferredName"].casefold() == gene["symbol"].casefold()}
    if len(ids) != 1:
        raise ValueError("STRING 未唯一匹配物种和标准基因名")
    key = ids.pop()
    time.sleep(1)
    params.update(identifiers=key, limit=limit, network_type="functional")
    url = base + "interaction_partners?" + urlencode(params)
    rows = [{"partner": x["preferredName_B"], "id": x["stringId_B"], "combined": x["score"],
             "experimental": x["escore"], "text_mining": x["tscore"]}
            for x in get(url) if x["stringId_A"] == key and x["ncbiTaxonId"] == taxon]
    return {"source": url, "id": key, "partners": rows,
            "scope": "功能关联，可能包含文本挖掘和已有先验，不能据此断定直接结合或调控方向"}


def hpa(gene, limit):
    gid = gene["ensembl"]
    url = f"https://www.proteinatlas.org/{gid}"
    data = get(url + ".json")
    if data["Ensembl"] != gid:
        raise ValueError("HPA 基因 ID 不一致")
    fields = ("Evidence", "RNA tissue specificity", "RNA tissue specific nTPM",
              "RNA single cell type specificity", "RNA blood cell specificity",
              "RNA blood cell specific nTPM", "Protein tissue specificity",
              "Protein tissue specific Intensity", "Reliability (IH)")
    return {"source": url, "summary": {k: data[k] for k in fields if data.get(k) is not None},
            "scope": "人类组织及细胞特异性摘要，RNA、蛋白与免疫组化可靠性分别解读"}


def gtex(gene, limit):
    base = "https://gtexportal.org/api/v2/"
    gid = gene["ensembl"]
    records = get(base + "reference/gene",
                  params=dict(geneId=gid, gencodeVersion="v39", genomeBuild="GRCh38/hg38"))
    ids = {r["gencodeId"] for r in records["data"] if r["gencodeId"].split(".")[0] == gid}
    if len(ids) != 1:
        raise ValueError("GTEx v10 未唯一匹配 GENCODE v39 基因")
    version = ids.pop()
    url = base + "expression/medianGeneExpression?" + urlencode(
        dict(gencodeId=version, datasetId="gtex_v10", itemsPerPage=250))
    rows = [x for x in get(url)["data"] if x["gencodeId"] == version and x["datasetId"] == "gtex_v10"]
    rows.sort(key=lambda x: x["median"], reverse=True)
    return {"source": url, "gencode": version, "total": len(rows),
            "top_tissues": [{k: x[k] for k in ("tissueSiteDetailId", "median", "unit")} for x in rows[:limit]],
            "scope": "GTEx v10 人体组织表达中位数，不代表分选细胞或单细胞结果"}


def afdb(gene, limit):
    key = gene["uniprot"]
    url = "https://alphafold.ebi.ac.uk/api/prediction/" + key
    rows = [{"id": x["entryId"], "version": x["latestVersion"], "date": x["modelCreatedDate"]}
            for x in get(url) if x["taxId"] == gene["taxon"] and x["uniprotAccession"] == key]
    return {"source": url, "models": rows[:limit], "scope": "预测模型目录，不代表实验结构"}


def opentargets(gene, limit):
    gid = gene["ensembl"]
    query = """query Gene($gene:String!, $size:Int!) {
        target(ensemblId:$gene) { id associatedDiseases(page:{index:0,size:$size}) {
            count rows { disease { id name } score }
        } }
    }"""
    data = get("https://api.platform.opentargets.org/api/v4/graphql",
               graphql={"query": query, "variables": {"gene": gid, "size": limit}})
    if data.get("errors"):
        raise RuntimeError(data["errors"][0]["message"])
    target = data["data"]["target"]
    if not target or target["id"] != gid:
        raise ValueError("Open Targets 未匹配到该基因")
    hits = target["associatedDiseases"]
    return {"source": "https://platform.opentargets.org/target/" + gid,
            "total": hits["count"], "associations": hits["rows"],
            "scope": "疾病关联汇总，分值不表示因果概率或个体风险"}


PROVIDERS = {"reactome": reactome, "quickgo": quickgo, "string": string_partners,
             "hpa": hpa, "gtex": gtex, "afdb": afdb, "opentargets": opentargets}
