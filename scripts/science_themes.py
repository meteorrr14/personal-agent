"""Local gene-list comparison inspired by Zhou et al. (2019), doi:10.1038/s41467-019-09234-6.

Independent implementation. No MSBio code, annotation service or pooled-list test.
"""
from csv import writer
import json

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

from scripts.science_enrichment import ora, read_gmt


def cluster_terms(terms, sets, foreground, kappa):
    """Terms arrive in representative priority order. Distances use candidate IDs, not the ORA background."""
    if len(terms) < 2:
        return {t: t for t in terms}, []
    genes = sorted(foreground)
    present = np.array([[g in sets[t] for g in genes] for t in terms], dtype=bool)
    i, j = np.triu_indices(len(terms), 1)
    rate = present.mean(axis=1)
    chance = rate[i] * (1 - rate[j]) + rate[j] * (1 - rate[i])
    # 1 - Cohen's kappa = observed disagreement / expected disagreement.
    # Identical constant profiles collapse at distance zero without claiming a defined kappa.
    dist = np.divide(pdist(present, "hamming"), chance, out=np.zeros_like(chance), where=chance > 0)
    labels = fcluster(linkage(dist, method="average"), 1 - kappa, criterion="distance")
    first = {}
    representatives = {t: first.setdefault(c, t) for t, c in zip(terms, labels)}
    edges = [(terms[i[k]], terms[j[k]], 1 - dist[k])
             for k in np.flatnonzero((chance > 0) & (dist <= 1 - kappa))]
    return representatives, edges


def compare(groups, background, gmt, species, out, limit=10, *, max_bh=.05, min_hits=3, kappa=.3):
    """Test every eligible set per list before choosing and grouping terms for display."""
    if not 0 < max_bh <= 1 or not 0 < kappa <= 1 or min_hits < 1 or limit < 1:
        raise ValueError("BH 和 κ 阈值须在 (0, 1]，命中数与展示上限须为正整数")
    if not groups:
        raise ValueError("至少需要一份候选名单")
    sets, descriptions = read_gmt(gmt, background)
    covered = set().union(*sets.values())
    results, passing, summary = {}, {}, {}
    for name, hits in groups.items():
        rows = ora(hits, background, sets, name)
        results[name] = {r["term"]: r for r in rows}
        passed = [r for r in rows if r["p_bh"] <= max_bh and r["hits"] >= min_hits]
        for row in passed:
            passing.setdefault(row["term"], {})[name] = row["p"]
        summary[name] = dict(hits=len(hits), annotated_hits=len(hits & covered), passing=len(passed))

    priority = sorted(passing, key=lambda t: (min(passing[t].values()), t))
    foreground = set().union(*groups.values())
    reps, edges = cluster_terms(priority, sets, foreground, kappa)
    leaders = list(dict.fromkeys(reps.values()))
    rank = {t: i for i, t in enumerate(leaders, 1)}
    out.mkdir(parents=True, exist_ok=False)
    with (out / "terms.tsv").open("w", encoding="utf-8", newline="") as f:
        table = writer(f, delimiter="\t")
        table.writerow(["list", "term", "gmt_description", "members", "hits", "expected",
                        "fold", "p", "p_bh", "passed", "representative", "genes"])
        for name, rows in results.items():
            for t, r in rows.items():
                expected = r["members"] * len(groups[name]) / len(background)
                table.writerow([name, t, descriptions[t], r["members"], r["hits"], expected,
                                r["hits"] / expected, r["p"], r["p_bh"],
                                name in passing.get(t, {}), reps.get(t, ""),
                                "|".join(r["genes"])])
    with (out / "themes.tsv").open("w", encoding="utf-8", newline="") as f:
        table = writer(f, delimiter="\t")
        table.writerow(["cluster", "representative", "term", "gmt_description",
                        "n_passing", "passing_lists", "n_shared", "shared_genes",
                        *("BH_" + name for name in groups)])
        for t in sorted(priority, key=lambda t: rank[reps[t]]):
            names = list(passing[t])
            shared = sets[t].intersection(*(groups[n] for n in names)) if len(names) > 1 else set()
            table.writerow([rank[reps[t]], reps[t], t, descriptions[t], len(names), "|".join(names),
                            len(shared) if len(names) > 1 else "", "|".join(sorted(shared)),
                            *(rows[t]["p_bh"] for rows in results.values())])
    with (out / "edges.tsv").open("w", encoding="utf-8", newline="") as f:
        table = writer(f, delimiter="\t")
        table.writerow(["source", "target", "kappa"])
        table.writerows(edges)
    # Only credit terms actually passing in a list containing this gene.
    support = {gene: set() for gene in foreground}
    for term, names in passing.items():
        for name in names:
            for gene in results[name][term]["genes"]:
                support[gene].add(reps[term])
    with (out / "gene_themes.tsv").open("w", encoding="utf-8", newline="") as f:
        table = writer(f, delimiter="\t")
        table.writerow(["gene", "annotated", "n_themes", "representatives"])
        for gene in sorted(support):
            table.writerow([gene, gene in covered, len(support[gene]) if gene in covered else "",
                            "|".join(sorted(support[gene], key=rank.get))])
    report = dict(species_declared=species, gmt=gmt.name, background=len(background),
                  annotated_background=len(covered), tests_per_list=len(sets), lists=summary,
                  method="one-sided hypergeometric, BH per list, average linkage on 1-kappa over the union of candidates",
                  max_bh=max_bh, min_hits=min_hits, kappa=kappa, selected_terms=len(reps),
                  themes=len(leaders), edges=len(edges))
    (out / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return dict(report, representatives=leaders[:limit])
