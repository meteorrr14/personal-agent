"""Offline over-representation analysis for a local GMT and an explicit candidate pool."""
from math import comb


def upper_tail(size, members, draws, observed):
    """P(X >= observed) for sampling without replacement."""
    if observed <= max(0, draws + members - size):
        return 1.0
    weight = comb(members, observed) * comb(size - members, draws - observed)
    total = weight
    for k in range(observed, min(members, draws)):
        weight = (weight * (members - k) * (draws - k)
                  // ((k + 1) * (size - members - draws + k + 1)))
        total += weight
    return total / comb(size, draws)


def enrich(hits, background, gmt, species, limit):
    if limit < 1:
        raise ValueError("展示上限应为正整数")
    if not hits or not hits < background:
        raise ValueError("候选须为背景的非空真子集，请检查物种、ID 类型和筛选范围")
    results, covered = [], set()
    with gmt.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            name, _, *genes = line.rstrip("\r\n").split("\t")
            if not genes:
                raise ValueError(f"GMT 缺少基因列。{name}")
            eligible = background.intersection(genes)
            if not eligible:
                continue
            covered.update(eligible)
            overlap = hits & eligible
            p = upper_tail(len(background), len(eligible), len(hits), len(overlap))
            results.append(dict(term=name, members=len(eligible), hits=len(overlap),
                                genes=sorted(overlap), p=p))
    if not results:
        raise ValueError("GMT 与背景没有交集，请核对物种和 ID")
    # Apply BH before filtering out zero overlaps or shortening the display.
    results.sort(key=lambda row: row["p"])
    adjusted = 1.0
    for rank in range(len(results), 0, -1):
        row = results[rank - 1]
        adjusted = min(adjusted, row["p"] * len(results) / rank)
        row["p_bh"] = adjusted
    return dict(species_declared=species, gmt=gmt.name, background=len(background),
                hits=len(hits), annotated_background=len(covered), annotated_hits=len(hits & covered),
                tests=len(results), method="one-sided hypergeometric, BH within this GMT",
                terms=[r for r in results if r["hits"]][:limit])
