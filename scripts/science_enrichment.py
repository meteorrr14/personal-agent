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


def read_gmt(gmt, background):
    """Define one test family for every list compared on this background."""
    sets, descriptions, names = {}, {}, set()
    with gmt.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            name, genes = fields[0], fields[2:]
            if not name.strip() or name in names:
                raise ValueError(f"GMT 集合名须非空且唯一。{name}")
            names.add(name)
            if not any(genes):
                raise ValueError(f"GMT 缺少基因列。{name}")
            eligible = background.intersection(genes)
            if eligible:
                sets[name] = eligible
                descriptions[name] = fields[1]
    if not sets:
        raise ValueError("GMT 与背景没有交集，请核对物种和 ID")
    return sets, descriptions


def ora(hits, background, sets, name="候选"):
    if not hits or not hits < background:
        raise ValueError(f"{name} 须为背景的非空真子集，背景外有 {len(hits - background)} 个 ID。请核对物种和 ID")
    results = []
    for name, eligible in sets.items():
        overlap = hits & eligible
        p = upper_tail(len(background), len(eligible), len(hits), len(overlap))
        results.append(dict(term=name, members=len(eligible), hits=len(overlap),
                            genes=sorted(overlap), p=p))
    # Apply BH before filtering out zero overlaps or shortening the display.
    results.sort(key=lambda row: row["p"])
    adjusted = 1.0
    for rank in range(len(results), 0, -1):
        row = results[rank - 1]
        adjusted = min(adjusted, row["p"] * len(results) / rank)
        row["p_bh"] = adjusted
    return results


def enrich(hits, background, gmt, species, limit):
    if limit < 1:
        raise ValueError("展示上限应为正整数")
    sets, _ = read_gmt(gmt, background)
    covered = set().union(*sets.values())
    results = ora(hits, background, sets)
    return dict(species_declared=species, gmt=gmt.name, background=len(background),
                hits=len(hits), annotated_background=len(covered), annotated_hits=len(hits & covered),
                tests=len(results), method="one-sided hypergeometric, BH within this GMT",
                preview_limit=limit, terms=results)
