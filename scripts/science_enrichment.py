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
    results, covered, names = [], set(), set()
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


def plot(result, path):
    """Observed and expected overlap use the same background as the test."""
    from html import escape

    rows = result["terms"]
    left = max([220] + [len(row["term"].encode("utf-8")) * 9 + 24 for row in rows])
    width, height = left + 600, 155 + 34 * len(rows)
    with path.open("x", encoding="utf-8") as f:
        def emit(line):
            print(line, file=f)

        emit(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}" font-family="Segoe UI,Microsoft YaHei,sans-serif" '
             'font-size="13" fill="#193446"><rect width="100%" height="100%" fill="white"/>')
        emit(f'<text x="16" y="28" font-size="18">候选集富集 · {escape(result["gmt"])}</text>')
        emit(f'<text x="16" y="54">候选 {result["hits"]} / 背景 {result["background"]}　'
             f'校正 {result["tests"]} 项，展示 {len(rows)} 项　条形为命中数，竖线为背景期望</text>')
        if not rows:
            emit('<text x="16" y="101">候选与所检验集合无交集，请核对注释覆盖。</text>')
        else:
            expected = [row["members"] * result["hits"] / result["background"] for row in rows]
            scale = 305 / max(max(expected), max(row["hits"] for row in rows))
            emit(f'<text x="{left+330}" y="85">命中 / 集合</text><text x="{left+432}" y="85">期望</text>'
                 f'<text x="{left+515}" y="85">BH 校正 P</text>')
            for i, (row, mean) in enumerate(zip(rows, expected)):
                y = 112 + 34 * i
                x = left + mean * scale
                emit(f'<text x="16" y="{y}">{escape(row["term"])}</text>'
                     f'<rect x="{left}" y="{y-11}" width="{row["hits"]*scale:.3f}" height="12" fill="#4e9998"/>'
                     f'<path d="M{x:.3f} {y-15} v20" stroke="#162e43" stroke-width="2"/>'
                     f'<text x="{left+330}" y="{y}">{row["hits"]} / {row["members"]}</text>'
                     f'<text x="{left+432}" y="{y}">{mean:.3g}</text>'
                     f'<text x="{left+515}" y="{y}">{row["p_bh"]:.3g}</text>')
        emit("</svg>")
