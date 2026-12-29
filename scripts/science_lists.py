"""Local gene lists, their exact overlaps and transparent ranking of aligned evidence."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


def _read_table(path):
    return pd.read_csv(path, sep="\t" if Path(path).suffix.lower() == ".tsv" else ",",
                       dtype=str, keep_default_na=False)


def _numeric(column):
    return pd.to_numeric(column.str.strip().replace(["", "NA", "N/A", "NaN", "nan", "NAN"], np.nan))


def _eligible(effect, adjusted):
    if not adjusted.dropna().between(0, 1).all():
        raise ValueError("需使用 0 到 1 之间的校正 P 值")
    return np.isfinite(effect) & np.isfinite(adjusted)


def candidates(results, gene, effect, adjusted, out, *, max_bh=.05, min_abs=0):
    """Start from the full tested table, after any assay-specific ID mapping."""
    if not 0 < max_bh <= 1 or not 0 <= min_abs < np.inf:
        raise ValueError("请核对校正阈值和最小绝对效应")
    df = _read_table(results)
    x = df[[gene, effect, adjusted]].copy()
    x.columns = ["gene", "effect", "adjusted"]
    x.gene = x.gene.str.strip()
    if x.gene.duplicated().any() or not x.gene.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*").all():
        raise ValueError("需要逐行唯一的已映射基因 ID，请先处理蛋白组、一对多映射或重复行")
    for k in ["adjusted", "effect"]:
        x[k] = _numeric(x[k])
    x["eligible"] = _eligible(x.effect, x.adjusted)
    take = x.eligible & (x.adjusted <= max_bh) & (x.effect.abs() >= min_abs)
    x["direction"] = np.select([take & (x.effect > 0), take & (x.effect < 0)], ["up", "down"], "")
    out.mkdir(parents=True, exist_ok=False)
    x.to_csv(out / "features.tsv", sep="\t", index=False)
    info = {"rows": len(x), "max_bh": max_bh, "min_abs": min_abs}
    for key in ("eligible", "up", "down"):
        rows = x.loc[x.eligible if key == "eligible" else x.direction == key, "gene"]
        if not rows.empty:
            rows.to_csv(out / f"{key}.txt", index=False, header=False)
        info[key] = len(rows)
    info.update(gene_col=gene, effect_col=effect, adjusted_col=adjusted)
    (out / "selection.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def overlap(groups, out):
    """Count each input ID once per list. Preserve exact combinations and pairwise intersections."""
    genes = sorted(set().union(*groups.values()))
    frame = pd.DataFrame({"gene": genes})
    cols = []
    for name, hits in groups.items():
        cols.append("in_" + name)
        frame[cols[-1]] = frame.gene.isin(hits).astype(int)
    frame["n_lists"] = frame[cols].sum(axis=1)
    pairs = []
    for a, b in combinations(groups, 2):
        shared = groups[a] & groups[b]
        pairs.append([a, b, len(groups[a]), len(groups[b]), len(shared),
                      len(shared) / len(groups[a] | groups[b]), "|".join(sorted(shared))])
    out.mkdir(parents=True, exist_ok=False)
    frame.to_csv(out / "membership.tsv", index=False, sep="\t")
    frame.groupby(cols, sort=False).size().reset_index(name="count").to_csv(
        out / "patterns.tsv", sep="\t", index=False)
    pd.DataFrame(pairs, columns=["source", "target", "n_source", "n_target", "shared", "jaccard", "genes"]
                 ).to_csv(out / "pairs.tsv", sep="\t", index=False)
    (out / "union.txt").write_text("".join(g + "\n" for g in genes), encoding="utf-8")
    return dict(lists=len(groups), union=len(frame), intersection=int((frame.n_lists == len(groups)).sum()))


def rank_evidence(sources, out, *, genes=None):
    """Rank jointly measured, eligible genes. Keep excluded observations for review."""
    values, directions, used, excluded = {}, {}, set(), set()
    for name, path, field, direction in sources:
        key = (Path(path).resolve(), field)
        if key in used or name in values:
            raise ValueError("同一证据列只能用一次，来源名称须唯一")
        if direction not in ("high", "low"):
            raise ValueError("用 high 或 low 声明优先方向")
        data = _read_table(path)
        gene = next((col for col in ("gene", "gene_id") if col in data), None)
        if gene is None:
            raise ValueError(f"{name} 缺少 gene 或 gene_id，请先映射为基因或用 candidates --gene 指明列")
        data.index = data[gene].str.strip()
        if not data.index.is_unique or (data.index == "").any():
            raise ValueError(f"{name} 需要一行一个基因")
        if "eligible" in data:
            allowed = data.eligible.str.strip().str.lower().isin(["true", "1"])
            excluded.update(data.index[~allowed])
        # A finite fold change can survive independent filtering without an adjusted P.
        for effect, adjusted in [("log2FoldChange", "padj"), ("log_fc", "adj_p_value")]:
            if effect in data and adjusted in data:
                allowed = _eligible(_numeric(data[effect]), _numeric(data[adjusted]))
                excluded.update(data.index[~allowed])
        series = _numeric(data[field])
        values[name] = series.where(np.isfinite(series))
        directions[name] = direction
        used.add(key)
    if len(values) < 2:
        raise ValueError("多证据排序至少需要两个来源")
    table = pd.DataFrame(values).rename_axis("gene").sort_index()
    if genes is not None:
        table = table.reindex(sorted(set(genes)))
    ineligible = table.index.isin(excluded)
    common = table.loc[~ineligible].dropna()
    if len(common) < 2:
        raise ValueError("可入选且各来源都有测量的基因不足两个，先核对名单、ID 和覆盖")
    ranks = pd.DataFrame({k: common[k].rank(method="average", ascending=directions[k] == "low")
                          for k in table})
    combined = table.add_prefix("value_").join(ranks.add_prefix("rank_"))
    combined["n_sources"] = table.count(axis=1)
    combined["status"] = np.select([ineligible, table.index.isin(common.index)],
                                   ["ineligible", "ranked"], default="missing")
    combined["mean_rank"] = ranks.mean(axis=1)
    combined["priority"] = combined.mean_rank.rank(method="min").astype("Int64")
    out.mkdir(parents=True, exist_ok=False)
    combined.sort_values("mean_rank", kind="stable").to_csv(out / "ranking.tsv", sep="\t")
    pd.DataFrame(sources, columns=["source", "table", "field", "direction"]).to_csv(
        out / "sources.tsv", sep="\t", index=False)
    return dict(genes=len(table), ranked=len(common), ineligible=int(ineligible.sum()),
                incomplete=int((combined.status == "missing").sum()))
