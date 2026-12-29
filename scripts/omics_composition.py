"""Describe one or all cell types within a declared parent, by observed sample.

One row per cell in a TSV. Supply all cells in the comparable parent population,
including non-target and explicitly unassigned labels. No significance testing.
"""
import argparse
import csv
from collections import Counter
from pathlib import Path


def summarize(stream, by, label, target=None):
    """Count one or all observed labels. Never impute missing samples."""
    columns = ["cell_id", *by, label]
    if not by or len(set(columns)) != len(columns) or {"target", "n_target", "n_parent", "fraction"}.intersection(by):
        raise ValueError("请指定独立的分组和类型列，避开 cell_id 和结果列名")
    rows = csv.DictReader(stream, delimiter="\t")
    if any((rows.fieldnames or []).count(c) != 1 for c in columns):
        raise ValueError("缺列或列名重复，请检查 " + ", ".join(columns))
    seen, total, hits = set(), Counter(), Counter()
    types = {}
    for row in rows:
        if any(not (row[c] or "").strip() for c in columns):
            raise ValueError(f"第 {rows.line_num} 行缺少细胞键、分组或类型，请显式标明未定类型")
        if row["cell_id"] in seen:
            raise ValueError("细胞键重复，请先核对文库和条码")
        seen.add(row["cell_id"])
        key = tuple(row[c].strip() for c in by)
        total[key] += 1
        if target is None or row[label] == target:
            types[row[label]] = None
            hits[key, row[label]] += 1
    if not hits:
        raise ValueError("整表未见目标，请核对细胞类型名称和输入范围")
    return [{**dict(zip(by, key)), "target": cell_type, "n_target": hits[key, cell_type],
             "n_parent": n, "fraction": hits[key, cell_type] / n}
            for key, n in total.items() for cell_type in types]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--by", nargs="+", required=True, help="Sample ID and optional strata such as visit")
    parser.add_argument("--type", required=True, help="Cell label column")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--target", help="One exact cell label")
    mode.add_argument("--all-types", action="store_true", help="All observed labels for each observed sample")
    parser.add_argument("--out", type=Path, required=True, help="New TSV file")
    parser.add_argument("--plot", type=Path, help="New SVG file")
    args = parser.parse_args()
    if args.plot and (args.plot == args.out or args.plot.exists()):
        parser.error("请给图指定独立的新路径")
    try:
        with args.input.open(encoding="utf-8-sig", newline="") as source:
            rows = summarize(source, args.by, args.type, args.target)
        with args.out.open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        if args.plot:
            with args.plot.open("x", encoding="utf-8") as out:
                from scripts.figure_diagnostics import composition
                composition(rows, args.by, out)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    main()
