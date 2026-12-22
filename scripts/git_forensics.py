#!/usr/bin/env python3
"""按文件或全仓统计 Git 共改。只报告观察期内的记录。"""

import argparse
from collections import Counter, defaultdict
from heapq import nlargest
import json
from pathlib import Path
import subprocess


def git(repo, *args):
    try:
        return subprocess.check_output(
            ["git", "-C", repo, "--literal-pathspecs", *args], encoding="utf-8"
        )
    except FileNotFoundError:
        raise SystemExit("找不到 Git") from None
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from None


def history(repo, days, target):
    # --full-diff 保留改动目标文件的提交中同时改动的其他文件。
    paths = ["--", target] if target else []
    log = git(repo, "log", f"--since={days}.days.ago", "--full-diff",
              "--format=%x1e%cs%x00%an", "--name-only", "-z", *paths)
    for record in log.split("\x1e")[1:]:
        date, author, names = record.split("\0", 2)
        files = names.removeprefix("\n").rstrip("\0").split("\0") if names else []
        yield date, author, files


def focused_changes(commits, target, threshold, top):
    authors, changes = Counter(), Counter()
    last = None
    for date, author, files in commits:
        authors[author] += 1
        last = max(last or date, date)
        changes.update(files)
    changes.pop(target, None)
    total = authors.total()
    rows = (
        dict(file=name, co_change_count=n, denominator=total, frequency=n / total)
        for name, n in changes.items() if n / total >= threshold
    )
    return dict(target_file=target, total_commits_modifying_target=total,
                last_modified_date=last, primary_authors=[a for a, _ in authors.most_common(5)],
                co_changed_files=nlargest(top, rows, key=lambda r: r["co_change_count"]))


def global_changes(commits, threshold, top):
    # 大批量提交可产生海量文件对。每次只统计一个文件的共改对象。
    by_file = defaultdict(list)
    total = 0
    for _, _, files in commits:
        total += 1
        for path in files:
            by_file[path].append(files)

    def pairs():
        for a, records in by_file.items():
            counts = Counter(b for files in records for b in files if b > a)
            for b, n in counts.items():
                denominator = max(len(records), len(by_file[b]))
                if n / denominator >= threshold:
                    yield dict(file_a=a, file_b=b, co_change_count=n,
                               denominator=denominator, frequency=n / denominator)

    return dict(analysis_type="global", total_commits_analyzed=total,
                total_files_analyzed=len(by_file),
                high_coupling_pairs=nlargest(top, pairs(), key=lambda p: p["co_change_count"]))


def markdown(result):
    target = result.get("target_file")
    count = result["total_commits_modifying_target"] if target else result["total_commits_analyzed"]
    scope = f"目标文件 `{target}`" if target else "全仓"
    shallow = "（浅克隆，仅含本地可见历史）" if result["metadata"]["is_shallow_clone"] else ""
    lines = ["# Git 共改记录", "",
             f"近 {result['analysis_period_days']} 天，{scope}共 {count} 次提交{shallow}。", "",
             "| 文件 | 共改次数 | 分母 | 频率 |", "| --- | ---: | ---: | ---: |"]
    rows = result["co_changed_files"] if target else result["high_coupling_pairs"]
    for row in rows:
        files = row["file"] if target else f"{row['file_a']}` 与 `{row['file_b']}"
        lines.append(f"| `{files}` | {row['co_change_count']} | {row['denominator']} | {row['frequency']:.2%} |")
    if not rows:
        lines.extend(["", "没有符合筛选条件的共改记录。"])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", default=".", help="Git 仓库根目录")
    parser.add_argument("--focus", "--entry", help="相对仓库根目录的文件路径，省略时统计全仓")
    parser.add_argument("--days", type=int, default=180, help="观察天数，默认 180")
    parser.add_argument("--threshold", type=float, help="最低频率，单文件默认 0，全仓默认 0.3")
    parser.add_argument("--top", type=int, default=20, help="按共改次数取前 N 条，默认 20")
    parser.add_argument("--format", choices=["json", "markdown"], default="json")
    parser.add_argument("--output", "-o", type=Path)
    args = parser.parse_args()
    target = None
    if args.focus:
        path = Path(args.focus)
        if path.is_absolute():
            path = path.relative_to(Path(args.repo).resolve())
        target = path.as_posix()
    threshold = args.threshold if args.threshold is not None else (0 if target else 0.3)
    commits = history(args.repo, args.days, target)
    if target:
        result = focused_changes(commits, target, threshold, args.top)
    else:
        result = global_changes(commits, threshold, args.top)
    result["analysis_period_days"] = args.days
    result["metadata"] = {
        "is_shallow_clone": git(args.repo, "rev-parse", "--is-shallow-repository").strip() == "true",
        "total_repo_commits": int(git(args.repo, "rev-list", "--count", "HEAD")),
    }
    text = markdown(result) if args.format == "markdown" else json.dumps(result, indent=2, ensure_ascii=False)
    if args.output:
        args.output.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
