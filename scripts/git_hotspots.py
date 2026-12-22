#!/usr/bin/env python3
"""按历史修改次数与当前最大圈复杂度的乘积列出优先阅读的文件。"""

import argparse
from collections import Counter
from datetime import datetime
import json
from pathlib import Path
import subprocess
import sys

try:
    import lizard
except ImportError:
    raise SystemExit("请安装 lizard，或用 uv run --with lizard 运行此脚本。") from None


def analyze_hotspots(repo, days):
    try:
        log = subprocess.check_output(
            ["git", "-C", repo, "log", f"--since={days}.days.ago", "--name-only", "--format=", "-z"],
            encoding="utf-8",
        )
    except FileNotFoundError:
        raise SystemExit("找不到 Git") from None
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from None

    hotspots = []
    failures = []
    for name, count in Counter(filter(None, log.split("\0"))).items():
        path = repo / name
        if not path.is_file() or not lizard.get_reader_for(name):
            continue
        try:
            source = path.read_text(encoding="utf-8-sig")
            analysis = lizard.analyze_file.analyze_source_code(name, source)
        except (OSError, UnicodeError, IndexError, ValueError) as error:
            failures.append({"file": name, "error": str(error)})
            continue
        maximum = max((f.cyclomatic_complexity for f in analysis.function_list), default=0)
        hotspots.append(dict(file=name, churn=count, max_ccn=maximum,
                             nloc=analysis.nloc, debt_score=count * maximum))

    hotspots.sort(key=lambda row: row["debt_score"], reverse=True)
    return dict(analysis_date=datetime.now().isoformat(), period_days=days,
                total_files_analyzed=len(hotspots), hotspots=hotspots[:50],
                analysis_errors=failures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."), help="Git 仓库根目录")
    parser.add_argument("--days", type=int, default=180, help="观察天数，默认 180")
    parser.add_argument("--output", "-o", type=Path)
    args = parser.parse_args()
    result = analyze_hotspots(args.repo, args.days)
    if result["analysis_errors"]:
        print(f"有 {len(result['analysis_errors'])} 个文件未能分析，详见 analysis_errors。", file=sys.stderr)
    text = json.dumps(result, indent=2, ensure_ascii=False)
    if args.output:
        args.output.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
