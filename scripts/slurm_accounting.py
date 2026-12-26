"""Read sacct --array -nP -o JobID,State,ExitCode,DerivedExitCode from a file or stdin."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys


def summarize(lines, expected=()):
    groups = defaultdict(list)
    for line in lines:
        if not line.strip():
            continue
        job, state, code, derived = (v.strip() for v in line.split("|"))
        groups[job.split(".", 1)[0]].append((job, state, code, derived))

    completed, pending, inspect = [], {}, {}
    for root, rows in groups.items():
        parents = [r for r in rows if r[0] == root]
        issues = []
        if len(parents) != 1:
            issues.append(f"parent rows: {len(parents)}")
        for job, state, code, derived in rows:
            if state in {"PENDING", "RUNNING", "COMPLETING", "CONFIGURING", "SUSPENDED"}:
                continue
            if state != "COMPLETED" or code != "0:0" or derived not in ("", "0:0"):
                issues.append(f"{job} {state} exit={code} derived={derived}")
        if issues:
            inspect[root] = issues
        elif any(row[1] != "COMPLETED" for row in rows):
            pending[root] = {job: state for job, state, *_ in rows if state != "COMPLETED"}
        else:
            completed.append(root)
    result = dict(observed=len(groups), completed=len(completed), in_progress=pending, inspect=inspect)
    if expected:
        result["missing"] = sorted(set(expected) - groups.keys())
        result["unexpected"] = sorted(groups.keys() - set(expected))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accounting", nargs="?", type=Path, help="sacct output, default stdin")
    parser.add_argument("--expected", type=Path, help="One expected job or array task ID per line")
    args = parser.parse_args()
    lines = args.accounting.read_text(encoding="utf-8-sig").splitlines() if args.accounting else sys.stdin
    expected = args.expected.read_text(encoding="utf-8-sig").split() if args.expected else ()
    try:
        result = summarize(lines, expected)
    except ValueError:
        parser.error("Use sacct --array -nP -o JobID,State,ExitCode,DerivedExitCode")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
