"""Compare two reviewed workflows on the same set of questions, including failures."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
import json


def compare(rows):
    """Read paired judgments, not generated text. One row per unique task."""
    counts = Counter()
    stats = {"baseline": Counter(), "trial": Counter()}
    gained, lost, seen = [], [], set()
    for row in rows:
        task = row["task"].strip()
        if not task or task in seen:
            raise ValueError(f"Expected one pair per task: {task!r}")
        seen.add(task)
        if row["answerable"] not in ("yes", "no"):
            raise ValueError(f"{task}: answerable must be yes or no")
        can_answer = row["answerable"] == "yes"
        counts["answerable" if can_answer else "unanswerable"] += 1
        passed = {}
        for which, tally in stats.items():
            verdict = row[which]
            if verdict not in ("supported", "wrong", "abstain", "error"):
                raise ValueError(f"{task}: missing or unrecognized verdict for {which}")
            if not can_answer and verdict == "supported":
                raise ValueError(f"{task}: review answerability against the source")
            calls = int(row[which + "_calls"])
            if calls < 0:
                raise ValueError(f"{task}: negative call count")
            tally["calls"] += calls
            if verdict == "error":
                tally["errors"] += 1
            elif can_answer and verdict == "supported":
                tally["supported"] += 1
            elif not can_answer:
                tally["stopped" if verdict == "abstain" else "overclaimed"] += 1
            passed[which] = verdict == ("supported" if can_answer else "abstain")
        if passed["trial"] != passed["baseline"]:
            (gained if passed["trial"] else lost).append(task)
    if not seen:
        raise ValueError("No paired questions")
    totals = {k: counts[k] for k in ("answerable", "unanswerable")}
    keys = ("supported", "stopped", "overclaimed", "errors", "calls")
    results = {name: {k: tally[k] for k in keys} for name, tally in stats.items()}
    return dict(totals=totals, **results, gained=gained, lost=lost)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("csv", help="Paired, manually reviewed questions in UTF-8")
    with open(parser.parse_args().csv, encoding="utf-8-sig", newline="") as stream:
        print(json.dumps(compare(DictReader(stream)), indent=2, ensure_ascii=False))
