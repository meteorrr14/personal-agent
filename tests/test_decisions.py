"""Check the analytical two-step task and paired research-assistant outcomes."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from agent_eval import compare
from reading_policy import learn, value


class ReadingTask(unittest.TestCase):
    def test_continuation_and_deployment_are_different_questions(self):
        self.assertAlmostEqual(value(1, 0, 0.2, 0.9), 0.7)
        self.assertAlmostEqual(value(1, 0, 0.2, 0.9, 0.2), 0.528)
        self.assertAlmostEqual(value(0, 0, 0.2, 0.9, 0.2), 0.592)
        q, s = learn("q"), learn("sarsa")
        self.assertAlmostEqual(q["q_read"], 0.7, delta=0.005)
        self.assertAlmostEqual(s["q_read"], 0.52, delta=0.06)
        self.assertGreater(q["greedy"], s["greedy"])
        self.assertLess(q["exploring"], s["exploring"])

    def test_price_changes_the_action(self):
        for method in ("q", "sarsa"):
            self.assertEqual(learn(method, cost=0.35)["action"], "submit")
            self.assertEqual(learn(method, cost=0.05)["action"], "read")
            self.assertIsNone(learn(method, epsilon=0)["q_read"])

    def test_manual_review_separates_failure_from_stopping(self):
        def task(name, expected, before, after):
            return dict(task=name, answerable=expected, baseline=before, trial=after,
                        baseline_calls="2", trial_calls="3")
        rows = [task("count", "yes", "supported", "abstain"),
                task("source", "no", "wrong", "abstain"),
                task("missing", "no", "abstain", "error")]
        result = compare(rows)
        self.assertEqual(result["totals"], {"answerable": 1, "unanswerable": 2})
        self.assertEqual(result["gained"], ["source"])
        self.assertEqual(result["lost"], ["count", "missing"])
        self.assertEqual(result["baseline"]["overclaimed"], 1)
        self.assertEqual(result["trial"], dict(supported=0, stopped=1, overclaimed=0, errors=1, calls=9))
        for bad in [rows + rows[:1], [task("x", "no", "supported", "error")],
                    [task("y", "yes", "wrong", "")]]:
            with self.assertRaises(ValueError):
                compare(bad)


if __name__ == "__main__":
    unittest.main()
