import unittest

from scripts.slurm_accounting import summarize


class Accounting(unittest.TestCase):
    def test_array_steps_do_not_inflate_counts(self):
        report = summarize([
            "123_1.batch|COMPLETED|0:0|",
            "123_1|COMPLETED|0:0|0:0",
            "123_1.extern|COMPLETED|0:0|",
            "123_2|RUNNING|0:0|0:0",
            "123_3|PENDING|0:0|",
        ], ["123_1", "123_2", "123_4"])
        self.assertEqual((report["observed"], report["completed"]), (3, 1))
        self.assertEqual(set(report["in_progress"]), {"123_2", "123_3"})
        self.assertEqual(report["missing"], ["123_4"])
        self.assertEqual(report["unexpected"], ["123_3"])

    def test_zero_exit_can_hide_failed_steps_or_missing_parents(self):
        report = summarize([
            "81|COMPLETED|0:0|0:0",
            "81.0|OUT_OF_MEMORY|0:9|",
            "82|COMPLETED|0:0|1:0",
            "83.batch|COMPLETED|0:0|",
            "84|CANCELLED by 1|0:0|",
            "85|COMPLETED||",
        ])
        self.assertEqual(report["completed"], 0)
        self.assertEqual(len(report["inspect"]), 5)
        self.assertIn("81.0 OUT_OF_MEMORY", report["inspect"]["81"][0])
        self.assertEqual(summarize([], ["85"])["missing"], ["85"])
