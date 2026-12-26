import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from scripts import shared_memory as memory


class Handoff(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.home = Path(directory.name)
        self.enterContext(patch.object(memory, "HOME", self.home))
        self.source = self.home / "progress.txt"
        catalog = {"甲": {"aliases": ["Project A"], "files": [str(self.source)]}}
        (self.home / "sources.json").write_text(json.dumps(catalog), encoding="utf-8")

    def test_handoff_and_replacement(self):
        first = memory.propose("甲", "范围", "旧决定", "记录一", "A")
        memory.resolve(first["id"], "confirm")
        new = memory.propose("Project A", "范围", "新决定", "记录二", "B")
        same = memory.propose("甲", "范围", "新决定", "记录二", "C")
        self.assertEqual(new["id"], same["id"])
        candidate = memory.review()[0]
        self.assertEqual(candidate["current_id"], first["id"])
        self.assertEqual((candidate["current_source"], candidate["source"]), ("记录一", "记录二"))
        memory.resolve(new["id"], "reported")
        self.assertEqual([r["state"] for r in memory.review()], ["reported"])
        self.assertEqual(memory.recall("甲")["confirmed"][0]["summary"], "旧决定")
        current = memory.resolve(new["id"], "confirm")
        self.assertEqual(current["replaces"], first["id"])
        self.assertEqual(memory.recall("project a")["confirmed"], [current])
        self.assertFalse(memory.recall("乙")["confirmed"])
        self.assertFalse(memory.review())

    def test_scope_and_live_source(self):
        self.source.write_text("上期计划\n本期结果", encoding="utf-8")
        self.assertEqual(memory.recall("甲", "结果")["sources"][0]["matches"][0]["line"], 2)
        self.assertFalse(memory.recall("乙", "结果")["sources"])
        entry = memory.propose("通用", "语言", "简体中文", "用户要求", "A")
        memory.resolve(entry["id"], "confirm")
        self.assertEqual(memory.recall("乙")["confirmed"][0]["summary"], "简体中文")
        filtered = memory.recall("甲", "结果")
        self.assertFalse(filtered["confirmed"])
        self.assertIn("1 条已确认决定", filtered["notice"])
        self.assertNotIn("notice", memory.recall("甲", "中文"))
        memory.resolve(entry["id"], "retire")
        self.assertFalse(memory.recall("甲")["confirmed"])
