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

    def test_only_linked_workflow_guides_are_added(self):
        skill = self.home / "SKILL.md"
        skill.write_text("[方法](references/stats.md#例题) [重复](references/stats.md)", encoding="utf-8")
        guides = self.home / "references"
        guides.mkdir()
        (guides / "private.md").write_text("统计", encoding="utf-8")
        stats = guides / "stats.md"
        stats.write_text("## 例题\n```r\n# 注释\n统计\n```\n" + "统计\n" * 6, encoding="utf-8")
        config = {"科研工作流": {"aliases": ["工作流"], "files": [str(skill)]},
                  "其他": {"files": [str(skill)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            self.assertEqual(len(memory.recall("其他")["sources"]), 1)
            sources = memory.recall("工作流", "统计")["sources"]
            self.assertEqual([s["path"] for s in sources], [str(skill), str(stats)])
            self.assertEqual(sources[1]["match_count"], 7)
            self.assertEqual(len(sources[1]["matches"]), 6)
            self.assertEqual(sources[1]["matches"][0], {"section": "例题", "line": 6, "text": "统计"})
            config["科研工作流"]["files"].append(str(stats))
            self.assertEqual(len(memory.recall("工作流")["sources"]), 2)
            config["科研工作流"]["files"].remove(str(skill))
            self.assertEqual(len(memory.recall("工作流")["sources"]), 1)

    def test_workflow_search_reaches_only_linked_procedures(self):
        skill = self.home / "SKILL.md"
        guides = self.home / "references"
        guides.mkdir()
        skill.write_text("[决策](references/analysis.md)", encoding="utf-8")
        (guides / "analysis.md").write_text(
            "[按样本](paired.md#配对) [同一步](paired.md) [库外](../project.md)", encoding="utf-8")
        paired = guides / "paired.md"
        paired.write_text("## 配对\n--paired", encoding="utf-8")
        (guides / "unlinked.md").write_text("--paired", encoding="utf-8")
        (self.home / "project.md").write_text("--paired", encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            self.assertEqual(len(memory.recall("科研工作流")["sources"]), 1)
            hits = memory.recall("科研工作流", "--paired")["sources"]
            self.assertEqual([s["path"] for s in hits], [str(skill), str(paired)])
            self.assertEqual(hits[1]["matches"][0]["section"], "配对")

    def test_same_topic_prefers_project_without_hiding_general_decision(self):
        local = memory.propose("甲", "版式", "保留原稿", "记录一", "A")
        memory.resolve(local["id"], "confirm")
        general = memory.propose("通用", "版式", "紧凑排版", "记录二", "B")
        memory.resolve(general["id"], "confirm")
        memory.propose("甲", "版式", "新候选", "记录三", "A")
        self.assertEqual([r["project"] for r in memory.recall("甲")["confirmed"]], ["甲", "通用"])
        self.assertEqual(memory.recall("乙")["confirmed"], memory.recall()["confirmed"])
        self.assertEqual(memory.recall("甲", "紧凑")["confirmed"][0]["id"], general["id"])

    def add_alias(self):
        config = memory.projects()
        config["甲"]["aliases"].append("旧名")
        (self.home / "sources.json").write_text(json.dumps(config), encoding="utf-8")

    def test_alias_added_after_confirmation(self):
        old = memory.propose("旧名", "范围", "原样本", "记录一", "A")
        memory.resolve(old["id"], "confirm")
        self.add_alias()
        self.assertEqual(memory.recall()["projects"], ["甲"])
        self.assertEqual(memory.recall("甲")["confirmed"][0]["id"], old["id"])
        self.assertEqual(memory.propose("甲", "范围", "原样本", "记录一", "B")["id"], old["id"])
        new = memory.propose("甲", "范围", "全部样本", "记录二", "B")
        self.assertEqual(memory.review()[0]["current_id"], old["id"])
        current = memory.resolve(new["id"], "confirm")
        self.assertEqual(current["replaces"], old["id"])
        self.assertEqual(memory.recall("project a")["confirmed"], [current])

    def test_alias_conflict_preserves_both_decisions(self):
        for name in ("甲", "旧名"):
            row = memory.propose(name, "分组", name, name, "A")
            memory.resolve(row["id"], "confirm")
        self.add_alias()
        new = memory.propose("甲", "分组", "待确认", "记录", "B")
        self.assertEqual({r["current_project"] for r in memory.review()}, {"甲", "旧名"})
        with self.assertRaisesRegex(ValueError, "多条同主题决定"):
            memory.resolve(new["id"], "confirm")
        self.assertEqual({r["project"] for r in memory.recall("甲")["confirmed"]}, {"甲", "旧名"})
