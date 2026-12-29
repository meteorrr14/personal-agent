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

    def test_project_can_consult_methods_without_inheriting_another_projects_decisions(self):
        skill = self.home / "SKILL.md"
        skill.write_text("[统计](references/stats.md)", encoding="utf-8")
        for folder in ("references", "scripts", "课程", "日记"):
            (self.home / folder).mkdir()
        guide = self.home / "references/stats.md"
        guide.write_text("## 设计\n算变化量之差", encoding="utf-8")
        code = self.home / "scripts/changes.py"
        code.write_text("def delta(x):\n    # 变化量之差\n    return x\n", encoding="utf-8")
        note = self.home / "课程/纵向.md"
        note.write_text("## 变化量之差\n一人两次", encoding="utf-8")
        private = self.home / "日记/日常.md"
        private.write_text("变化量之差", encoding="utf-8")
        self.source.write_text("变化量之差采用 A 减 B", encoding="utf-8")
        config = memory.projects()
        config["甲"]["library"] = "科研工作流"
        config["科研工作流"] = {"files": [str(skill), str(private)],
                               "knowledge": [str(note.parent)]}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            for project in ("科研工作流", "甲", "乙"):
                d = memory.propose(project, "效应", "变化量之差", "已确认的口径", "A")
                memory.resolve(d["id"], "confirm")
            memory.propose("甲", "效应", "变化量之差换方向", "待确认", "B")
            self.assertEqual([v["path"] for v in memory.recall("甲")["sources"]], [str(self.source)])
            data = memory.recall("Project A", "变化量之差")
            self.assertEqual([r["project"] for r in data["confirmed"]], ["甲"])
            hits = {s["kind"]:s for s in data["sources"] if s["match_count"]}
            self.assertEqual({k:Path(v["path"]) for k,v in hits.items()},
                             dict(project=self.source, guide=guide, code=code, knowledge=note))
            self.assertEqual(hits["code"]["matches"][0]["section"], "delta")
            self.assertEqual(hits["knowledge"]["matches"][0]["line"], 1)
            self.assertNotIn(str(private), [s["path"] for s in data["sources"]])
            self.assertFalse(memory.recall("乙", "变化量之差")["sources"])
            note.write_text("## 纵向资料\n随访缺失", encoding="utf-8")
            result = memory.recall("甲", "随访缺失")
            self.assertEqual([s["path"] for s in result["sources"] if s["match_count"]], [str(note)])
            self.assertFalse(memory.recall("甲", "变化量之差")["library"]["knowledge"])

    def test_common_keyword_keeps_relevant_chapter_and_reports_overflow(self):
        skill = self.home / "SKILL.md"
        skill.write_text("样本", encoding="utf-8")
        notes = self.home / "原理"
        notes.mkdir()
        for n in range(7):
            (notes / f"{n}.md").write_text("## 样本量\n来自同一个样本", encoding="utf-8")
        topic = notes / "配对.md"
        topic.write_text("## 样本\n比较分母", encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)], "knowledge": [str(notes)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            data = memory.recall("科研工作流", "样本")
            self.assertEqual(data["library"]["knowledge"], 8)
            shown = [s for s in data["sources"] if s["kind"] == "knowledge"]
            self.assertEqual(shown[0]["path"], str(topic))
            self.assertLess(len(shown), 8)

    def test_short_queries_find_research_terms_and_skip_word_fragments(self):
        self.source.write_text("raise pair external gov Segoe Nutrimouse NEUTRAL depth CSV_OR_TSV example.ai/\n"
                               "在AI4S中用QuickGO、scRNA-seq和3′UTR\n"
                               "人工智能 Gene Ontology mRNA RNAseq DESeq2\n"
                               "R 里算 OR 与 P 值\n"
                               "if x or y: r'raw'\n", encoding="utf-8")
        for word, lines in {"AI": [2, 3], "go": [2, 3], "RNA": [2, 3], "UTR": [2],
                            "DE": [3], "R": [4], "OR": [4], "AI4S": [2]}.items():
            with self.subTest(word=word):
                item = memory.recall("甲", word)["sources"][0]
                self.assertEqual([h["line"] for h in item["matches"]], lines)
        for topic in ("raise", "AI4S"):
            proposal = memory.propose("甲", topic, "示例", "来源", "A")
            memory.resolve(proposal["id"], "confirm")
        self.assertEqual([r["topic"] for r in memory.recall("甲", "AI")["confirmed"]], ["AI4S"])
        self.assertEqual(len(memory.recall("甲")["confirmed"]), 2)

    def test_common_search_phrases_reach_the_same_material(self):
        self.source.write_text("单细胞 QC\n单细胞质控\n同一标本跨批重测\n"
                               "差异表达\nPyDESeq2\ndefine\n基因组图谱\n", encoding="utf-8")
        for query, lines in [("单细胞QC", [1, 2]), ("单细胞  QC", [1, 2]), ("单细胞质控", [1, 2]),
                             ("同一标本跨批次重测", [3]), ("换批复测", [3]),
                             ("差异表达", [4, 5]), ("DE", [4, 5]), ("组图", [])]:
            with self.subTest(query=query):
                hit = memory.recall("甲", query)["sources"][0]
                self.assertEqual([h["line"] for h in hit["matches"]], lines)

    def test_module_stem_reaches_implementation_ahead_of_importers(self):
        skill = self.home / "SKILL.md"
        skill.write_text("方法", encoding="utf-8")
        scripts = self.home / "scripts"
        scripts.mkdir()
        impl = scripts / "model_eval.py"
        impl.write_text("def donor_folds(): pass", encoding="utf-8")
        for i in range(4):
            (scripts / f"caller{i}.py").write_text("from scripts.model_eval import donor_folds", encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            for word in ("model_eval", "model_eval.py"):
                data = memory.recall("科研工作流", word)
                found = next(s for s in data["sources"] if s["kind"] == "code")
                self.assertEqual(found["path"], str(impl))
                self.assertEqual(found["matches"][0]["filename"], impl.name)

    def test_explicit_method_link_beats_incidental_mentions(self):
        skill = self.home / "SKILL.md"
        refs = self.home / "references"
        refs.mkdir()
        links = ["[空液滴与环境 RNA](references/qc.md#条码判定)"]
        for i in range(4):
            links.append(f"[其他{i}](references/other{i}.md)")
            (refs / f"other{i}.md").write_text("举例提到空液滴\n"*4, encoding="utf-8")
        skill.write_text(" ".join(links), encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            for body in ["## 条码判定\n看全条码", "## 条码判定\n检查空液滴"]:
                (refs / "qc.md").write_text(body, encoding="utf-8")
                data = memory.recall("科研工作流", "空液滴")
                shown = [Path(s["path"]).name for s in data["sources"] if s["kind"] == "guide"]
                self.assertIn("qc.md", shown)
                self.assertLessEqual(len(shown), 3)

    def test_unavailable_library_is_distinct_from_a_valid_empty_search(self):
        skill = self.home / "SKILL.md"
        skill.write_text("方法", encoding="utf-8")
        config = memory.projects()
        config["甲"]["library"] = "科研工作流"
        config["科研工作流"] = {"files": [str(self.home / "old" / "SKILL.md")]}
        self.source.write_text("项目决定", encoding="utf-8")
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            row = memory.propose("甲", "条件", "按人分组", "样本表", "A")
            memory.resolve(row["id"], "confirm")
            data = memory.recall("甲", "项目决定")
            self.assertNotIn("library", data)
            self.assertIn("SKILL.md", data["notice"])
            self.assertIn("筛掉了 1 条", data["notice"])
            self.assertEqual(data["sources"][0]["match_count"], 1)
            (self.home / "sub").mkdir()
            config["科研工作流"]["files"] = [str(self.home / "sub" / ".." / "SKILL.md")]
            self.assertEqual(memory.recall("甲", "无此关键词")["library"],
                             {"guide": 0, "knowledge": 0, "code": 0})

    def test_topic_heading_survives_later_mentions_and_display_limit(self):
        skill = self.home / "SKILL.md"
        skill.write_text("索引", encoding="utf-8")
        notes = self.home / "notes"
        notes.mkdir()
        for n in range(4):
            (notes / f"{n}.md").write_text("## PCA 示例\nPCA\n", encoding="utf-8")
        topic = notes / "降维.md"
        topic.write_text("## PCA\n## 其他\n" + "PCA\n"*9, encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)], "knowledge": [str(notes)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            data = memory.recall("科研工作流", "PCA")
            item = next(s for s in data["sources"] if s["kind"] == "knowledge")
            self.assertEqual((item["path"], item["match_count"]), (str(topic), 10))
            self.assertEqual(item["matches"][0]["line"], 1)
            self.assertEqual(len(item["matches"]), 2)

    def test_natural_phrase_reaches_its_links_only_one_step(self):
        skill = self.home / "SKILL.md"
        skill.write_text("[入口](references/draw.md)", encoding="utf-8")
        for folder in ("references", "scripts"):
            (self.home / folder).mkdir()
        guide = self.home / "references/draw.md"
        guide.write_text("## 多面板\n[示例](../scripts/draw.py) [方法](data.md#复算)\n"
                         "## 基因组图谱\n[其余](../scripts/other.py)\n"
                         "## 同样本跨批重测\n[重测](../scripts/repeat.py)", encoding="utf-8")
        (guide.parent / "data.md").write_text("## 复算\n[其他](../scripts/other.py)", encoding="utf-8")
        for script in ("draw", "other", "repeat"):
            (self.home / f"scripts/{script}.py").write_text("pass", encoding="utf-8")
        config = {"科研工作流": {"files": [str(skill)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            for term, expected in [("组图", {"data.md", "draw.py"}), ("跨批次重测", {"repeat.py"}),
                                   ("跨批复测", {"repeat.py"})]:
                result = memory.recall("科研工作流", term)
                self.assertEqual({Path(s["path"]).name for s in result["sources"] if "via" in s}, expected)

    def test_chinese_section_locates_linked_implementation_without_executing_it(self):
        skill = self.home / "SKILL.md"
        skill.write_text("[预测](references/eval.md)", encoding="utf-8")
        for folder in ("references", "scripts", "notes"):
            (self.home / folder).mkdir()
        guide = self.home / "references/eval.md"
        guide.write_text("## 供者分折\n[实现](../scripts/model.py)\n## 排名\n[别项](../scripts/rank.py)",
                         encoding="utf-8")
        code = self.home / "scripts/model.py"
        code.write_text("raise Exception('never import to search')", encoding="utf-8")
        (self.home / "scripts/rank.py").write_text("def top(): pass", encoding="utf-8")
        note = self.home / "notes/例题.md"
        note.write_text("## 同一个人能拆开吗\n[方法](file:///C:/local/personal-agent/references/eval.md)\n"
                        "[未知](../scripts/missing.py)\n## 索引\n[名次](../scripts/rank.py)。也可以查供者分折。",
                        encoding="utf-8")
        config = {"科研工作流":{"files":[str(skill)], "knowledge":[str(note.parent)]}}
        with patch.object(memory, "SKILL", skill), patch.object(memory, "projects", return_value=config):
            result = memory.recall("科研工作流", "供者分折")
            tools = [s for s in result["sources"] if s["kind"] == "code"]
            self.assertEqual([s["path"] for s in tools], [str(code)])
            self.assertEqual(tools[0]["via"], {"path":str(guide), "line":2})
            self.assertEqual(tools[0]["match_count"], 0)
            result = memory.recall("科研工作流", "同一个人能拆开吗")
            self.assertEqual([s["path"] for s in result["sources"] if "via" in s], [str(guide)])
            self.assertFalse(any("missing.py" in s["path"] for s in result["sources"]))
            by_name = memory.recall("科研工作流", "model.py")
            script = next(s for s in by_name["sources"] if s["kind"] == "code")
            self.assertEqual(script["matches"][0]["text"], code.read_text(encoding="utf-8"))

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

    def test_ambiguous_alias_cannot_choose_a_project_by_file_order(self):
        cfg = {"甲":{"aliases":["Lab"]}, "乙":{"aliases":["lab"]}}
        for catalog in [cfg, dict(reversed(list(cfg.items())))]:
            with patch.object(memory, "projects", return_value=catalog):
                with self.assertRaisesRegex(ValueError, "别名"):
                    memory.recall("LAB")
                with self.assertRaisesRegex(ValueError, "别名"):
                    memory.propose("lab", "样本", "按个体", "记录", "A")
                self.assertEqual(memory.recall("甲")["project"], "甲")
                self.assertEqual(memory.review(), [])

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
