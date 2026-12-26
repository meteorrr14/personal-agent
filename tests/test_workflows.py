"""Exercise the local links and the README tables used by the weekly check."""
from pathlib import Path
import re
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import check_upstreams as upstreams


class Workflows(unittest.TestCase):
    def test_local_links_open_files_and_sections(self):
        docs = {p: p.read_text(encoding="utf-8") for p in
                [*ROOT.glob("*.md"), *ROOT.glob("references/*.md")]}
        headings = {p: {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-")
                        for h in re.findall(r"^#+ (.+)$", body, re.M)}
                    for p, body in docs.items()}
        for doc, body in docs.items():
            for link in re.findall(r"\]\(([^)]+)\)", body):
                if "://" in link:
                    continue
                name, _, section = link.partition("#")
                target = (doc.parent / name).resolve() if name else doc
                with self.subTest(doc=doc.name, link=link):
                    self.assertTrue(target.is_file())
                    if section:
                        self.assertIn(section, headings[target])

    def test_source_tables_do_not_depend_on_heading_text(self):
        before = dict(upstreams.sources())
        self.assertEqual(before["cursor/plugins"], "pstack")
        self.assertEqual(before["wrong-nebula/sculta"], "正式版")
        self.assertEqual(before["satijalab/seurat"], "vignettes")
        renamed = re.sub(r"^#+ .+$", "## New heading", upstreams.README.read_text(encoding="utf-8"), flags=re.M)
        with patch.object(upstreams, "README") as readme:
            readme.read_text.return_value = renamed
            self.assertEqual(dict(upstreams.sources()), before)

    def test_bad_source_leaves_other_repositories_available(self):
        with patch.object(upstreams, "README") as readme:
            readme.read_text.return_value = """| 来源 | 用途 | 实际接入 | 周检范围 |
| --- | --- | --- | --- |
| [Site](https://example.org) | Test | Test | 默认分支 |
| [Tool](https://github.com/org/tool) | Test | Test | 默认分支 |
"""
            bad, valid, *_ = upstreams.sources()
            with self.assertRaisesRegex(ValueError, "周检范围"):
                upstreams.latest(*bad)
            self.assertEqual(valid, ("org/tool", "默认分支"))
