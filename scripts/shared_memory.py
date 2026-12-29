"""Shared research decisions. The CLI and local MCP clients use the same SQLite file."""
import argparse
import json
import os
import re
import sqlite3
import sys
from contextlib import closing, contextmanager
from pathlib import Path


LOCAL = Path.home() / ("AppData/Local" if os.name == "nt" else ".local/share")
HOME = Path(os.environ.get("LOCALAPPDATA", LOCAL)) / "PersonalAgent"
GLOBAL = "通用"
SKILL = Path(__file__).resolve().parents[1] / "SKILL.md"


@contextmanager
def store(catalog=None):
    if catalog is None:
        catalog = projects()
    HOME.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(HOME / "shared.sqlite3")) as db, db:
        db.row_factory = sqlite3.Row
        # Resolve aliases added later without rewriting the original project name.
        db.create_function("project_key", 1, lambda name: canonical(name, catalog))
        db.execute("""CREATE TABLE IF NOT EXISTS decisions (
            id INTEGER PRIMARY KEY, project TEXT, topic TEXT, summary TEXT, source TEXT,
            author TEXT, state TEXT DEFAULT 'pending', created_utc TEXT DEFAULT CURRENT_TIMESTAMP,
            replaces INTEGER)""")
        yield db


def projects():
    file = HOME / "sources.json"
    return json.loads(file.read_text(encoding="utf-8-sig")) if file.exists() else {}


def canonical(name, catalog):
    name = name.strip() or GLOBAL
    matches = [key for key, entry in catalog.items()
               if any(name.casefold() == s.strip().casefold() for s in [key, *entry.get("aliases", [])])]
    if len(matches) > 1:
        raise ValueError(f"项目别名 {name} 同时指向 {'、'.join(matches)}，请使用唯一项目名或修正 sources.json")
    return matches[0] if matches else name


def workflow_sources(config):
    """Return the installed guides, runnable library and selected Obsidian chapters."""
    if not SKILL.is_file() or not any(Path(p).resolve() == SKILL for p in config.get("files", ())):
        return {}
    root = SKILL.parent
    refs = root / "references"
    paths = {SKILL: "guide"}
    if (root / "README.md").is_file():
        paths[root / "README.md"] = "guide"
    guides = dict.fromkeys(re.findall(r"\]\(references/([\w-]+\.md)(?:#|\))",
                                     SKILL.read_text(encoding="utf-8")))
    for name in guides:
        guide = refs / name
        paths[guide] = "guide"
        if guide.is_file():
            for link in re.findall(r"\]\(([\w-]+\.md)(?:#|\))", guide.read_text(encoding="utf-8")):
                paths[refs / link] = "guide"
    for folder in ("scripts", "examples"):
        for script in sorted((root / folder).glob("*.py")):
            paths[script] = "code"
    for folder in config.get("knowledge", ()):
        directory = Path(folder)
        if directory.is_dir():
            for note in sorted(directory.rglob("*.md")):
                paths.setdefault(note, "knowledge")
        else:
            paths[directory] = "knowledge"
    return paths


LOCAL_LINK = re.compile(r"\[([^\]]+)\]\((?:\.\./|file:///[^)]*/personal-agent/)?"
                        r"((?:references/)?[\w-]+\.md|(?:scripts|examples)/[\w-]+\.py)(?:#|\))")


def keyword(query):
    """Keep short identifiers separate from English word fragments, including next to Chinese."""
    terms = json.loads(Path(__file__).with_name("search_terms.json").read_text(encoding="utf-8"))
    flags = re.IGNORECASE | re.ASCII
    # Keep qualifiers around a known phrase, e.g. the specimen in a remeasurement query.
    for phrase in terms["phrases"]:
        if match := re.search(phrase, query, flags):
            left, right = re.escape(query[:match.start()]), re.escape(query[match.end():])
            return re.compile(f"{left}(?:{phrase}){right}", flags)
    expr = None
    if re.fullmatch("[a-z0-9]{1,5}", query):
        expr = terms["short"].get(query, query)
    elif not query.isascii():
        expr = next((s for s in terms["short"].values() if re.fullmatch(s, query, flags)), None)
    if expr:
        return re.compile(rf"(?<![a-z0-9])(?:{expr})(?![a-z0-9])", flags)
    return re.compile(re.escape(query), flags)


def lead_term(line):
    line = line.removeprefix("- ")
    return line.split("**", 2)[1].casefold() if line.startswith("**") else ""


def find_passages(path, query, pattern, links=None):
    headings, other = [], []
    first_line = ""
    section = None
    markdown = path.suffix.lower() == ".md"
    fenced = False
    in_topic = False
    with path.open(encoding="utf-8-sig") as document:
        for n, line in enumerate(document, 1):
            line = line.rstrip("\n")
            if n == 1:
                first_line = line[:320]
            heading = ""
            if markdown:
                if line.startswith(("```", "~~~")):
                    fenced = not fenced
                if not fenced and (title := re.match(r"^#{1,6}\s+(.+)", line)):
                    section = heading = title[1].strip()
                    in_topic = bool(pattern.search(section))
                elif not fenced:
                    heading = lead_term(line)
            elif path.suffix == ".py" and (func := re.match(r"^(?:async )?(?:def|class) (\w+)", line)):
                section = heading = func[1]
            match = pattern.search(line)
            if links is not None and markdown and not fenced and (match or in_topic):
                for label, target in LOCAL_LINK.findall(line):
                    named = bool(pattern.search(label))
                    if not (named or in_topic or pattern.search(heading)):
                        continue
                    if "/" not in target:
                        if path.parent != SKILL.parent / "references":
                            continue
                        target = "references/" + target
                    dest = SKILL.parent / target
                    if dest not in links or (named and not links[dest][0]):
                        links[dest] = named, {"path": str(path), "line": n}
            if not match:
                continue
            start = max(0, match.start() - 100)
            hit = {"line": n, "text": line[start:start + 320]}
            if section:
                hit["section"] = section
            if heading and pattern.search(heading):
                headings.append((heading.casefold(), hit))
            else:
                other.append(hit)
    count = len(headings) + len(other)
    if not count and query in (path.name.casefold(), path.stem.casefold()):
        return 1, [{"line": 1, "text": first_line, "filename": path.name}]
    # Keep the actual heading or definition even when later mentions fill the preview.
    headings.sort(key=lambda pair: pair[0] != query)
    preview = [hit for _, hit in headings[:6]]
    room = 6 - len(preview)
    if room:
        preview.extend(other[-room:])
    return count, preview


def topic_order(item, query, pattern, named_links):
    """Prefer named topics and linked methods over incidental mentions."""
    path = Path(item["path"])
    titles = [path.name.casefold(), path.stem.casefold()]
    for hit in item["matches"]:
        titles.extend((hit.get("section", "").casefold(), lead_term(hit["text"])))
        if item["kind"] == "knowledge":
            titles.extend(label.casefold() for label in re.findall(r"\[([^\]]+)\]\(", hit["text"]))
    return (query not in titles, not any(pattern.search(t) for t in titles),
            path not in named_links, "via" in item, -item["match_count"])


def recall(project: str = "通用", query: str = "") -> dict:
    """先按项目查完整决定。关键词会筛选决定，查项目原文和已接入的指南、代码与知识笔记。空项目列名。"""
    catalog = projects()
    project = canonical(project, catalog)
    query = query.strip().casefold()
    pattern = keyword(query) if query else None
    with store(catalog) as db:
        rows = db.execute("""SELECT * FROM decisions WHERE state='active'
                             AND project_key(project) IN (?,?)
                             ORDER BY MAX(id) OVER (PARTITION BY topic) DESC,
                                      project_key(project)=? DESC, id DESC""",
                          (GLOBAL, project, project)).fetchall()
        confirmed = [dict(r) for r in rows if not pattern or pattern.search(r["topic"] + " " + r["summary"])]
        data = {"project": project, "confirmed": confirmed, "sources": []}
        omitted = len(rows) - len(confirmed)
        if omitted:
            data["notice"] = f"关键词筛掉了 {omitted} 条已确认决定。接续任务时请省略关键词查看完整决定。"
        if project == GLOBAL:
            data["projects"] = sorted(set(catalog) | {r[0] for r in db.execute(
                "SELECT DISTINCT project_key(project) FROM decisions WHERE state='active' AND project!=?", (GLOBAL,))})
    scope = catalog.get(project, {})
    files = dict.fromkeys((Path(p).resolve() for p in scope.get("files", ())), "project")
    results = {"guide": [], "code": [], "knowledge": []}
    links = {}
    if query and (project == "科研工作流" or scope.get("library") == "科研工作流"):
        library = workflow_sources(catalog.get("科研工作流", {}))
        if library:
            files.update(library)
            data["library"] = {}
        else:
            data["notice"] = data.get("notice", "") + "方法库未接入，请核对 sources.json 中科研工作流的 SKILL.md 路径。"
    for path, kind in files.items():
        item = {"path": str(path), "kind": kind, "available": path.is_file()}
        if query and item["available"]:
            item["match_count"], item["matches"] = find_passages(
                path, query, pattern, links if kind in ("guide", "knowledge") else None)
            if kind != "project":
                if item["match_count"]:
                    results[kind].append(item)
                elif path == SKILL and project == "科研工作流":
                    data["sources"].append(item)
                continue
        data["sources"].append(item)
    if "library" in data:
        # Follow only explicit links into the installed library, never another project's files.
        found = {Path(item["path"]) for hits in results.values() for item in hits}
        named_links = {p for p, (named, _) in links.items() if named}
        for target, (_, via) in links.items():
            kind = files.get(target)
            if kind in ("guide", "code") and target not in found and target.is_file():
                results[kind].append({"path": str(target), "kind": kind, "available": True,
                                      "via": via, "match_count": 0, "matches": []})
        for kind, hits in results.items():
            data["library"][kind] = len(hits)
            hits.sort(key=lambda h: topic_order(h, query, pattern, named_links))
            if len(hits) > 3:
                for hit in hits[:3]:
                    hit["matches"] = hit["matches"][:2]
            data["sources"].extend(hits[:3])
    return data


def propose(project: str, topic: str, summary: str, source: str, author: str) -> dict:
    """提交一条有来源的科研决定或经验供复盘。未确认的候选不会被当成已确认决定。"""
    if not all(x.strip() for x in (project, topic, summary, source, author)):
        raise ValueError("请给出项目、主题、简短结论、来源和提交者")
    catalog = projects()
    project = canonical(project, catalog)
    topic, summary = topic.strip(), summary.strip()
    with store(catalog) as db:
        db.execute("BEGIN IMMEDIATE")
        same = db.execute("""SELECT * FROM decisions WHERE project_key(project)=? AND topic=? AND summary=?
                             AND state IN ('active','pending','reported')""",
                          (project, topic, summary)).fetchone()
        if same:
            return dict(same)
        row = db.execute("""INSERT INTO decisions(project,topic,summary,source,author)
                            VALUES (?,?,?,?,?) RETURNING *""", (project, topic, summary, source, author))
        return dict(row.fetchone())


def review() -> list:
    """列出待决定的候选和同主题当前决定。周六仅处理 pending，reported 已提示过。"""
    with store() as db:
        return [dict(r) for r in db.execute("""SELECT c.*, a.id AS current_id, a.project AS current_project,
                                                      a.summary AS current_summary, a.source AS current_source
            FROM decisions c LEFT JOIN decisions a
              ON project_key(a.project)=project_key(c.project) AND a.topic=c.topic AND a.state='active'
            WHERE c.state IN ('pending','reported') ORDER BY c.id""")]


def resolve(number: int, action: str) -> dict:
    """Mark a review notification, or apply an explicit user decision."""
    with store() as db:
        db.execute("BEGIN IMMEDIATE")
        row = db.execute("SELECT * FROM decisions WHERE id=?", (number,)).fetchone()
        allowed = {"reported": ("pending",), "confirm": ("pending", "reported"),
                   "dismiss": ("pending", "reported"), "retire": ("active",)}
        if not row or row["state"] not in allowed[action]:
            raise ValueError("记录不存在或状态已变化，请重新读取")
        if action == "confirm":
            old = db.execute("""SELECT id FROM decisions WHERE state='active'
                                AND project_key(project)=project_key(?) AND topic=?""",
                             (row["project"], row["topic"])).fetchall()
            if len(old) > 1:
                raise ValueError("项目别名下有多条同主题决定，请先核对原文和适用范围，按用户决定处理冲突")
            previous = old[0][0] if old else None
            if previous is not None:
                db.execute("UPDATE decisions SET state='superseded' WHERE id=?", (previous,))
            db.execute("UPDATE decisions SET state='active', replaces=? WHERE id=?",
                       (previous, number))
        else:
            state = {"reported": "reported", "dismiss": "dismissed", "retire": "retired"}[action]
            db.execute("UPDATE decisions SET state=? WHERE id=?", (state, number))
        return dict(db.execute("SELECT * FROM decisions WHERE id=?", (number,)).fetchone())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    read = sub.add_parser("recall")
    read.add_argument("project", nargs="?", default=GLOBAL)
    read.add_argument("query", nargs="?", default="")
    read.set_defaults(func=recall)
    add = sub.add_parser("propose")
    for field in ("project", "topic", "summary", "source", "author"):
        add.add_argument(field)
    add.set_defaults(func=propose)
    sub.add_parser("review").set_defaults(func=review)
    decide = sub.add_parser("resolve")
    decide.add_argument("number", type=int)
    decide.add_argument("action", choices=("confirm", "dismiss", "retire", "reported"))
    decide.set_defaults(func=resolve)
    sub.add_parser("serve").set_defaults(func=None)
    args = vars(parser.parse_args())
    func = args.pop("func")
    if func:
        print(json.dumps(func(**args), ensure_ascii=False, indent=2))
    else:
        from mcp.server.fastmcp import FastMCP
        sys.path.insert(0, str(SKILL.parent))
        from scripts.science import gene_evidence
        from scripts.science_papers import search_papers, preprint_history
        server = FastMCP("personal_agent")
        server.tool()(recall)
        server.tool()(propose)
        server.tool()(gene_evidence)
        server.tool()(search_papers)
        server.tool()(preprint_history)
        server.run(transport="stdio")


if __name__ == "__main__":
    main()
