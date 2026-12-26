"""Compare the README sources with the last successful local observation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
from urllib.parse import quote
from urllib.request import urlopen
from xml.etree import ElementTree

from shared_memory import HOME


README = Path(__file__).resolve().parents[1] / "README.md"
STATE = HOME / "upstreams.json"
BLENDER = "https://download.blender.org/release/Blender5.2/"
PASCAL = "https://registry.npmjs.org/@pascal-app%2fcli/latest"


def sources():
    # Only the two source tables carry a 周检范围 column. Section titles are for readers.
    in_table = False
    for row in README.read_text(encoding="utf-8").splitlines():
        if not row.startswith("|"):
            in_table = False
            continue
        cells = [cell.strip() for cell in row.strip("|").split("|")]
        first, watch = cells[0], cells[-1]
        if first == "来源":
            in_table = watch == "周检范围"
            continue
        if not in_table or first.startswith("---"):
            continue
        repo = re.search(r"github\.com/([^/]+/[^/)]+)", first)
        if not repo or (watch not in ("默认分支", "正式版") and not re.fullmatch(r"`[^`]+`", watch)):
            yield first, None
            continue
        yield repo[1], watch.strip("`")
    yield "Blender 5.2 LTS", BLENDER
    yield "@pascal-app/cli", PASCAL


def latest(name, watch):
    if watch is None:
        raise ValueError("请核对来源表中的 GitHub 链接和周检范围")
    if watch == BLENDER:
        with urlopen(BLENDER, timeout=20) as response:
            builds = re.findall(rb"blender-5\.2\.(\d+)-windows-x64\.zip", response.read())
        return f"5.2.{max(map(int, builds))}", BLENDER
    if watch == PASCAL:
        with urlopen(PASCAL, timeout=20) as response:
            return json.load(response)["version"], "https://www.npmjs.com/package/@pascal-app/cli"
    repo = "https://github.com/" + name
    if watch == "正式版":
        with urlopen(repo + "/releases/latest", timeout=20) as response:
            version = response.url.partition("/releases/tag/")[2]
            if not version:
                raise ValueError("未找到正式版")
            return version, response.url
    path = "" if watch == "默认分支" else "/main/" + quote(watch)
    with urlopen(repo + "/commits" + path + ".atom", timeout=20) as response:
        entry = ElementTree.parse(response).findtext("{*}entry/{*}id")
    if not entry:
        raise ValueError("提交订阅中没有记录")
    revision = entry.rsplit("/", 1)[-1]
    return revision, f"{repo}/commit/{revision}"


def check(record):
    seen = json.loads(STATE.read_text(encoding="utf-8")) if STATE.exists() else {}
    rows = list(sources())
    errors = unchanged = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        requests = [(name, watch, pool.submit(latest, name, watch)) for name, watch in rows]
        for name, watch, future in requests:
            try:
                current, url = future.result()
            except (OSError, ValueError, KeyError, ElementTree.ParseError) as exc:
                errors += 1
                print("未查到", name, exc)
                continue
            previous = seen.get(name)
            if current == previous:
                unchanged += 1
                continue
            if previous and watch not in (PASCAL, BLENDER, "正式版"):
                url = f"https://github.com/{name}/compare/{previous}...{current}"
            print(name, watch if watch not in (BLENDER, PASCAL) else "", previous or "首次观察", "→", current, url)
            seen[name] = current
    if record:
        STATE.parent.mkdir(parents=True, exist_ok=True)
        STATE.write_text(json.dumps(seen, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"共 {len(rows)} 个来源，未变 {unchanged}，新增或变动 {len(rows)-errors-unchanged}，未查到 {errors}")
    return int(bool(errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="仅在本机记录成功查询的版本")
    raise SystemExit(check(parser.parse_args().record))
