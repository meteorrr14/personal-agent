"""Read-only requests for public scientific records."""
import json
import time
import xml.etree.ElementTree as ET
from http.client import HTTPException
from urllib.error import HTTPError
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen


def get(url, *, params=None, kind="json", headers=None, graphql=None):
    if params:
        url += ("&" if "?" in url else "?") + urlencode(params, doseq=True)
    host = urlsplit(url).hostname
    accept = {"json": "application/json", "xml": "application/xml, application/atom+xml", "text": "*/*"}
    req = Request(url, headers={"User-Agent": "Personal-Agent/1.0 (research lookup)",
                                "Accept": accept[kind], **(headers or {})})
    if graphql is not None:
        req.add_header("Content-Type", "application/json")
        req.data = json.dumps(graphql).encode()
    for attempt in range(2):
        try:
            with urlopen(req, timeout=25) as response:
                raw = response.read()
            if kind == "xml":
                return ET.fromstring(raw)
            if kind == "text":
                return raw.decode("utf-8-sig")
            return json.loads(raw)
        except HTTPError as exc:
            delay = exc.headers.get("Retry-After", "2")
            if not attempt and exc.code in (429, 502, 503, 504) and delay.isdigit() and int(delay) <= 10:
                time.sleep(int(delay))
                continue
            raise RuntimeError(f"{host} HTTP {exc.code}") from exc
        except (OSError, HTTPException, ValueError, ET.ParseError) as exc:
            raise RuntimeError(f"{host} 查询失败 ({type(exc).__name__})") from exc
