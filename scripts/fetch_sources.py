"""Download the raw sources in config/sources.yaml into data/raw/<source id>/.

Each directory gets a FETCH_LOG.tsv (url, file, bytes, sha256, date). Re-running overwrites files.

    python scripts/fetch_sources.py                    # everything
    python scripts/fetch_sources.py --only soybasedata
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import html
import re
import time
from pathlib import Path
from urllib.parse import urljoin

import requests
import yaml

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
UA = {"User-Agent": "soybean-marker-sets/1.0 (+https://github.com/jhgille2/soybean_marker_sets)"}
LINK_RE = re.compile(r'href="([^"?#][^"]*)"')


def get(url: str, tries: int = 4) -> bytes:
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, headers=UA, timeout=300)
            if r.status_code == 200:
                return r.content
            last = f"HTTP {r.status_code}"
            if r.status_code in (403, 404, 410):
                break
        except requests.RequestException as e:
            last = str(e)
        time.sleep(5 * (i + 1))
    raise RuntimeError(f"{url}: {last}")


class Log:
    def __init__(self, sid: str):
        self.dir = RAW / sid
        self.dir.mkdir(parents=True, exist_ok=True)
        self.rows = []

    def save(self, url: str, name: str, content: bytes, gz: bool = False) -> None:
        path = self.dir / (name + (".gz" if gz else ""))
        path.parent.mkdir(parents=True, exist_ok=True)
        if gz:
            with gzip.GzipFile(path, "wb", mtime=0, compresslevel=9) as fh:
                fh.write(content)
        else:
            path.write_bytes(content)
        self.rows.append([url, path.relative_to(self.dir).as_posix(), str(len(content)),
                          hashlib.sha256(content).hexdigest(), dt.date.today().isoformat()])
        print(f"  saved {path.relative_to(ROOT)}")

    def close(self) -> None:
        with open(self.dir / "FETCH_LOG.tsv", "w") as fh:
            fh.write("url\tfile\tbytes\tsha256\tretrieved\n")
            for r in sorted(self.rows, key=lambda r: r[1]):
                fh.write("\t".join(r) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(ROOT / "config" / "sources.yaml"))
    only = set(filter(None, a.only.split(",")))
    for src in cfg["sources"]:
        if only and src["id"] not in only:
            continue
        print(f"== {src['id']}")
        log = Log(src["id"])
        if src["kind"] == "lis_collection":
            for coll in src["collections"]:
                url = f"{cfg['lis_base']}/{coll}/"
                for href in sorted(set(LINK_RE.findall(get(url).decode()))):
                    f = urljoin(url, html.unescape(href))
                    if not f.startswith(url) or f.endswith("/") or "/" in f[len(url):] or "CHECKSUM" in f:
                        continue
                    log.save(f, f"{coll.split('/')[-1]}/{f.rsplit('/', 1)[-1]}", get(f))
        elif src["kind"] == "github_raw":
            for fn in src["files"]:
                url = f"https://raw.githubusercontent.com/{src['repo']}/{src['commit']}/{fn}"
                log.save(url, fn, get(url), gz=True)
        elif src["kind"] == "copy":
            print("  copied by hand; see description in config/sources.yaml")
            continue
        log.close()


if __name__ == "__main__":
    main()
