#!/usr/bin/env python3
"""Fill in the author list of each reference from Crossref, once, into references.json.

The reference list was being rendered as "<first author> et al." for every entry, which
is simply wrong for the single-author and two-author works in the list - "Cochran et al."
names one person. Author counts are not something to guess, so they are fetched from
Crossref and stored, and the renderer then uses the real list.

Run once (or after adding references); the build itself stays offline.
"""
from __future__ import annotations

import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REFS = os.path.join(PKG, "manuscript", "references.json")
UA = "research-client/1.0"


def crossref_authors(doi: str) -> list[str] | None:
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    delay = 3.0
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=30) as fh:
                msg = json.load(fh)["message"]
            out = []
            for a in msg.get("author", []):
                fam = a.get("family")
                if not fam:
                    continue
                given = a.get("given", "")
                initials = "".join(p[0] for p in given.replace("-", " ").split() if p)
                out.append(f"{fam} {initials}".strip())
            return out or None
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(delay)
                delay = min(delay * 2, 60)
                continue
            return None
        except Exception:
            time.sleep(delay)
            delay = min(delay * 2, 60)
    return None


def main() -> int:
    refs = json.load(open(REFS))
    filled = skipped = 0
    for e in refs:
        if e.get("authors"):
            continue
        if not e.get("doi"):
            skipped += 1
            print(f"  no DOI, left for a human: {e['key']}")
            continue
        a = crossref_authors(e["doi"])
        if a:
            e["authors"] = a
            filled += 1
            print(f"  {e['key']}: {len(a)} author(s) - {a[0]}")
        else:
            skipped += 1
            print(f"  NOT FOUND: {e['key']}")
        time.sleep(2.0)
    json.dump(refs, open(REFS, "w"), indent=1)
    print(f"\nfilled {filled}, left alone {skipped}, total {len(refs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
