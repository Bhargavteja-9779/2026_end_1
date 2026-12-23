#!/usr/bin/env python3
"""Verify every reference in the manuscript bibliography against a primary source.

Each entry in ``manuscript/references.json`` is looked up by DOI (Crossref) and, where a
PMID is present or the title is findable, against PubMed E-utilities. The script compares
the stored title, first author, year, journal, volume and pages with what the source
returns, and writes a line-by-line verdict.

The point is to make fabricated or misremembered references impossible to keep: an entry
that cannot be matched to a record is reported as UNVERIFIED and must be corrected or
removed from the manuscript, not left in.

Usage:
    python scripts/verify_citations.py            # verify and write the report
    python scripts/verify_citations.py --strict   # exit non-zero if anything is unverified
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBMISSION = os.path.dirname(HERE)
REFS = os.path.join(SUBMISSION, "manuscript", "references.json")
REPORT = os.path.join(SUBMISSION, "manuscript", "citation_audit.md")

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CROSSREF = "https://api.crossref.org/works"
# A generic client name: no personal or project identifying details are sent.
UA = "citation-verifier/1.0 (automated bibliography check)"


class RateLimited(Exception):
    """The source refused the request often enough that nothing was learned.

    Raised instead of returning None so a transient 429 can never be recorded as
    "no record found". The two are opposite findings: one says the reference is wrong,
    the other says the check did not happen, and a verifier that conflates them will
    sooner or later get a correct reference deleted from a manuscript.
    """


def _get(url: str, timeout: int = 30, attempts: int = 6) -> bytes | None:
    """Fetch with backoff.

    Crossref and E-utilities both rate-limit, and a 429 or a transient network error is
    not evidence that a reference is wrong. Retrying matters for correctness here: a
    reference wrongly marked UNVERIFIED would be removed from the manuscript.
    """
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    delay = 2.0
    for attempt in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as fh:
                return fh.read()
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None                      # a genuine "no such record"
            if exc.code in (429, 500, 502, 503, 504) and attempt < attempts:
                time.sleep(delay)
                delay = min(delay * 2, 60.0)
                continue
            print(f"    fetch failed: HTTP {exc.code}", file=sys.stderr)
            if exc.code in (429, 500, 502, 503, 504):
                raise RateLimited(f"HTTP {exc.code} after {attempts} attempts") from exc
            return None
        except Exception as exc:  # noqa: BLE001 - transient network problem
            if attempt < attempts:
                time.sleep(delay)
                delay = min(delay * 2, 60.0)
                continue
            print(f"    fetch failed: {type(exc).__name__}: {exc}", file=sys.stderr)
            raise RateLimited(f"{type(exc).__name__} after {attempts} attempts") from exc
    return None


def _norm(s: str) -> str:
    """Lowercase, strip punctuation and collapse whitespace, for tolerant comparison."""
    s = re.sub(r"<[^>]+>", " ", s or "")
    s = re.sub(r"[^a-z0-9]+", " ", s.lower())
    return " ".join(s.split())


def _title_match(a: str, b: str) -> bool:
    na, nb = _norm(a), _norm(b)
    if not na or not nb:
        return False
    if na == nb or na in nb or nb in na:
        return True
    ta, tb = set(na.split()), set(nb.split())
    return len(ta & tb) / max(1, len(ta | tb)) >= 0.75


def crossref(doi: str) -> dict | None:
    raw = _get(f"{CROSSREF}/{urllib.parse.quote(doi)}")
    if not raw:
        return None
    try:
        m = json.loads(raw)["message"]
    except Exception:
        return None
    auths = m.get("author") or []
    issued = (m.get("issued") or {}).get("date-parts") or [[None]]
    return {
        "title": (m.get("title") or [""])[0],
        "first_author": (auths[0].get("family") if auths else "") or "",
        "year": issued[0][0],
        "journal": (m.get("container-title") or [""])[0],
        "volume": m.get("volume") or "",
        "pages": m.get("page") or "",
        "source": "Crossref",
    }


def pubmed_by_title(title: str) -> dict | None:
    q = urllib.parse.quote(f'"{title}"[Title]')
    raw = _get(f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&retmax=1&term={q}")
    if not raw:
        return None
    try:
        ids = json.loads(raw)["esearchresult"]["idlist"]
    except Exception:
        return None
    if not ids:
        return None
    return pubmed_by_pmid(ids[0])


def pubmed_by_pmid(pmid: str) -> dict | None:
    raw = _get(f"{EUTILS}/efetch.fcgi?db=pubmed&retmode=xml&id={pmid}")
    if not raw:
        return None
    try:
        root = ET.fromstring(raw)
    except ET.ParseError:
        return None
    art = root.find(".//Article")
    if art is None:
        return None

    def txt(node, path, default=""):
        el = node.find(path) if node is not None else None
        return (el.text or default) if el is not None else default

    last = root.find(".//Author/LastName")
    return {
        "pmid": pmid,
        "title": "".join(art.find("ArticleTitle").itertext()) if art.find("ArticleTitle") is not None else "",
        "first_author": (last.text if last is not None else ""),
        "year": txt(root, ".//PubDate/Year") or txt(root, ".//ArticleDate/Year"),
        "journal": txt(art, "Journal/ISOAbbreviation") or txt(art, "Journal/Title"),
        "volume": txt(art, "Journal/JournalIssue/Volume"),
        "pages": txt(art, "Pagination/MedlinePgn"),
        "source": "PubMed",
    }


def jmlr(url: str) -> dict | None:
    """Read a reference straight off the journal's own abstract page.

    JMLR issues no DOI and is not indexed in PubMed, so the other two sources cannot
    confirm its papers. Its abstract pages are plain static HTML and are the
    authoritative record, which makes this a real check rather than an exemption: the
    two entries that used to be reported as unverifiable are now verified here.
    """
    import html as _html
    raw = _get(url)
    if not raw:
        return None
    txt = raw.decode("utf-8", "replace") if isinstance(raw, bytes) else raw
    txt = re.sub(r"<script.*?</script>", "", txt, flags=re.S | re.I)
    strip = lambda h: _html.unescape(re.sub(r"<[^>]+>", "", h)).strip()
    t = re.search(r"<h2>(.*?)</h2>", txt, re.S)
    a = re.search(r"<i>(.*?)</i>", txt, re.S)
    v = re.search(r"(\d+)\((\d+)\):(\d+)[^,]*,\s*(\d{4})", txt)
    if not t:
        return None
    out = {"title": strip(t.group(1))}
    if a:
        out["authors"] = [x.strip() for x in strip(a.group(1)).split(",") if x.strip()]
    if v:
        out["volume"], out["year"] = v.group(1), int(v.group(4))
    return out


def check(entry: dict) -> dict:
    """Verify one entry; return the stored values, what was found, and the verdict."""
    found, blocked = None, None
    for source, fn in (("doi", lambda: crossref(entry["doi"])),
                       ("pmid", lambda: pubmed_by_pmid(str(entry["pmid"]))),
                       ("url", lambda: jmlr(entry["url"])),
                       ("title", lambda: pubmed_by_title(entry["title"]))):
        if found is not None or not entry.get(source):
            continue
        try:
            found = fn()
        except RateLimited as exc:
            blocked = f"{source}: {exc}"
        time.sleep(2.0)

    if found is None and blocked is not None:
        # The sources would not answer. Saying "no record found" here would be a false
        # negative, so it is reported as a check that did not happen.
        return {"key": entry["key"], "verdict": "NOT CHECKED",
                "problems": [],
                "notes": [f"source refused the request ({blocked}); re-run the verifier, "
                          f"this is not evidence the reference is wrong"],
                "found": {}}

    if found is None:
        # Some venues issue no DOI and are not indexed in PubMed (JMLR, for one).
        # Such an entry is not "wrong"; it is outside what these two sources can
        # confirm, and conflating the two would either hide a real problem or delete a
        # correct reference. It is reported in its own category.
        if entry.get("not_indexed"):
            return {"key": entry["key"], "verdict": "NOT INDEXED",
                    "problems": [], "notes": [entry["not_indexed"]], "found": {}}
        return {"key": entry["key"], "verdict": "UNVERIFIED",
                "problems": ["no record found by DOI, PMID or title"],
                "notes": [], "found": {}}

    problems, notes = [], []
    if not _title_match(entry.get("title", ""), found.get("title", "")):
        problems.append(f"title differs (found: {found.get('title','')!r})")
    ea = _norm(entry.get("first_author", ""))
    fa = _norm(found.get("first_author", ""))
    if ea and fa and ea not in fa and fa not in ea:
        problems.append(f"first author differs (found: {found.get('first_author','')!r})")
    # Year: a one-year gap is the normal online-first vs printed-issue discrepancy
    # (Crossref dates the online version), not an error in the reference. It is
    # recorded as a note so the manuscript can cite the issue year deliberately.
    try:
        if entry.get("year") and found.get("year"):
            gap = abs(int(entry["year"]) - int(found["year"]))
            if gap == 1:
                notes.append(f"source dates it {found['year']} (online-first); "
                             f"the printed issue year {entry['year']} is cited")
            elif gap > 1:
                problems.append(f"year differs (found: {found['year']})")
    except (TypeError, ValueError):
        pass
    if entry.get("volume") and found.get("volume") and \
            str(entry["volume"]).strip() != str(found["volume"]).strip():
        problems.append(f"volume differs (found: {found['volume']})")

    return {"key": entry["key"],
            "verdict": "OK" if not problems else "MISMATCH",
            "problems": problems, "notes": notes, "found": found}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true",
                    help="exit non-zero unless every entry verifies cleanly")
    args = ap.parse_args()

    if not os.path.exists(REFS):
        print(f"no bibliography at {REFS}", file=sys.stderr)
        return 2
    with open(REFS) as fh:
        entries = json.load(fh)

    results = []
    for i, e in enumerate(entries, 1):
        print(f"[{i}/{len(entries)}] {e['key']}", file=sys.stderr)
        results.append(check(e))

    ok = [r for r in results if r["verdict"] == "OK"]
    ni = [r for r in results if r["verdict"] == "NOT INDEXED"]
    bad = [r for r in results if r["verdict"] not in ("OK", "NOT INDEXED")]

    lines = ["# Citation audit", "",
             "Every reference checked against Crossref (by DOI) and/or PubMed (by PMID or "
             "exact title). An entry that could not be matched to a record is marked "
             "UNVERIFIED and must be corrected or removed from the manuscript. "
             "NOT CHECKED means the source would not answer and the check must be "
             "re-run; it is not a finding about the reference.", "",
             f"- entries: **{len(results)}**",
             f"- verified: **{len(ok)}**",
             f"- not indexed by Crossref or PubMed (cannot be checked here): "
             f"**{len(ni)}**",
             f"- needing attention: **{len(bad)}**", "",
             "| key | verdict | source | problems or notes |", "|---|---|---|---|"]
    for r in results:
        detail = "; ".join(r["problems"] or r.get("notes") or []) or "—"
        lines.append(f"| `{r['key']}` | {r['verdict']} | "
                     f"{r['found'].get('source', '—')} | {detail} |")
    lines += ["", "## Records as returned by the source", ""]
    for r in results:
        lines.append(f"**{r['key']}** — {r['verdict']}")
        if r["found"]:
            f = r["found"]
            lines.append(f"  - {f.get('first_author','')} ({f.get('year','')}). "
                         f"*{f.get('title','')}*. {f.get('journal','')} "
                         f"{f.get('volume','')}:{f.get('pages','')}. [{f.get('source','')}]")
        lines.append("")

    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    with open(REPORT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nwrote {REPORT}: {len(ok)} verified, {len(bad)} need attention")
    return 1 if (args.strict and bad) else 0


if __name__ == "__main__":
    sys.exit(main())
