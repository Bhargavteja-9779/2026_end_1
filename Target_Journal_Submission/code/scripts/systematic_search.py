#!/usr/bin/env python3
"""A reproducible literature search for the four claimed empirical absences.

The manuscript's novelty rests on four things it says are *missing* from the literature,
each phrased as "we searched for this and did not find it". A referee cannot check that,
and a limitation of the paper says so: no systematic review was performed. This script
replaces the informal statement with a search that anyone can re-run.

Design, fixed before the run:

  * Sources: PubMed (E-utilities) and OpenAlex. Both are public and need no key. Crossref
    is not used here - it indexes by metadata, not abstract text, so it cannot answer
    "does any paper measure X".
  * For each claim, a query intended to be GENEROUS: it should retrieve the paper that
    refutes the claim if such a paper exists. A query that returns nothing because it was
    too narrow is a failure of the search, not evidence of absence.
  * The output is a count and the top titles, recorded verbatim, so a reader can judge
    whether the retrieved work in fact does what the manuscript says nobody has done.

This search does NOT prove absence. It makes the claim falsifiable and the procedure
repeatable, which is what was missing. The recall of any keyword search is unknown, and
that remains a stated limitation.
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
OUT = os.path.join(PKG, "research_record", "10_systematic_search.md")
UA = "research-client/1.0"

#: The four empirical absences the manuscript claims, each with a deliberately broad query.
CLAIMS = [
    {"id": "A1",
     "claim": "No study measures how often a confidence interval from leave-one-cohort-out "
              "cross-validation contains the next cohort's performance.",
     "pubmed": '("cross-study validation"[tiab] OR "leave-one-dataset-out"[tiab] OR '
               '"leave-one-cohort-out"[tiab]) AND (coverage[tiab] OR "prediction interval"[tiab])',
     "openalex": "leave-one-cohort-out cross-validation coverage prediction interval"},
    {"id": "A2",
     "claim": "No study reports how the heterogeneity/sampling-noise mix is distributed "
              "across tasks and model families in multi-cohort omics benchmarks.",
     "pubmed": '("between-study heterogeneity"[tiab] OR "tau-squared"[tiab] OR "I2"[tiab]) '
               'AND (microbiome[tiab] OR metagenomic[tiab]) AND (AUROC[tiab] OR AUC[tiab])',
     "openalex": "between-cohort heterogeneity sampling noise decomposition microbiome AUROC"},
    {"id": "A3",
     "claim": "No study reports the statistical power of cross-cohort method comparison at "
              "the cohort counts that actually occur.",
     "pubmed": '(power[tiab] OR "sample size"[tiab]) AND ("cross-study"[tiab] OR '
               '"multi-cohort"[tiab] OR "multi-study"[tiab]) AND (classifier[tiab] OR '
               '"machine learning"[tiab])',
     "openalex": "statistical power comparing classifiers across cohorts multi-study benchmark"},
    {"id": "A4",
     "claim": "No study compares next-cohort interval procedures head to head on real "
              "multi-cohort omics data.",
     "pubmed": '("prediction interval"[tiab] AND ("external validation"[tiab] OR '
               '"new study"[tiab]) AND (omics[tiab] OR microbiome[tiab] OR transcriptomic[tiab]))',
     "openalex": "prediction interval external validation new study omics benchmark comparison"},
]


def _get(url: str, tries: int = 5) -> str:
    delay = 3.0
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=45) as fh:
                return fh.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504):
                raise
        except Exception:
            pass
        time.sleep(delay)
        delay = min(delay * 2, 60)
    raise RuntimeError(f"no answer from {url.split('?')[0]}")


def pubmed(query: str, retmax: int = 8):
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    q = urllib.parse.quote(query)
    import re
    txt = _get(f"{base}/esearch.fcgi?db=pubmed&term={q}&retmax={retmax}")
    count = int(re.search(r"<Count>(\d+)</Count>", txt).group(1))
    ids = re.findall(r"<Id>(\d+)</Id>", txt)
    titles = []
    if ids:
        time.sleep(1.0)
        js = json.loads(_get(f"{base}/esummary.fcgi?db=pubmed&id={','.join(ids)}&retmode=json"))
        r = js["result"]
        titles = [f"{r[u]['title']} ({r[u].get('fulljournalname','?')}, {r[u].get('pubdate','?')})"
                  for u in r.get("uids", [])]
    return count, titles


def openalex(query: str, per_page: int = 8):
    url = ("https://api.openalex.org/works?search=" + urllib.parse.quote(query) +
           f"&per-page={per_page}")
    js = json.loads(_get(url))
    count = js.get("meta", {}).get("count", 0)
    titles = []
    for w in js.get("results", []):
        src = ((w.get("primary_location") or {}).get("source") or {}).get("display_name", "?")
        titles.append(f"{w.get('title')} ({src}, {w.get('publication_year')})")
    return count, titles


def main() -> int:
    lines = ["# Systematic search for the four claimed absences", "",
             "Generated by `code/scripts/systematic_search.py`. Re-run it to reproduce.",
             "",
             "The manuscript's novelty rests on four empirical absences. An informal "
             "\"we looked and did not find it\" is not checkable, so each claim below "
             "carries the exact query used, the number of records it returned, and the "
             "top titles verbatim. A reader can judge for themselves whether any "
             "retrieved paper in fact does what the manuscript says nobody has done.", "",
             "**This does not prove absence.** Keyword recall is unknown. It makes the "
             "claim falsifiable and the procedure repeatable, which is what was missing.",
             ""]
    for c in CLAIMS:
        lines += [f"## {c['id']} — {c['claim']}", ""]
        for name, fn, q in (("PubMed", pubmed, c["pubmed"]),
                            ("OpenAlex", openalex, c["openalex"])):
            try:
                n, titles = fn(q)
                lines += [f"**{name}** — query: `{q}`", "",
                          f"Records returned: **{n}**", ""]
                lines += ([f"{i+1}. {t}" for i, t in enumerate(titles)] or
                          ["*(no records)*"])
                lines.append("")
            except Exception as exc:
                lines += [f"**{name}** — query: `{q}`", "",
                          f"*Search failed: {exc}. Not evidence of absence.*", ""]
            time.sleep(2.0)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
