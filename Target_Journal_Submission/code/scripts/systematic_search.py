#!/usr/bin/env python3
"""A reproducible literature search for the claimed empirical absences.

The manuscript says some things are *missing* from the literature, each phrased as "we
searched for this and did not find it". A referee cannot check that, and a limitation of
the paper says so: no systematic review was performed. This script replaces the informal
statement with a search that anyone can re-run.

It has already failed once, which is the strongest argument for keeping it. The first
version's queries could not retrieve the two papers a referee found, because they
required the omics literature's vocabulary; two claims were withdrawn from the
manuscript. The claims and queries below are numbered as section 1 numbers them and
carry all three literatures' terms.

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

#: The empirical absences the manuscript claims, each with a deliberately broad query.
#:
#: **Renumbered and rewritten at revision.** The first version had four claims, A1-A4,
#: which did not correspond one-to-one with the four absences enumerated in section 1:
#: A1 and A4 both bore on section 1's (i), A2 on (iii), A3 on (iv), and nothing at all
#: searched for section 1's (ii). Worse, the queries could not have retrieved the two
#: papers a referee found: A1 required "cross-study validation", "leave-one-dataset-out"
#: or "leave-one-cohort-out" and so missed a clinical study that says
#: leave-one-study-out, and A3 required "multi-cohort" and so missed a benchmarking
#: literature that says "benchmark experiment" and "datasets". Two of the four claims
#: were withdrawn from the manuscript as a result.
#:
#: The claims below are now numbered as section 1 numbers them, there is one query per
#: claim plus a dedicated query for the term whose absence caused the miss, and every
#: query carries the vocabulary of all three literatures (omics benchmarking, clinical
#: prediction modelling, and statistical benchmarking) rather than only the first.
CLAIMS = [
    {"id": "i",
     "claim": "No study measures how the coverage of a confidence interval for the mean "
              "CHANGES as more cohorts enter it.",
     "pubmed": '(("prediction interval"[tiab] OR "confidence interval"[tiab]) AND '
               '(coverage[tiab]) AND ("leave-one-study-out"[tiab] OR '
               '"internal-external cross-validation"[tiab] OR "cross-study '
               'validation"[tiab] OR "leave-one-dataset-out"[tiab] OR '
               '"leave-one-cohort-out"[tiab] OR "benchmark experiment"[tiab]))',
     "openalex": "coverage of confidence interval decreases with number of studies "
                 "leave-one-study-out validation model performance"},
    {"id": "ii",
     "claim": "No study measures the empirical coverage of next-cohort intervals where "
              "the MODEL IS REFITTED for every held-out cohort.",
     "pubmed": '("internal-external cross-validation"[tiab] OR "leave-one-study-out"[tiab] '
               'OR "cross-study validation"[tiab] OR "leave-one-dataset-out"[tiab]) AND '
               '(coverage[tiab] OR "prediction interval"[tiab])',
     "openalex": "empirical coverage prediction interval refitted model each held-out "
                 "study internal-external cross-validation"},
    {"id": "iii",
     "claim": "No study reports how the heterogeneity/sampling-noise mix is distributed "
              "across tasks and model families in multi-cohort omics benchmarks.",
     "pubmed": '("between-study heterogeneity"[tiab] OR "tau-squared"[tiab] OR "I2"[tiab]) '
               'AND (microbiome[tiab] OR metagenomic[tiab] OR "gene expression"[tiab]) '
               'AND (AUROC[tiab] OR AUC[tiab] OR "c-statistic"[tiab])',
     "openalex": "between-cohort heterogeneity sampling noise decomposition microbiome AUROC"},
    {"id": "prior-art check: IECV",
     "claim": "The term whose absence from the first search explains the miss. Retrieved "
              "and read rather than claimed as an absence.",
     "pubmed": '"internal-external cross-validation"[tiab]',
     "openalex": "internal-external cross-validation prediction model heterogeneity "
                 "c-statistic prediction interval"},
    {"id": "prior-art check: power over datasets",
     "claim": "The benchmarking literature on how many datasets a comparison study "
              "needs. Prior art for what section 3.6 measures; no longer claimed absent.",
     "pubmed": '("benchmark experiment"[tiab] OR "comparison study"[tiab]) AND '
               '(power[tiab] OR "sample size"[tiab]) AND (datasets[tiab] OR data '
               'sets[tiab])',
     "openalex": "statistical framework hypothesis testing real data comparison studies "
                 "number of datasets power benchmark"},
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
    lines = ["# Systematic search for the claimed absences", "",
             "Generated by `code/scripts/systematic_search.py`. Re-run it to reproduce.",
             "",
             "The manuscript's novelty rests on the empirical absences below, "
             "numbered as section 1 numbers them, plus two prior-art checks that are "
             "searches for work we now cite rather than claims of absence. An informal "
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
