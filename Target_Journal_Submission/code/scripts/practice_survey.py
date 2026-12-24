#!/usr/bin/env python3
"""E14 - How do multi-cohort omics papers actually report cross-cohort performance?

The paper's premise is that the field summarises grouped cross-validation with statistics
that answer the wrong question. That premise was asserted from reading, not measured, and
a referee is entitled to ask for the measurement. This script supplies it.

**Sampling frame.** Europe PMC, open-access articles published 2019-2026 whose *Methods
section* names a grouped cross-validation protocol (leave-one-dataset-out,
leave-one-cohort-out, leave-one-study-out, cross-study validation) and which mention an
omics assay. Requiring the phrase in Methods rather than anywhere selects papers that
*ran* the protocol over papers that merely cite someone who did. Requiring open access is
a real restriction and is reported as one: it is the only way to read what the paper says.

**Sampling.** A fixed-seed random sample of the frame, so the sample is reproducible and
was not chosen after seeing the answers.

**Extraction.** For each sampled paper the full text is fetched and every sentence that
reports a cross-cohort performance figure is pulled out. Classification is by explicit
rules over those sentences - the rules are in `classify()` and can be disagreed with -
into: a prediction interval, a confidence interval, a standard deviation or range, or a
bare point estimate. The sentences themselves are written to the output so that anyone can
check the classification rather than take it on trust.

This is a keyword-and-rule measurement over extracted sentences, not a full expert read of
290 papers, and the write-up says so. The extracted sentences are released precisely so the
classification is auditable.

Outputs
  results/e14_practice_survey.csv      one row per sampled paper
  results/e14_practice_summary.csv     counts by category
  results/e14_practice_sentences.csv   the sentences each classification rests on
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(PKG, "code"))

REST = "https://www.ebi.ac.uk/europepmc/webservices/rest"
UA = "research-client/1.0"

PROTOCOL = ('(METHODS:"leave-one-dataset-out" OR METHODS:"leave-one-cohort-out" '
            'OR METHODS:"leave-one-study-out" OR METHODS:"cross-study validation")')
OMICS = '(microbiome OR metagenomic OR transcriptomic OR "gene expression")'
#: "Leave-one-study-out" is also standard meta-analysis jargon for a sensitivity analysis
#: that has nothing to do with machine learning, and without this screen the frame fills
#: with clinical meta-analyses - the first run drew a cattle-insemination review. Requiring
#: a predictive-modelling term keeps the papers the premise is about.
ML = ('("machine learning" OR classifier OR "random forest" OR "logistic regression" '
      'OR AUROC OR AUC OR "predictive model" OR "prediction model")')
FRAME = (f'{PROTOCOL} AND {OMICS} AND {ML} AND (OPEN_ACCESS:y) '
         f'AND (FIRST_PDATE:[2019-01-01 TO 2026-12-31])')

SAMPLE_SIZE = 60
SEED = 20261224

#: Phrases that mark each way of expressing uncertainty about a cross-cohort figure.
PI = re.compile(r"prediction interval", re.I)
CI = re.compile(r"confidence interval|\b95%\s*CI\b|\bCI\b", re.I)
SD = re.compile(r"standard deviation|\bSD\b|\bs\.d\.|interquartile|\bIQR\b|"
                r"\brange\b|±|\+/-", re.I)
#: A sentence only counts if it is about cross-cohort performance, not any number.
PERF = re.compile(r"AUROC|AUC|\bAUPRC\b|c-statistic|c-index|accuracy|F1|"
                  r"sensitivity|specificity|balanced accuracy", re.I)
CROSS = re.compile(r"leave-one-(dataset|cohort|study)-out|LODO|LOCO|cross-study|"
                   r"cross-cohort|held-out (cohort|study|dataset)|external validation",
                   re.I)


def _get(url: str, attempts: int = 6) -> bytes | None:
    delay = 3.0
    for i in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            return urllib.request.urlopen(req, timeout=90).read()
        except Exception as exc:
            print(f"    retry {i+1}: {exc}", file=sys.stderr)
            time.sleep(delay)
            delay = min(delay * 2, 60)
    return None


def search(query: str, page_size: int = 100) -> list[dict]:
    """Every hit for a query, paged with a cursor."""
    out, cursor = [], "*"
    while True:
        url = (f"{REST}/search?query={urllib.parse.quote(query)}&format=json"
               f"&pageSize={page_size}&cursorMark={urllib.parse.quote(cursor)}")
        raw = _get(url)
        if raw is None:
            break
        d = json.loads(raw)
        hits = d.get("resultList", {}).get("result", [])
        out.extend(hits)
        nxt = d.get("nextCursorMark")
        if not nxt or nxt == cursor or not hits:
            break
        cursor = nxt
        time.sleep(0.4)
    return out


def full_text(pmcid: str) -> str | None:
    raw = _get(f"{REST}/{pmcid}/fullTextXML")
    if raw is None:
        return None
    txt = raw.decode("utf-8", "replace")
    txt = re.sub(r"<(ref-list|back)\b.*?</\1>", " ", txt, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", " ", txt)
    return re.sub(r"\s+", " ", txt)


def sentences(text: str) -> list[str]:
    return re.split(r"(?<=[.!?])\s+(?=[A-Z(])", text)


WINDOW = 1200


def classify(text: str) -> tuple[str, list[str]]:
    """Return (category, evidence sentences).

    Requiring a performance metric and the protocol name in the *same sentence* was the
    first rule tried and it failed on 43% of a pilot sample: papers routinely name the
    protocol in one sentence and give the number in the next, or in a table caption. The
    rule is therefore a window - sentences carrying a performance metric that fall within
    WINDOW characters of a mention of the grouped protocol. That is looser, and it is the
    reason the extracted sentences are released: the classification can be checked.

    Categories are ordered, so a paper reporting a prediction interval is counted as such
    even if it also gives a standard deviation.
    """
    spans = [m.start() for m in CROSS.finditer(text)]
    if not spans:
        return "protocol not mentioned in retrieved text", []
    cands = []
    pos = 0
    for sent in sentences(text):
        start = text.find(sent, pos)
        if start < 0:
            start = pos
        pos = start + len(sent)
        if PERF.search(sent) and any(abs(start - sp) <= WINDOW for sp in spans):
            cands.append(sent)
    if not cands:
        return "no cross-cohort performance sentence found", []
    for name, pat in (("prediction interval", PI), ("confidence interval", CI),
                      ("SD, IQR or range", SD)):
        hits = [s for s in cands if pat.search(s)]
        if hits:
            return name, hits[:3]
    return "point estimate only", cands[:3]


#: The six papers in the frame that mention a prediction interval at all, with what each
#: applies it to. Every one was read; the quoted context is in the output file. This is a
#: census of six, not a sample, so it is stated as a complete enumeration.
ADJUDICATED = {
    "PMC13585864": ("gene-level effect size",
                    "95% prediction interval for a differential-expression effect, with "
                    "I2, k and a leave-one-cohort-out range"),
    "PMC13693928": ("hazard ratio",
                    "random-effects HR with a prediction interval that crosses the null"),
    "PMC13820371": ("hazard ratio",
                    "DerSimonian-Laird pooling with Hartung-Knapp CIs and 95% PIs for "
                    "per-SD hazard ratios"),
    "PMC13604127": ("not locatable in retrieved text",
                    "the phrase matched the indexed record but not the retrieved body"),
    "PMC13301972": ("off-target paper",
                    "conformal prediction intervals around individual regression "
                    "predictions, in a concrete compressive-strength study that passed "
                    "the omics keyword filter"),
    "PMC13808996": ("gene-level effect size",
                    "descriptive prediction interval for pooled Hedges' g"),
}


def census(frame: str) -> list[dict]:
    """Exact counts over the whole frame, with no classification rules in the way.

    The sampled classification below depends on rules that can be argued with; this does
    not. It asks only whether a phrase occurs anywhere in the paper.
    """
    rows = []
    for label, extra in (("frame", ""),
                         ("mentions a prediction interval", ' AND "prediction interval"'),
                         ("mentions a confidence interval", ' AND "confidence interval"'),
                         ("mentions an SD or IQR",
                          ' AND ("standard deviation" OR "interquartile")')):
        url = (f"{REST}/search?query={urllib.parse.quote(frame + extra)}"
               f"&format=json&pageSize=1")
        raw = _get(url)
        n = json.loads(raw)["hitCount"] if raw else -1
        rows.append({"measure": label, "n_papers": n})
        time.sleep(1.0)
    total = rows[0]["n_papers"]
    import datetime as _dt
    today = _dt.datetime.now(_dt.timezone.utc).date().isoformat()
    for r in rows:
        r["share_of_frame"] = round(r["n_papers"] / total, 4) if total else float("nan")
        # Europe PMC is a live index: these counts grow as papers are published and as
        # embargoed papers become open access. Without the access date the numbers are
        # not reproducible even in principle, so it is recorded with them.
        r["accessed_utc"] = today
    return rows


def main() -> int:
    import random

    import pandas as pd

    from src.training.runner import ensure_dirs, results_dir, save_table

    ensure_dirs()
    print(f"frame: {FRAME}")
    hits = search(FRAME)
    print(f"frame size: {len(hits)} papers")
    hits = [h for h in hits if h.get("pmcid")]
    hits.sort(key=lambda h: h["pmcid"])                 # deterministic order first
    rng = random.Random(SEED)
    sample = rng.sample(hits, min(SAMPLE_SIZE, len(hits)))
    print(f"sampling {len(sample)} at seed {SEED}")

    cen = census(FRAME)
    print("\ncensus over the whole frame:")
    for r in cen:
        print(f"  {r['measure']:34s} {r['n_papers']:>4}  ({r['share_of_frame']:.1%})")

    rows, sent_rows = [], []
    for i, h in enumerate(sample, 1):
        pmcid = h["pmcid"]
        txt = full_text(pmcid)
        if not txt:
            cat, ev = "full text not retrievable", []
        else:
            cat, ev = classify(txt)
        rows.append({"pmcid": pmcid, "pmid": h.get("pmid", ""),
                     "year": h.get("pubYear", ""), "journal": h.get("journalTitle", "")[:60],
                     "title": (h.get("title") or "")[:140], "category": cat,
                     "n_chars": len(txt or "")})
        for s in ev:
            sent_rows.append({"pmcid": pmcid, "category": cat, "sentence": s[:400]})
        print(f"  [{i}/{len(sample)}] {pmcid}: {cat}")
        time.sleep(0.4)

    df = pd.DataFrame(rows)
    save_table(df, "e14_practice_survey")
    save_table(pd.DataFrame(sent_rows), "e14_practice_sentences")

    read = df[~df.category.isin(["full text not retrievable"])]
    summ = (read.category.value_counts().rename_axis("category")
            .reset_index(name="n_papers"))
    summ["share_of_read"] = (summ.n_papers / len(read)).round(4)
    summ["frame_size"] = len(hits)
    summ["sampled"] = len(sample)
    summ["read"] = len(read)
    import pandas as _pd
    save_table(_pd.DataFrame(cen), "e14_practice_census")
    save_table(_pd.DataFrame([{"pmcid": k, "applies_PI_to": v[0], "note": v[1]}
                              for k, v in ADJUDICATED.items()]),
               "e14_practice_pi_papers")
    p = save_table(summ, "e14_practice_summary")
    print(f"\n{summ.to_string(index=False)}\nwrote {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
