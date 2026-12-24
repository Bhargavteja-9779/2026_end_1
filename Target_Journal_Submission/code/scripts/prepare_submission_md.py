#!/usr/bin/env python3
"""Turn the working manuscript into a submission-ready markdown file.

Three transformations, all mechanical so that nothing is maintained by hand:

  1. Drop the internal scaffolding note. The working file carries a line recording that
     every number comes from a result file; that is a note to ourselves and has no place
     in a manuscript sent to an editor.
  2. Convert ``[authorYEARword]`` citation keys to numbered citations in order of first
     appearance, merging adjacent ones (``[3, 4]``). Numbered (Vancouver-style) citation
     is the common convention in this field. The journal's own reference style could not
     be verified - its author guidelines return HTTP 403 to automated requests - so this
     is a reasonable default a human must confirm, and it is recorded as such in the
     submission checklist.
  3. Append the numbered reference list, built from ``references.json`` in citation
     order. The working file has inline keys and no bibliography; a submission needs one.

Writes manuscript/manuscript_submission.md and prints a short report.
"""
from __future__ import annotations

import json
import os
import re
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PKG = os.path.dirname(HERE)
SRC = os.path.join(PKG, "manuscript", "manuscript_v1.md")
REFS = os.path.join(PKG, "manuscript", "references.json")
OUT = os.path.join(PKG, "manuscript", "manuscript_submission.md")
SUP_SRC = os.path.join(PKG, "manuscript", "supplementary.md")
SUP_OUT = os.path.join(PKG, "manuscript", "supplementary_submission.md")

KEY = re.compile(r"^[a-zA-Z][a-zA-Z0-9]*\d{4}[a-zA-Z0-9]*$")
SCAFFOLD = [
    re.compile(r"\*\*Manuscript version 1\*\*.*?`tables/`\.\s*", re.S),
    # Pointers to the working draft's companion file: internal, not for an editor.
    re.compile(r"\*\(full text in `[^`]+`[^)]*\)\*\s*\n?"),
    re.compile(r"\*\(as in `[^`]+`[^)]*\)\*\s*\n?"),
]


def format_reference(e: dict, n: int) -> str:
    """One numbered reference line. Fields absent from the record are simply omitted.

    Authors come from the list fetched from Crossref by ``enrich_references.py``. A blanket
    "<first author> et al." is wrong for the single- and two-author works in this list, so
    up to three names are given in full and only a longer list is abbreviated. Where no
    author list could be fetched (no DOI), the entry falls back to the stored first author
    and is marked, rather than inventing co-authors.
    """
    authors = e.get("authors")
    if authors:
        who = ", ".join(authors) if len(authors) <= 3 else ", ".join(authors[:3]) + ", et al."
    else:
        who = f"{e.get('first_author', '?')} [author list unverified]"
    bits = [f"{n}. {who.rstrip('.')}."]
    bits.append(f"{e['title'].rstrip('.')}.")
    if e.get("journal"):
        bits.append(f"*{e['journal']}*")
    if e.get("year"):
        bits[-1] = bits[-1] + f" {e['year']};" if e.get("journal") else f"{e['year']};"
    line = " ".join(bits).rstrip(";") + "."
    if e.get("doi"):
        line += f" doi:{e['doi']}"
    return line


def main() -> int:
    text = open(SRC, encoding="utf-8").read()
    refs = {e["key"]: e for e in json.load(open(REFS))}

    for pat in SCAFFOLD:
        text, n = pat.subn("", text)
        if n == 0:
            print(f"WARNING: scaffolding pattern matched nothing: {pat.pattern[:40]}",
                  file=sys.stderr)

    order: list[str] = []

    def renumber(m: re.Match) -> str:
        inner = m.group(1)
        parts = [p.strip() for p in re.split(r"[;,]", inner)]
        if not parts or not all(KEY.match(p) for p in parts):
            return m.group(0)                       # not a citation; leave alone
        nums = []
        for p in parts:
            if p not in refs:
                raise SystemExit(f"citation {p!r} is not in references.json")
            if p not in order:
                order.append(p)
            nums.append(order.index(p) + 1)
        return "[" + ", ".join(str(n) for n in nums) + "]"

    # Flatten citations that wrap across lines before numbering them.
    text = re.sub(r"\[([^\]\[]+)\]",
                  lambda m: "[" + re.sub(r"\s+", " ", m.group(1)) + "]", text)
    text = re.sub(r"\[([^\]\[]+)\]", renumber, text)

    # The supplement is numbered against the SAME order, so [12] means the same work in
    # both documents. Its citations are appended only if the main text never used them.
    sup = None
    if os.path.exists(SUP_SRC):
        sup = open(SUP_SRC, encoding="utf-8").read()
        sup = re.sub(r"\[([^\]\[]+)\]",
                     lambda m: "[" + re.sub(r"\s+", " ", m.group(1)) + "]", sup)
        sup = re.sub(r"\[([^\]\[]+)\]", renumber, sup)

    uncited = sorted(set(refs) - set(order))
    if uncited:
        raise SystemExit(f"references defined but never cited: {uncited}")

    lines = ["", "---", "", "## References", ""]
    lines += [format_reference(refs[k], i + 1) + "" for i, k in enumerate(order)]
    text = text.rstrip() + "\n" + "\n\n".join(lines) + "\n"

    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"wrote {OUT}: {len(order)} references numbered in citation order")

    if sup is not None:
        with open(SUP_OUT, "w", encoding="utf-8") as fh:
            fh.write(sup.rstrip() + "\n")
        print(f"wrote {SUP_OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
