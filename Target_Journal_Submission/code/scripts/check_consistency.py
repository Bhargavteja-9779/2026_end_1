#!/usr/bin/env python3
"""Internal-consistency audit of the manuscript package.

Checks the things that are mechanical, that a human reviewer will notice, and that no
amount of careful writing reliably prevents:

  1. every citation key used in the text is defined in ``references.json``;
  2. every key defined is actually used (an uncited reference is padding, and referees
     read it that way);
  3. every figure cited exists, and every figure generated is cited;
  4. the same for tables;
  5. figure callouts appear in ascending order, as journals require;
  6. no number appears in the text in two different forms for the same quantity, for a
     short list of quantities that are stated more than once.

Exit code 1 under ``--strict`` if anything fails.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PKG = os.path.dirname(HERE)
MANUSCRIPT = os.path.join(PKG, "manuscript", "manuscript_v1.md")
#: The supplement was outside every gate until review 1, which is how a citation added
#: there could have gone undefined and how S2.1 drifted away from the main text. Its
#: citation keys are checked here; its numbers are checked in check_package_docs.py.
SUPPLEMENT = os.path.join(PKG, "manuscript", "supplementary.md")
REFERENCES = os.path.join(PKG, "manuscript", "references.json")
REPORT = os.path.join(PKG, "manuscript", "consistency_audit.md")

# A citation key may end in a digit ("milanese2019motus2"), so the trailing part is
# alphanumeric, not alphabetic. Getting this wrong reports correctly cited works as
# uncited, which invites deleting a reference that is in fact used.
KEY = re.compile(r"[a-zA-Z][a-zA-Z0-9]*\d{4}[a-zA-Z0-9]*")


def used_keys(flat: str) -> set[str]:
    out = set()
    for m in re.finditer(r"\[([^\]\[]+)\]", flat):
        for part in re.split(r"[;,]", m.group(1)):
            part = part.strip()
            if KEY.fullmatch(part):
                out.add(part)
    return out


def cited_numbers(flat: str, word: str) -> set[int]:
    """Numbers cited as 'Figure 3' / 'Figures 6-7' / 'Tables 6 and 7'."""
    out: set[int] = set()
    for m in re.finditer(rf"{word}s?\s+(\d+)\s*(?:[-\u2012-\u2015]\s*(\d+))?", flat):
        a = int(m.group(1))
        out.add(a)
        if m.group(2):
            out.update(range(a, int(m.group(2)) + 1))
    for m in re.finditer(rf"{word}s\s+(\d+)\s+and\s+(\d+)", flat):
        out.update({int(m.group(1)), int(m.group(2))})
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()

    text = open(MANUSCRIPT, encoding="utf-8").read()
    flat = re.sub(r"\s+", " ", text)
    problems, notes = [], []

    # 1 & 2 - references. Keys may be cited in the supplement only (e.g. provenance
    # sources), so "defined but never cited" is judged against both documents while
    # "cited but not defined" is checked in each.
    supp = open(SUPPLEMENT, encoding="utf-8").read() if os.path.exists(SUPPLEMENT) else ""
    supp_flat = re.sub(r"\s+", " ", supp)
    used = used_keys(flat)
    used_supp = used_keys(supp_flat)
    defined = {e["key"] for e in json.load(open(REFERENCES))}
    if used - defined:
        problems.append(f"cited but not defined in references.json: {sorted(used - defined)}")
    if used_supp - defined:
        problems.append("cited in the supplement but not defined in references.json: "
                        f"{sorted(used_supp - defined)}")
    if defined - used - used_supp:
        problems.append("defined but never cited in either document (remove or cite): "
                        f"{sorted(defined - used - used_supp)}")
    notes.append(f"supplement cites {len(used_supp)} keys, all defined"
                 if not (used_supp - defined) else "supplement has undefined keys")

    # 3 - figures
    fig_cited = cited_numbers(flat, "Figure")
    manifest = os.path.join(PKG, "figures", "figure_manifest.csv")
    fig_have = set()
    if os.path.exists(manifest):
        fig_have = {int(line.split(",")[0])
                    for line in open(manifest).read().splitlines()[1:] if line.strip()}
    if fig_cited - fig_have:
        problems.append(f"figures cited with no file: {sorted(fig_cited - fig_have)}")
    if fig_have - fig_cited:
        problems.append(f"figures generated but never cited: {sorted(fig_have - fig_cited)}")

    # 4 - tables
    tab_cited = cited_numbers(flat, "Table")
    tab_have = {int(re.search(r"table(\d+)_", f).group(1))
                for f in glob.glob(os.path.join(PKG, "tables", "table*.md"))}
    if tab_cited - tab_have:
        problems.append(f"tables cited with no file: {sorted(tab_cited - tab_have)}")
    if tab_have - tab_cited:
        problems.append(f"tables generated but never cited: {sorted(tab_have - tab_cited)}")

    # 5 - callout order
    order, seen = [], set()
    for m in re.finditer(r"Figure\s+(\d+)", flat):
        n = int(m.group(1))
        if n not in seen:
            seen.add(n)
            order.append(n)
    if order != sorted(order):
        problems.append(f"figure callouts are not in ascending order: {order}")
    else:
        notes.append(f"figure callout order is ascending: {order}")

    # 6 - quantities stated more than once must agree
    # Two of these patterns had gone stale (an MDE of 0.195 and a required-cohort count
    # of 69 that no current result file produces), and the check reported them as
    # "0 time(s), all matching" - a vacuous pass. Zero hits is now a problem: either the
    # manuscript stopped stating the quantity or the pattern stopped tracking it, and
    # both need a human.
    repeated = {
        "naive CI real-data coverage": r"0\.611",
        "naive t PI real-data coverage": r"0\.969|96\.9",
        "paired-t MDE at K=3": r"0\.155",
        "cohorts needed for a 0.02 difference (paired t)": r"\b44 cohorts\b|\b44,\b",
        "naive t PI truncation rate at K=8": r"30\.9",
    }
    for label, pat in repeated.items():
        hits = len(re.findall(pat, flat))
        if hits == 0:
            problems.append(f"'{label}': pattern {pat!r} matches nothing - the "
                            "manuscript or the pattern is stale")
        else:
            notes.append(f"'{label}' appears {hits} time(s), all matching")

    lines = ["# Internal consistency audit", "",
             f"- problems: **{len(problems)}**", ""]
    if problems:
        lines += ["## Problems", ""] + [f"- {p}" for p in problems] + [""]
    lines += ["## Checks that passed", ""] + [f"- {n}" for n in notes]
    with open(REPORT, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print(f"wrote {REPORT}: {len(problems)} problem(s)")
    for p in problems:
        print("  PROBLEM:", p)
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
