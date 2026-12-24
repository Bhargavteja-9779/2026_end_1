"""Check that the package's summary documents still tell the truth.

`audit_claims.py` gates the manuscript and `check_consistency.py` gates the manuscript
against the figures and tables, but nothing gated FINAL_AUDIT.md, the rejection-risk
report or the submission checklist. They drifted: FINAL_AUDIT claimed 106 verified
claims when there were 111, 56 tests when there were 60, 312 files when there were 356,
13 figures when there were 14, and a 22-page manuscript that had become 27 pages. Every
one of those was found by reading, which is exactly the method that had already let four
wrong symbol mappings through.

Each number below is recomputed from the artifact that defines it. Exits non-zero under
--strict, so it can be a gate rather than a report.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def _text(*parts: str) -> str:
    p = os.path.join(PKG, *parts)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""


def _truth() -> dict[str, int]:
    """The real counts, each from the file that defines it."""
    t: dict[str, int] = {}

    audit = _text("manuscript", "claim_evidence_audit.md")
    m = re.search(r"claims checked:\s*\*\*(\d+)\*\*", audit)
    if m:
        t["claims"] = int(m.group(1))

    man = _text("FILE_MANIFEST.md")
    m = re.search(r"\*\*(\d[\d,]*)\s+files", man)
    if m:
        t["files"] = int(m.group(1).replace(",", ""))

    fig = _text("figures", "figure_manifest.csv")
    rows = [r for r in fig.splitlines()[1:] if r.strip()]
    if rows:
        t["figures"] = len(rows)

    refs = _text("manuscript", "references.json")
    if refs:
        t["references"] = len(json.loads(refs))

    body = _text("manuscript", "manuscript_v1.md")
    if "## 1 Introduction" in body:
        b = body.split("## 1 Introduction")[1].split("**Data availability.**")[0]
        t["words"] = len(re.findall(r"[A-Za-z][A-Za-z'-]*", b))

    # Supplement numbers. The supplement was ungated: content moved out of the audited
    # manuscript into a file nothing checked, and S2.1 drifted to a triple that no single
    # consistent subset of E7 reproduces. These are recomputed from E7 the way the
    # supplement says they are - paired, de-duplicated, one knob varied.
    e7 = os.path.join(PKG, "results", "e7_robustness.csv")
    if os.path.exists(e7):
        import pandas as pd
        d = pd.read_csv(e7)
        b = d[(d["scale"] == "auroc") & (d["method"] == "paule_mandel")
              & (d["subsample"] == 0) & (d["nested"] == 0)
              & (d["feature_space"] == "union")]
        keys = ["task", "model", "seed", "transform", "min_prevalence",
                "variance_estimator"]
        w = (b[keys + ["tau"]].drop_duplicates()
             .set_index(keys)["tau"].unstack("variance_estimator").dropna())
        t["ve_configs"] = len(w)
        for est, key in (("delong", "tau_delong"), ("bootstrap", "tau_bootstrap"),
                         ("hanley_mcneil", "tau_hanley")):
            t[key] = round(float(w[est].median()), 4)
        t["tau_maxdiff"] = round(float(max((w["delong"] - w[c]).abs().max()
                                           for c in ("bootstrap", "hanley_mcneil"))), 4)

    pdf = os.path.join(PKG, "submission", "Final_Manuscript.pdf")
    if os.path.exists(pdf):
        try:
            out = subprocess.run(["pdfinfo", pdf], capture_output=True, text=True,
                                 timeout=60).stdout
            m = re.search(r"Pages:\s+(\d+)", out)
            if m:
                t["pages"] = int(m.group(1))
        except Exception:
            pass
    return t


#: (document, regex capturing one integer, which truth key it must equal).
#: The regexes are deliberately narrow: a loose one would match an unrelated number and
#: "pass" without checking anything.
CHECKS = [
    ("FINAL_AUDIT.md", r"\*\*(\d+)\s*/\s*\d+ verified\*\*", "claims"),
    ("FINAL_AUDIT.md", r"\*\*(\d+) passed, 0 skipped\*\*", "tests"),
    ("FINAL_AUDIT.md", r"\|\s*(\d[\d,]*) files,", "files"),
    ("FINAL_AUDIT.md", r"\|\s*(\d+) PDFs, citation-ordered", "figures"),
    ("FINAL_AUDIT.md", r"(\d+) pages, US Letter", "pages"),
    ("FINAL_AUDIT.md", r"(\d+) numbered references", "references"),
    ("FINAL_AUDIT.md", r"Complete, (\d+) tests", "tests"),
    ("SUBMISSION_CHECKLIST.md", r"\*\*The body is ([\d,]+)\s*\n?\s*words\*\*", "words"),
    ("SUBMISSION_CHECKLIST.md", r"We have (\d+) figures", "figures"),
    ("SUBMISSION_CHECKLIST.md", r"(\d+)\s*\n?\s*references\. No limit", "references"),
    ("SUBMISSION_CHECKLIST.md", r"main document, line-numbered, (\d+) pages", "pages"),
    ("SUBMISSION_CHECKLIST.md", r"recomputed from released result files \((\d+)/", "claims"),
    ("SUBMISSION_CHECKLIST.md", r"Test suite: (\d+) tests", "tests"),
    ("REVIEW/rejection_risk_report.md", r"The body is \*\*([\d,]+) words\*\*", "words"),
    ("manuscript/supplementary.md", r"Across the (\d+) configurations", "ve_configs"),
    ("manuscript/supplementary.md", r"median \$\\hat\\tau\$ is (\d+\.\d+) under DeLong",
     "tau_delong"),
    ("manuscript/supplementary.md", r"(\d+\.\d+) under the bootstrap", "tau_bootstrap"),
    ("manuscript/supplementary.md", r"(\d+\.\d+) under\s*\n?\s*Hanley", "tau_hanley"),
    ("manuscript/supplementary.md",
     r"largest paired\s*\n?\s*difference from DeLong in any single configuration is (\d+\.\d+)",
     "tau_maxdiff"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()

    truth = _truth()
    # The test count is the one number no artifact records, so it is collected here.
    try:
        out = subprocess.run([sys.executable, "-m", "pytest",
                              os.path.join(PKG, "code", "tests"), "-q", "--co"],
                             capture_output=True, text=True, timeout=600).stdout
        m = re.search(r"(\d+) tests? collected", out)
        if m:
            truth["tests"] = int(m.group(1))
    except Exception:
        pass

    problems, checked = [], 0
    for doc, pat, key in CHECKS:
        txt = _text(*doc.split("/"))
        if not txt:
            problems.append(f"{doc}: missing")
            continue
        if key not in truth:
            problems.append(f"{doc}: cannot establish the true value of {key!r}")
            continue
        m = re.search(pat, txt)
        if not m:
            problems.append(
                f"{doc}: no match for {key!r} (pattern {pat!r}) — the wording changed, so "
                f"this number is no longer being checked")
            continue
        raw = m.group(1).replace(",", "")
        claimed = float(raw) if "." in raw else int(raw)
        checked += 1
        if abs(float(claimed) - float(truth[key])) > 1e-9:
            problems.append(
                f"{doc}: says {key} = {claimed}, but it is {truth[key]}")

    print(f"checked {checked} stated numbers across "
          f"{len({d for d, _, _ in CHECKS})} documents: {len(problems)} problem(s)")
    for p in problems:
        print(f"  PROBLEM: {p}")
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
