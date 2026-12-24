#!/usr/bin/env python3
"""Check the built PDF for markdown and LaTeX that leaked through the converter.

Why this exists. The DOCX converter once mis-parsed a single-line ``$$...$$`` equation as
the *opening* of a multi-line block, swallowed every following paragraph up to the next
display equation, and rendered two whole sections as one centred italic blob with raw
``###`` and ``**`` on the page. The OOXML schema validator passed it. The word count was
98.3% of the source, so nothing looked lost. It was caught only by rendering a page and
looking at it - and it had already been shipped in a version declared ready, because the
pages that were spot-checked happened not to include it.

Spot-checking pages does not scale and does not catch this. Scanning the text layer of
every page does, so that is what this does. Run it after every build.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT = os.path.join(PKG, "submission", "Final_Manuscript.pdf")

#: Things that must never reach the page. Each is (label, pattern, note).
LEAKS = [
    ("LaTeX math delimiter", r"\$", "unconverted inline or display maths"),
    ("markdown heading", r"(?m)^\s*#{1,6}\s", "a heading rendered as body text"),
    ("markdown bold/italic", r"\*\*|(?<![\w*])\*(?![\s*])", "emphasis markers not applied"),
    ("markdown table pipe", r"(?m)^\s*\|", "a table rendered as text"),
    ("LaTeX command", r"\\[a-zA-Z]{2,}", "an untranslated LaTeX command"),
    # Subscripts and superscripts were the defect this scanner missed on its first
    # outing: the paper's central formula rendered as "t_(K-1, 1-a/2) s\u221a{1 + 1/K}"
    # because Unicode has no subscript for an uppercase letter and the converter fell
    # back to literal text. The page looked like LaTeX and every other check passed.
    ("unconverted script", r"[_^]\{", "a sub/superscript still in LaTeX braces"),
    ("script fallback", r"[_^]\(", "a sub/superscript degraded to parenthesised text"),
    ("radical with braces", r"\u221a\s*\{", "a square root whose argument kept its braces"),
    ("script on a symbol", r"[\u0302\u0304\u03b1-\u03c9][_^]",
     "a script attached to a Greek or accented symbol left as literal text"),
    ("markdown rule", r"(?m)^\s*-{3,}\s*$", "a horizontal rule rendered as text"),
    ("citation key", r"\[[a-z]+\d{4}[a-z0-9]*\]", "an unnumbered citation key"),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf", nargs="?", default=DEFAULT)
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()

    if not os.path.exists(args.pdf):
        print(f"no such file: {args.pdf}", file=sys.stderr)
        return 1

    n_pages = 0
    out = subprocess.run(["pdfinfo", args.pdf], capture_output=True, text=True).stdout
    m = re.search(r"Pages:\s+(\d+)", out)
    if m:
        n_pages = int(m.group(1))

    problems = []
    for page in range(1, n_pages + 1):
        txt = subprocess.run(
            ["pdftotext", "-f", str(page), "-l", str(page), args.pdf, "-"],
            capture_output=True, text=True).stdout
        for label, pat, note in LEAKS:
            hits = re.findall(pat, txt)
            if hits:
                sample = re.sub(r"\s+", " ", " ".join(str(h) for h in hits[:4]))[:60]
                problems.append(f"page {page}: {label} x{len(hits)} ({note}) e.g. {sample!r}")

    print(f"scanned {n_pages} pages of {os.path.basename(args.pdf)}: "
          f"{len(problems)} problem(s)")
    for p in problems[:40]:
        print("  PROBLEM:", p)
    if len(problems) > 40:
        print(f"  ... and {len(problems) - 40} more")
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
