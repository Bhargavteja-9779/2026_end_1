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
        sys.path.insert(0, os.path.join(PKG, "code"))
        from src.statistics.views import e7_variance_estimator_table
        d = pd.read_csv(e7)
        # The subsetting rule is shared with the claim audit rather than restated here:
        # the main text and this supplement drifted apart precisely because the same
        # comparison was recomputed twice from two copies of the logic.
        w = e7_variance_estimator_table(d)
        t["ve_configs"] = len(w)
        for est, key in (("delong", "tau_delong"), ("bootstrap", "tau_bootstrap"),
                         ("hanley_mcneil", "tau_hanley")):
            t[key] = round(float(w[est].median()), 4)
        t["tau_maxdiff"] = round(float(max((w["delong"] - w[c]).abs().max()
                                           for c in ("bootstrap", "hanley_mcneil"))), 4)

        # S2.2: each arm's tau, on the AUROC scale under the primary estimator with every
        # other knob at default, de-duplicated. The published table had been pooled across
        # `scale`, mixing AUROC-unit and logit-unit tau - which S2.3 itself forbids - and
        # no single pooling reproduced all of its values.
        a = d[(d["scale"] == "auroc") & (d["method"] == "paule_mandel")
              & (d["variance_estimator"] == "delong") & (d["nested"] == 0)
              & (d["feature_space"] == "union")]
        cols = ["task", "model", "seed", "transform", "min_prevalence", "subsample",
                "tau", "i2", "noise_fraction_of_implied"]
        u = a[cols].drop_duplicates()

        def arm(tr, mp, ss):
            return u[(u["transform"] == tr) & (u["min_prevalence"] == mp)
                     & (u["subsample"] == ss)]

        for name, (tr, mp, ss) in {"arm_log": ("log", 0.05, 0),
                                   "arm_clr": ("clr", 0.05, 0),
                                   "arm_rank": ("rank", 0.05, 0),
                                   "arm_prev0": ("log", 0.0, 0),
                                   "arm_prev20": ("log", 0.20, 0),
                                   "arm_sub50": ("log", 0.05, 50)}.items():
            g = arm(tr, mp, ss)
            t[name] = round(float(g["tau"].median()), 3)
            t[name + "_k"] = len(g)
        t["arm_sub50_noise"] = round(
            float(arm("log", 0.05, 50)["noise_fraction_of_implied"].median()), 3)

    # S1: the Wilson interval is not stored anywhere, so it is recomputed here from the
    # same coverage and trial count the cluster bootstrap used.
    e3 = os.path.join(PKG, "results", "e3_coverage_summary.csv")
    if os.path.exists(e3):
        import math

        import pandas as pd
        from scipy.stats import norm
        r = pd.read_csv(e3).query("procedure == 'naive_ci'").iloc[0]
        n, pp, z = int(r.n_evaluations), float(r.coverage), float(norm.ppf(0.975))
        den = 1 + z * z / n
        ctr = (pp + z * z / (2 * n)) / den
        half = z * math.sqrt(pp * (1 - pp) / n + z * z / (4 * n * n)) / den
        t["wilson_width"] = round(2 * half, 3)
        t["cluster_width"] = round(float(r.cluster_hi) - float(r.cluster_lo), 3)
        t["n_evaluations"] = n
        t["e3_auroc_clip"] = round(float(pd.read_csv(e3).set_index("procedure")
                                        .loc["naive_pi", "clip_rate"]), 3)

    # S2.3's logit-scale arms, added in revision. The supplement was ungated once before,
    # which is how the S2.1 triple drifted; these are gated from the start.
    e3s = os.path.join(PKG, "results", "e3_coverage_summary.csv")
    e13s = os.path.join(PKG, "results", "e13_tb_summary.csv")
    e4s = os.path.join(PKG, "results", "e4_coverage_sim_summary.csv")
    if os.path.exists(e3s) and os.path.exists(e13s) and os.path.exists(e4s):
        import pandas as pd
        a = pd.read_csv(e3s).set_index("procedure")
        b = pd.read_csv(e13s).set_index("procedure")
        t["logit_cov_micro"] = round(float(a.loc["naive_pi_logit", "coverage"]), 3)
        t["logit_cov_tb"] = round(float(b.loc["naive_pi_logit", "coverage"]), 3)
        t["logit_width_micro"] = round(float(a.loc["naive_pi_logit", "mean_width"]), 3)
        t["logit_width_tb"] = round(float(b.loc["naive_pi_logit", "mean_width"]), 3)
        t["logit_clip_micro"] = round(float(a.loc["naive_pi_logit", "clip_rate"]), 3)
        t["re_logit_cov_micro"] = round(float(a.loc["re_pi_logit", "coverage"]), 3)
        t["re_logit_cov_tb"] = round(float(b.loc["re_pi_logit", "coverage"]), 3)
        d = pd.read_csv(e4s)
        d = d[~d.setting.str.contains("effects")]
        cols = ["coverage_observed", "coverage_true", "coverage_mu"]
        g1 = d[d.procedure == "naive_pi"].groupby("K")[cols].mean()
        g2 = d[d.procedure == "naive_pi_logit"].groupby("K")[cols].mean()
        t["logit_sim_maxdiff"] = round(float((g1 - g2).abs().max().max()), 4)
        t["logit_sim_clip_k3"] = round(float(d[(d.procedure == "naive_pi_logit")
                                               & (d.K == 3)].clip_rate.mean()), 3)
        t["auroc_sim_clip_k3"] = round(float(d[(d.procedure == "naive_pi")
                                               & (d.K == 3)].clip_rate.mean()), 3)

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
    ("manuscript/supplementary.md", r"\| log transform \| (\d+\.\d+) \| (?:\d+)", "arm_log"),
    ("manuscript/supplementary.md", r"\| log transform \| \d+\.\d+ \| \d+\.\d+ \| (\d+)", "arm_log_k"),
    ("manuscript/supplementary.md", r"\| CLR transform \| (\d+\.\d+) \|", "arm_clr"),
    ("manuscript/supplementary.md", r"\| rank transform \| (\d+\.\d+) \|", "arm_rank"),
    ("manuscript/supplementary.md", r"\| prevalence filter off \| (\d+\.\d+) \|", "arm_prev0"),
    ("manuscript/supplementary.md", r"\| prevalence filter off \| \d+\.\d+ \| \d+\.\d+ \| (\d+)",
     "arm_prev0_k"),
    ("manuscript/supplementary.md", r"\| prevalence filter 20% \| (\d+\.\d+) \|", "arm_prev20"),
    ("manuscript/supplementary.md", r"n=50\$ \| (\d+\.\d+) \|", "arm_sub50"),
    ("manuscript/supplementary.md", r"noise share (\d+\.\d+)", "arm_sub50_noise"),
    # S2.3, the logit-scale arms.
    ("manuscript/supplementary.md",
     r"logit-scale \$t\$ PI covers (\d\.\d+)\s*\n?\s*\[0\.938", "logit_cov_micro"),
    ("manuscript/supplementary.md",
     r"transcriptome corpus\s*\n?\s*(\d\.\d+) against 0\.906", "logit_cov_tb"),
    ("manuscript/supplementary.md",
     r"agree to within (\d\.\d+) at every", "logit_sim_maxdiff"),
    ("manuscript/supplementary.md",
     r"truncated, in any design: (\d\.\d+)\s*\n?\s*against", "logit_clip_micro"),
    ("manuscript/supplementary.md",
     r"against (\d\.\d+) of the AUROC-scale intervals", "e3_auroc_clip"),
    ("manuscript/supplementary.md",
     r"and 0\.000 against (\d\.\d+) at \$K=3\$", "auroc_sim_clip_k3"),
    ("manuscript/supplementary.md",
     r"5% narrower on the microbiome\s*\n?\s*corpus \((\d\.\d+) against", "logit_width_micro"),
    ("manuscript/supplementary.md",
     r"\*\*wider\*\* on the transcriptome corpus \((\d\.\d+) against", "logit_width_tb"),
    ("manuscript/supplementary.md",
     r"`re_pi_logit` covers (\d\.\d+) \(microbiome\)", "re_logit_cov_micro"),
    ("manuscript/supplementary.md",
     r"and (\d\.\d+) \(transcriptome\) against", "re_logit_cov_tb"),
    ("manuscript/supplementary.md", r"\(width (\d+\.\d+)\) against the cluster",
     "wilson_width"),
    ("manuscript/supplementary.md", r"cluster bootstrap's [\d.–-]+ \(width (\d+\.\d+)\)",
     "cluster_width"),
    ("manuscript/supplementary.md", r"The (\d+) evaluations are", "n_evaluations"),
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
