"""E15 - Does coverage degrade with cohort count *within a single task*? (RQ1, RQ3)

Section 3.3 reported the confidence interval's coverage of the next cohort falling from
0.848 at three cohorts to 0.488 at eight and called it the decisive observation. That
table is confounded: in the E3 design the number of cohorts available to build an interval
is K-1 for the task, and no two tasks share a K. Every k=3 evaluation is the Crohn's 16S
task and every k=8 is the shotgun CRC task, so the four columns are four different
diseases, assays and feature spaces - and the task with the most cohorts also happens to be
the one with the most heterogeneity (tau-hat 0.058, I^2 0.583, against 0.000 and 0.000 for
Crohn's). The apparent trend is exactly what that confound would produce on its own.

This experiment removes the confound. Within one task, one assay and one model-seed, it
takes the |S| inner LOCO estimates E3 already computed for a held-out cohort j and builds
each interval from a random subset of K' of them, for every K' the task allows. The target
- cohort j's realised AUROC under a model fitted on all of S - is held fixed, and so are
the task, the feature space and the between-cohort heterogeneity. The only thing that
varies is how many cohort estimates went into the interval.

Holding the target fixed is deliberate. The mechanism the paper claims is a property of
the *interval*: a confidence interval for the mean narrows as 1/sqrt(K') while next-cohort
uncertainty converges to tau. Refitting the deployed model on each K' subset as well would
re-introduce a second effect - a model trained on three cohorts is worse than one trained
on eight - and confound the interval's behaviour with the learner's. What this design
therefore measures is the interval's cohort-count dependence at fixed data, which is the
claim; it is not a simulation of running the whole study at a smaller K.

No model is refitted: E3 writes its inner (theta, s2) vectors to
``results/e3_inner_estimates.csv`` precisely so this analysis is a re-analysis of the same
fits rather than a second experiment with its own sampling noise.

Subset draws are seeded from a fixed formula, set before the run:
``seed = 15_000_000 + 7919*hash_of_row + 13*K' + rep``.

Outputs
  results/e15_within_task_k.csv      one row per (task, model, seed, cohort, K', rep, proc)
  results/e15_within_task_summary.csv  coverage and width vs K', per task and procedure
"""
from __future__ import annotations

import os
import sys
import zlib

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.statistics.intervals import ALL_PROCEDURES, cluster_coverage
from src.training.runner import (Config, get_logger, results_dir, save_table,
                                 ensure_dirs)

LOG = get_logger("e15_within_task_k")

#: Subsets drawn per (row, K'). Enough that the subset draw is not itself the noise, and
#: small enough that the whole analysis stays a few seconds of arithmetic.
N_SUBSETS = 20
#: The smallest cohort count an interval can be built from in this study.
K_MIN = 3


def _parse(v: str) -> np.ndarray:
    return np.array([float(x) for x in str(v).split(";")], dtype=float)


def _row_seed(task: str, model: str, seed: int, cohort: str, kp: int, rep: int) -> int:
    h = zlib.crc32(f"{task}|{model}|{seed}|{cohort}".encode())
    return int(15_000_000 + 7919 * (h % 100_000) + 13 * kp + rep)


def run(cfg: Config) -> dict:
    ensure_dirs()
    p = os.path.join(results_dir(), "e3_inner_estimates.csv")
    if not os.path.exists(p):
        LOG.warning("E15: %s not found - run stage e3 first", p)
        return {"rows": 0, "note": "e3_inner_estimates.csv absent"}
    src = pd.read_csv(p)
    src = src[src.model != "prevalence"]          # the degenerate baseline, as in E3
    LOG.info("E15: %d inner estimate vectors over %d tasks",
             len(src), src.task.nunique())

    rows = []
    for r in src.itertuples(index=False):
        theta = _parse(r.inner_theta)
        s2 = _parse(r.inner_s2)
        k_inner = len(theta)
        if k_inner < K_MIN:
            continue
        for kp in range(K_MIN, k_inner + 1):
            n_rep = 1 if kp == k_inner else N_SUBSETS
            for rep in range(n_rep):
                rng = np.random.default_rng(
                    _row_seed(r.task, r.model, r.seed, r.future_cohort, kp, rep))
                idx = (np.arange(k_inner) if kp == k_inner
                       else rng.choice(k_inner, kp, replace=False))
                th, sv = theta[idx], s2[idx]
                for pname, fn in ALL_PROCEDURES.items():
                    kw = {"alpha": cfg.alpha, "bounded": cfg.bounded_intervals}
                    if pname in ("re_pi", "re_pi_hksj", "re_pi_logit", "ncpi"):
                        kw["method"] = cfg.tau2_method
                    if pname == "bootstrap_pi":
                        kw["n_boot"] = max(cfg.n_boot // 4, 200)
                        kw["seed"] = int(rng.integers(1 << 30))
                    iv = fn(th, sv, **kw)
                    rows.append({
                        "task": r.task, "model": r.model, "seed": r.seed,
                        "future_cohort": r.future_cohort, "k_inner": k_inner,
                        "k_used": kp, "rep": rep, "procedure": pname,
                        "target": iv.target, "lower": iv.lower, "upper": iv.upper,
                        "width": iv.width, "realised_auroc": r.realised_auroc,
                        "covered": int(iv.covers(r.realised_auroc))})
    df = pd.DataFrame(rows)
    p1 = save_table(df, "e15_within_task_k")

    summ = []
    for (task, proc, kp), g in df.groupby(["task", "procedure", "k_used"]):
        cc = cluster_coverage(g.covered.to_numpy(), g.future_cohort.to_numpy(),
                              alpha=cfg.alpha, n_boot=cfg.n_boot, seed=0)
        summ.append({"task": task, "procedure": proc, "k_used": int(kp),
                     "k_inner": int(g.k_inner.iloc[0]),
                     "n_evaluations": int(len(g)),
                     "n_cohorts": int(g.future_cohort.nunique()),
                     "coverage": cc["coverage"], "cluster_lo": cc["coverage_lo"],
                     "cluster_hi": cc["coverage_hi"],
                     "mean_width": float(g.width.mean())})
    sdf = pd.DataFrame(summ).sort_values(["task", "procedure", "k_used"])
    p2 = save_table(sdf, "e15_within_task_summary")
    LOG.info("E15 wrote %s (%d rows) and %s", p1, len(df), p2)

    big = sdf[sdf.task == "wirbel_crc_species"]
    for proc in ("naive_ci", "naive_pi"):
        q = big[big.procedure == proc]
        if len(q):
            LOG.info("E15 shotgun %s: %s", proc,
                     ", ".join(f"K'={int(a)}:{b:.3f}"
                               for a, b in zip(q.k_used, q.coverage)))
    return {"rows": int(len(df)), "tasks": int(df.task.nunique())}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
