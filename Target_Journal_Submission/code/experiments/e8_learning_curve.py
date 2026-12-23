"""E8 - Cohort learning curve and deployment bias on real data (RQ5).

LOCO fits a model on K-1 cohorts, but the model a practitioner deploys is fitted on all
K. LOCO therefore reports performance at the wrong training-set size, and the gap is
never quantified in the multi-cohort omics literature.

This experiment measures the gap's ingredients directly on the real cohorts:

  * ``cohort_learning_curve`` - held-out AUROC as a function of the NUMBER of training
    cohorts m = 1..K-1, with several random subsets drawn per m. This is the empirical
    curve mu(m); its slope near m = K-1 is what the correction extrapolates.
  * ``estimate_deployment_delta`` - the extrapolated one-step gain
    delta = mu(K) - mu(K-1) under a log-linear fit, reported together with the fitted
    slope and the raw means at m = K-2 and m = K-1 so a reader can judge the
    extrapolation rather than take it on trust.

Only two model families are run. The object of study is how performance scales with
cohort COUNT, not which classifier wins, and the curve requires O(K * n_draws) fits per
held-out cohort per family. ``logreg_l2`` is the pre-specified primary family and
``random_forest`` is the one family whose output depends on the seed, so running both
shows the curve is not an artifact of a single estimator class.

Outputs
  results/e8_learning_curve.csv    one row per (task, model, held-out cohort, m, draw)
  results/e8_deployment_delta.csv  one row per (task, model): delta, slope, raw means
"""
from __future__ import annotations

import os
import sys

import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import cohort_learning_curve, estimate_deployment_delta
from src.training.runner import (Config, results_dir, get_logger, load_task_cohorts,
                                 save_table, ensure_dirs)

LOG = get_logger("e8_learning_curve")

#: families run for the curve; see the module docstring for why these two
CURVE_MODELS = ["logreg_l2", "random_forest"]


def _one(task: str, model: str, cfg: Config):
    cohorts = load_task_cohorts(task)
    if len(cohorts) < 3:
        return [], None
    rows = cohort_learning_curve(cohorts, model, transform=cfg.transform, seed=0,
                                 n_draws=cfg.learning_curve_draws,
                                 min_prevalence=cfg.min_prevalence)
    delta = estimate_deployment_delta(cohorts, model, transform=cfg.transform, seed=0,
                                      min_prevalence=cfg.min_prevalence)
    delta = {"task": task, "model": model, "K": len(cohorts), **delta}
    return rows, delta


def run(cfg: Config) -> dict:
    ensure_dirs()
    models = [m for m in CURVE_MODELS if m in cfg.models] or CURVE_MODELS[:1]
    jobs = [(t, m) for t in cfg.tasks for m in models]
    LOG.info("E8: %d (task, model) cohort learning curves", len(jobs))

    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_one)(t, m, cfg) for t, m in jobs)

    curve_rows, deltas = [], []
    for rows, d in out:
        curve_rows += rows
        if d is not None:
            deltas.append(d)

    df = pd.DataFrame(curve_rows)
    p1 = save_table(df, "e8_learning_curve")
    p2 = save_table(pd.DataFrame(deltas), "e8_deployment_delta")
    LOG.info("E8 wrote %s (%d rows) and %s (%d rows)", p1, len(df), p2, len(deltas))
    return {"curve_rows": len(df), "delta_rows": len(deltas), "paths": [p1, p2]}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
