"""E3 - Does a next-cohort interval actually cover the next cohort? (RQ3, real data)

Validation design (nested cohort hold-out). Predicting cohort j's performance from
LOCO results that were themselves computed with cohort j inside the training sets
would leak j into its own prediction. So for each task, model and each cohort j:

  1. remove cohort j from the collection entirely;
  2. run LOCO *within* the remaining S = K-1 cohorts (each model trained on |S|-1);
  3. build every interval procedure from those |S| estimates and variances;
  4. fit the deployed model on all of S and evaluate it on cohort j;
  5. record whether each interval covered cohort j's realised AUROC.

Step 4 is exactly what deployment looks like, so the realised value is the honest
target. Because cohort j's own sampling variance is part of that realised value, the
OBSERVED-target procedures are the ones that can be calibrated here; the TRUE-target
procedures are expected to under-cover and are reported for that contrast.

Nested hyperparameter selection is switched off in this experiment (it would multiply
the number of fits by the grid size for every one of the K outer repetitions); E7
checks on one task that this choice does not change the conclusions.

Outputs
  results/e3_coverage_real.csv      one row per (task, model, seed, cohort, procedure)
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco
from src.evaluation.metrics import auroc, delong_variance
from src.models.zoo import build_pipeline, predict_scores, seeds_for
from src.statistics.intervals import ALL_PROCEDURES, cluster_coverage
from src.training.runner import (Config, get_logger, load_task_cohorts, save_table,
                                 ensure_dirs)

LOG = get_logger("e3_coverage_real")


def _one(task: str, model: str, seed: int, j_name: str, cfg: Config):
    cohorts = load_task_cohorts(task)
    S = [c for c in cohorts if c.name != j_name]
    j = next(c for c in cohorts if c.name == j_name)
    if len(S) < 3 or len(np.unique(j.y)) < 2:
        return []

    inner, _ = run_loco(S, model, transform=cfg.transform, seed=seed, nested=False,
                        min_prevalence=cfg.min_prevalence, store_predictions=False)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return []

    # deployed model: trained on every cohort except the future one
    Xtr = np.vstack([c.X for c in S]); ytr = np.concatenate([c.y for c in S])
    pipe = build_pipeline(model, cfg.transform, seed, cfg.min_prevalence)
    pipe.fit(Xtr, ytr)
    sc = predict_scores(pipe, j.X)
    realised = float(auroc(j.y, sc))
    realised_var = float(delong_variance(j.y, sc))

    rows = []
    for pname, fn in ALL_PROCEDURES.items():
        kw = {"alpha": cfg.alpha, "bounded": cfg.bounded_intervals}
        if pname in ("re_pi", "re_pi_hksj", "ncpi"):
            kw["method"] = cfg.tau2_method
        if pname == "bootstrap_pi":
            kw["n_boot"] = cfg.n_boot; kw["seed"] = seed
        iv = fn(theta, s2, **kw)
        rows.append({"task": task, "model": model, "seed": seed, "future_cohort": j_name,
                     "procedure": pname, "target": iv.target, "k_used": int(len(theta)),
                     "lower": iv.lower, "upper": iv.upper, "centre": iv.centre,
                     "width": iv.width, "realised_auroc": realised,
                     "realised_var_delong": realised_var,
                     "covered": int(iv.covers(realised)),
                     "inner_mean": float(np.mean(theta)),
                     "inner_sd": float(np.std(theta, ddof=1)),
                     "n_future": int(j.n), "prevalence_future": round(float(j.y.mean()), 4)})
    return rows


def run(cfg: Config) -> dict:
    ensure_dirs()
    jobs = []
    for task in cfg.tasks:
        cohorts = load_task_cohorts(task)
        if len(cohorts) < 4:         # need K-1 >= 3 inner cohorts
            LOG.info("E3: skipping %s (K=%d, needs >=4)", task, len(cohorts))
            continue
        for model in cfg.models:
            for seed in seeds_for(model, cfg.seeds):
                for c in cohorts:
                    jobs.append((task, model, seed, c.name))
    LOG.info("E3: %d held-out-cohort evaluations", len(jobs))
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_one)(t, m, s, j, cfg) for t, m, s, j in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    p = save_table(df, "e3_coverage_real")

    # Coverage summary with a cluster bootstrap over held-out cohorts.
    #
    # Each held-out cohort is evaluated once per (model family, seed), so the coverage
    # indicators are not independent: whether an interval contains a cohort's AUROC is
    # driven mainly by the cohort. A Wilson interval over all evaluations would treat
    # ~23 repeats of each cohort as 23 independent trials and understate the uncertainty
    # by roughly a factor of three. The cohort is therefore the resampling unit.
    x = df[df.model != "prevalence"].copy()
    x["cluster"] = x["task"] + "::" + x["future_cohort"]
    rows = []
    for proc, g in x.groupby("procedure"):
        c = cluster_coverage(g["covered"].to_numpy(), g["cluster"].to_numpy(),
                             alpha=cfg.alpha, seed=0)
        rows.append({"procedure": proc, "n_evaluations": c["n"],
                     "n_cohorts": c["n_clusters"], "coverage": c["coverage"],
                     "cluster_lo": c["coverage_lo"], "cluster_hi": c["coverage_hi"],
                     "mean_width": float(g["width"].mean()),
                     "median_width": float(g["width"].median())})
        for k, gk in g.groupby("k_used"):
            ck = cluster_coverage(gk["covered"].to_numpy(), gk["cluster"].to_numpy(),
                                  alpha=cfg.alpha, seed=0)
            rows[-1][f"coverage_k{int(k)}"] = ck["coverage"]
    p2 = save_table(pd.DataFrame(rows), "e3_coverage_summary")

    LOG.info("E3 wrote %s (%d rows) and %s", p, len(df), p2)
    return {"rows": len(df), "summary_rows": len(rows)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
