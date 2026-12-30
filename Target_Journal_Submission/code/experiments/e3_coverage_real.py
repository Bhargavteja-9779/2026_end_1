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

Three things are recorded alongside coverage, because a coverage number alone cannot be
read:

  * ``target`` - which estimand the procedure's construction aims at. The TRUE-target
    procedures omit the new cohort's own sampling variance by design, so on this design,
    whose target is a *measured* AUROC, they are expected to under-cover. Ranking them
    against the OBSERVED-target procedures in one column without saying so compares
    answers to different questions.
  * ``clipped`` / ``wide`` - whether the interval was truncated at a bound of the AUROC
    scale (an interval ending at 0 or 1 cannot fail on that side) and whether its width
    exceeds 0.5. A procedure that degenerates to [0, 1] covers everything, and a reader
    needs to know at which K that happens before using the recipe.
  * ``miss_direction`` - for a miss, whether the realised AUROC fell above the upper bound
    or below the lower one. The interval is centred on LOCO estimates from models trained
    on |S|-1 cohorts while the target comes from a model trained on all of S, so the
    centre is low by the one-step deployment gain and the misses should be asymmetric.
    That is a testable consequence of the design and is reported rather than assumed.

Outputs
  results/e3_coverage_real.csv      one row per (task, model, seed, cohort, procedure)
  results/e3_coverage_summary.csv   per-procedure coverage, width, clipping, target
  results/e3_miss_direction.csv     misses above vs below, per procedure and per K
  results/e3_inner_estimates.csv    the inner LOCO (theta, s2) vector behind each row,
                                    so re-analyses need not refit the models (used by E15)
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
                                 results_dir,
                                 ensure_dirs)

LOG = get_logger("e3_coverage_real")


def _one(task: str, model: str, seed: int, j_name: str, cfg: Config):
    cohorts = load_task_cohorts(task)
    S = [c for c in cohorts if c.name != j_name]
    j = next(c for c in cohorts if c.name == j_name)
    if len(S) < 3 or len(np.unique(j.y)) < 2:
        return [], None

    inner, _ = run_loco(S, model, transform=cfg.transform, seed=seed, nested=False,
                        min_prevalence=cfg.min_prevalence, store_predictions=False)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return [], None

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
                     "clipped": int(iv.lower <= 1e-9 or iv.upper >= 1.0 - 1e-9),
                     "wide": int(iv.width > 0.5),
                     "miss_direction": ("none" if iv.covers(realised)
                                        else ("above" if realised > iv.upper else "below")),
                     "inner_mean": float(np.mean(theta)),
                     "inner_sd": float(np.std(theta, ddof=1)),
                     "n_future": int(j.n), "prevalence_future": round(float(j.y.mean()), 4)})

    # The inner estimates themselves, so any re-analysis of how the interval behaves as a
    # function of the number of cohorts it is built from (E15) can be done without
    # refitting a single model.
    inner_row = {"task": task, "model": model, "seed": seed, "future_cohort": j_name,
                 "k_inner": int(len(theta)),
                 "inner_theta": ";".join(f"{v:.10f}" for v in theta),
                 "inner_s2": ";".join(f"{v:.12g}" for v in s2),
                 "realised_auroc": realised, "realised_var_delong": realised_var,
                 "n_future": int(j.n)}
    return rows, inner_row


def summarise(df: pd.DataFrame, cfg: Config) -> int:
    """Build the two summary tables from the per-evaluation frame.

    Split out of ``run`` so the summaries can be rebuilt from the stored
    ``e3_coverage_real.csv`` without re-fitting 5184 models, which is what
    ``python e3_coverage_real.py full --summary-only`` does. The per-evaluation frame is
    the experiment's primary output and is not touched by that path.
    """
    # Coverage summary with a cluster bootstrap over held-out cohorts.
    #
    # Each held-out cohort is evaluated once per (model family, seed), so the coverage
    # indicators are not independent: whether an interval contains a cohort's AUROC is
    # driven mainly by the cohort. A Wilson interval over all evaluations would treat
    # ~23 repeats of each cohort as 23 independent trials and understate the uncertainty
    # by roughly a factor of three. The cohort is therefore the resampling unit.
    # Review 3, F3.8: the cohort is not the only defensible resampling unit, and it is
    # the more generous one. Two cohorts of the same task share K-2 of the inner LOCO
    # estimates their intervals are built from, plus the disease, assay and
    # heterogeneity, so the honest upper bound on independent information is the number
    # of tasks (four here, with K >= 4). A task-level percentile bootstrap is therefore
    # reported beside the cohort-level one. With four clusters it is coarse and is
    # reported as descriptive, not as a calibrated interval.
    x = df[df.model != "prevalence"].copy()
    x["cluster"] = x["task"] + "::" + x["future_cohort"]
    rows = []
    for proc, g in x.groupby("procedure"):
        c = cluster_coverage(g["covered"].to_numpy(), g["cluster"].to_numpy(),
                             alpha=cfg.alpha, seed=0)
        ct = cluster_coverage(g["covered"].to_numpy(), g["task"].to_numpy(),
                              alpha=cfg.alpha, seed=0)
        rows.append({"procedure": proc, "target": g["target"].iloc[0],
                     "n_evaluations": c["n"],
                     "n_cohorts": c["n_clusters"], "coverage": c["coverage"],
                     "cluster_lo": c["coverage_lo"], "cluster_hi": c["coverage_hi"],
                     "n_tasks": ct["n_clusters"],
                     "task_cluster_lo": ct["coverage_lo"],
                     "task_cluster_hi": ct["coverage_hi"],
                     "mean_width": float(g["width"].mean()),
                     "median_width": float(g["width"].median()),
                     "clip_rate": float(g["clipped"].mean()),
                     "wide_rate": float(g["wide"].mean()),
                     "miss_above": int((g["miss_direction"] == "above").sum()),
                     "miss_below": int((g["miss_direction"] == "below").sum())})
        for k, gk in g.groupby("k_used"):
            ck = cluster_coverage(gk["covered"].to_numpy(), gk["cluster"].to_numpy(),
                                  alpha=cfg.alpha, seed=0)
            rows[-1][f"coverage_k{int(k)}"] = ck["coverage"]
            rows[-1][f"clip_rate_k{int(k)}"] = float(gk["clipped"].mean())
            rows[-1][f"wide_rate_k{int(k)}"] = float(gk["wide"].mean())
    p2 = save_table(pd.DataFrame(rows), "e3_coverage_summary")

    # Miss direction, per procedure and per cohort count. The design's centre is one
    # cohort short of the model it is judged against, so a systematic excess of misses
    # above the upper bound is the signature the deployment gap predicts.
    md = []
    for (proc, k), g in x.groupby(["procedure", "k_used"]):
        above = int((g["miss_direction"] == "above").sum())
        below = int((g["miss_direction"] == "below").sum())
        md.append({"procedure": proc, "k_used": int(k), "n": int(len(g)),
                   "n_miss": above + below, "miss_above": above, "miss_below": below,
                   "share_of_misses_above": (above / (above + below)
                                             if above + below else float("nan")),
                   "mean_signed_gap": float((g["realised_auroc"] - g["centre"]).mean())})
    p3 = save_table(pd.DataFrame(md), "e3_miss_direction")
    LOG.info("E3 wrote %s", p3)
    LOG.info("E3 wrote %s", p2)
    return len(rows)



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
    df = pd.DataFrame([r for rows, _inner in out for r in rows])
    p = save_table(df, "e3_coverage_real")
    inner_df = pd.DataFrame([inner for _rows, inner in out if inner is not None])
    p_inner = save_table(inner_df, "e3_inner_estimates")
    LOG.info("E3 wrote %s (%d inner estimate vectors)", p_inner, len(inner_df))

    n_summary = summarise(df, cfg)
    LOG.info("E3 wrote %s (%d rows)", p, len(df))
    return {"rows": len(df), "summary_rows": n_summary}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    if "--summary-only" in sys.argv:
        ensure_dirs()
        existing = pd.read_csv(f"{results_dir()}/e3_coverage_real.csv")
        print({"summary_rows": summarise(existing, cfg), "rows": len(existing)})
    else:
        print(run(cfg))
