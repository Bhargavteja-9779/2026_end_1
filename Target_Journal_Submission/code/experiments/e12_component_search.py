"""E12 - Is the simple interval improved upon by ANY combination of components?

Section 3.4 reports that the assembled next-cohort procedure does not beat a plain t
prediction interval. A referee is entitled to read that as "the authors' method failed"
and to ask what the contribution is. The marginal ablation (E5) switches one component at
a time, which cannot answer the question actually at issue: whether *some other*
combination of the same components beats the simple interval.

So this experiment searches the whole space. ``ncpi_variant`` exposes four independent
switches, giving 2^4 = 16 procedures; all 16 are evaluated against the simple t prediction
interval and the naive confidence interval, on exactly the nested cohort hold-out design of
E3 (remove cohort j, run LOCO within the rest, build intervals, fit on the rest, test on j),
so the numbers are directly comparable with Table 3.

The pre-registered decision rule, fixed before the run: a combination **beats** the simple
interval only if its coverage is closer to nominal AND it is not wider. Anything that buys
coverage with width is not an improvement, because an arbitrarily wide interval covers
everything; section 3.3 makes that point about informativeness.

Coverage is summarised with the cluster bootstrap over held-out cohorts, not Wilson
intervals - the evaluations are not independent (the same cohort appears under every model
and seed), which is the defect found in review round 1.

Outputs
  results/e12_component_search.csv   one row per (task, model, seed, cohort, procedure)
  results/e12_summary.csv            per-procedure coverage, width and the decision
"""
from __future__ import annotations

import itertools
import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco
from src.evaluation.metrics import auroc, delong_variance
from src.models.zoo import build_pipeline, predict_scores, seeds_for
from src.statistics.intervals import naive_ci, naive_pi, ncpi_variant, cluster_coverage
from src.training.runner import (Config, get_logger, load_task_cohorts, save_table,
                                 ensure_dirs)

LOG = get_logger("e12_component_search")

#: The four switches of ncpi_variant, in the order used for the label.
SWITCHES = ["noise", "hksj", "s2new", "delta"]


def _combos():
    """All 16 component combinations, labelled by which switches are on."""
    for bits in itertools.product([False, True], repeat=4):
        on = [s for s, b in zip(SWITCHES, bits) if b]
        yield bits, ("none" if not on else "+".join(on))


def _one(task: str, model: str, seed: int, j_name: str, cfg: Config, delta: float):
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

    Xtr = np.vstack([c.X for c in S]); ytr = np.concatenate([c.y for c in S])
    pipe = build_pipeline(model, cfg.transform, seed, cfg.min_prevalence)
    pipe.fit(Xtr, ytr)
    realised = float(auroc(j.y, predict_scores(pipe, j.X)))

    base = {"task": task, "model": model, "seed": seed, "future_cohort": j_name,
            "k_used": int(len(theta)), "realised_auroc": realised}
    rows = []

    for name, fn in (("naive_ci", naive_ci), ("naive_pi", naive_pi)):
        iv = fn(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
        rows.append({**base, "procedure": name, "family": "reference",
                     "width": iv.width, "covered": int(iv.covers(realised))})

    for bits, label in _combos():
        noise, hksj, s2new, use_delta = bits
        iv = ncpi_variant(theta, s2, alpha=cfg.alpha, noise_separated=noise, hksj=hksj,
                          include_s2_new=s2new,
                          deployment_delta=(delta if use_delta else 0.0),
                          method=cfg.tau2_method, bounded=cfg.bounded_intervals)
        rows.append({**base, "procedure": f"variant[{label}]", "family": "variant",
                     "noise": int(noise), "hksj": int(hksj), "s2new": int(s2new),
                     "delta": int(use_delta),
                     "width": iv.width, "covered": int(iv.covers(realised))})
    return rows


def run(cfg: Config) -> dict:
    ensure_dirs()
    nominal = 1.0 - cfg.alpha

    # One deployment shift for the whole study, taken from the measured learning curve
    # (E8). Re-estimating it per fold is E5's job; here it is held fixed so that the only
    # thing varying across the 16 procedures is which components are switched on.
    delta = 0.0
    from src.training.runner import results_dir
    p = os.path.join(results_dir(), "e8_deployment_delta.csv")
    if os.path.exists(p):
        v = pd.read_csv(p)["delta"].replace([np.inf, -np.inf], np.nan).dropna()
        delta = float(v.median()) if len(v) else 0.0
    else:
        LOG.warning("E12: %s not found, deployment shift held at 0", p)
    LOG.info("E12: deployment shift fixed at delta=%.5f", delta)

    jobs = []
    for task in cfg.tasks:
        cohorts = load_task_cohorts(task)
        if len(cohorts) < 4:
            LOG.info("E12: %s has %d cohorts, needs >=4 - skipped", task, len(cohorts))
            continue
        for model in cfg.models:
            for seed in seeds_for(model, cfg.seeds):
                for c in cohorts:
                    jobs.append((task, model, seed, c.name))
    LOG.info("E12: %d fold evaluations x 18 procedures", len(jobs))

    out = Parallel(n_jobs=cfg.n_jobs, verbose=0)(
        delayed(_one)(t, m, s, j, cfg, delta) for t, m, s, j in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    save_table(df, "e12_component_search")

    # per-procedure cluster-bootstrap coverage, clustered on the held-out cohort
    ref = None
    summ = []
    for proc, g in df.groupby("procedure"):
        cc = cluster_coverage(g.covered.to_numpy(), g.future_cohort.to_numpy(),
                              alpha=cfg.alpha, n_boot=cfg.n_boot, seed=0)
        row = {"procedure": proc, "family": g.family.iloc[0],
               "coverage": cc["coverage"], "ci_lo": cc["coverage_lo"], "ci_hi": cc["coverage_hi"],
               "mean_width": float(g.width.mean()),
               "n_evaluations": int(len(g)),
               "n_clusters": int(g.future_cohort.nunique()),
               "abs_gap_to_nominal": abs(cc["coverage"] - nominal)}
        summ.append(row)
        if proc == "naive_pi":
            ref = row
    s = pd.DataFrame(summ)

    # the pre-registered decision rule
    if ref is not None:
        s["beats_naive_pi"] = ((s.abs_gap_to_nominal < ref["abs_gap_to_nominal"]) &
                               (s.mean_width <= ref["mean_width"])).astype(int)
        s.loc[s.procedure == "naive_pi", "beats_naive_pi"] = 0
    s = s.sort_values("abs_gap_to_nominal")
    save_table(s, "e12_summary")

    winners = s[s.beats_naive_pi == 1].procedure.tolist() if ref is not None else []
    LOG.info("E12: %d of %d procedures beat the simple t PI on both criteria: %s",
             len(winners), len(s) - 1, winners or "none")
    return {"procedures": int(len(s)), "evaluations": int(len(df)),
            "beat_naive_pi": winners, "delta_used": delta}
