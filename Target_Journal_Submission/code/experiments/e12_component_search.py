"""E12 - Is the simple interval improved upon by ANY combination of components?

Section 3.4 reports that the assembled next-cohort procedure does not beat a plain t
prediction interval. A referee is entitled to read that as "the authors' method failed"
and to ask what the contribution is. The marginal ablation (E5) switches one component at
a time, which cannot answer the question actually at issue: whether *some other*
combination of the same components beats the simple interval.

So this experiment searches the whole space. ``ncpi_variant`` exposes four independent
switches, giving 2^4 = 16 procedures; all 16 are evaluated against the simple t prediction
interval, its logit-scale counterpart and the naive confidence interval, on exactly the
nested cohort hold-out design of E3 (remove cohort j, run LOCO within the rest, build intervals, fit on the rest, test on j),
so the numbers are directly comparable with Table 3.

The pre-registered decision rule, fixed before the run: a combination **beats** the simple
interval only if its coverage is closer to nominal AND it is not wider. Anything that buys
coverage with width is not an improvement, because an arbitrarily wide interval covers
everything; section 3.3 makes that point about informativeness.

Coverage is summarised with the cluster bootstrap over held-out cohorts, not Wilson
intervals - the evaluations are not independent (the same cohort appears under every model
and seed), which is the defect found in review round 1.

The prevalence baseline is excluded from every coverage summary, as it is in E3. It
predicts 0.5 for every sample, so its interval has width exactly 0 at exactly 0.5 and its
realised AUROC is exactly 0.5: it is counted as covered by construction, for every
procedure, and contributes a zero to every mean width. Leaving it in put 24 guaranteed
successes into a 576-row denominator and made these numbers silently non-comparable with
Table 3, which had always excluded it.

The deployment shift is the median over the **estimable** rows of E8. Four of its twelve
rows are the two K=3 tasks, where the one-step extrapolation does not exist; those used to
be written as delta = 0 and entered the median, which tested component D at a quarter of
the shift the paper itself reports. A sensitivity sweep over a grid of shifts is written
alongside, so the component's contribution can be read off at any of them rather than at
one.

Outputs
  results/e12_component_search.csv   one row per (task, model, seed, cohort, procedure)
  results/e12_summary.csv            per-procedure coverage, width and the decision
  results/e12_delta_sensitivity.csv  coverage and width of the full procedure vs delta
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
from src.statistics.intervals import (naive_ci, naive_pi, naive_pi_logit,
                                      ncpi_variant, cluster_coverage)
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


#: Deployment shifts the sensitivity sweep reports component D at. 0 is "no correction";
#: 0.0030 is the value this experiment used before the non-estimable rows were masked, kept
#: so the published number is reproducible; 0.0118 is the median over E8's estimable rows
#: and is the value the search itself now uses; 0.0245 is the simulated K=3 shift of 3.8,
#: the largest the study measures anywhere. Fixed before the run and not tuned.
DELTA_GRID = [0.0, 0.0030, 0.0118, 0.0245]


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

    for name, fn in (("naive_ci", naive_ci), ("naive_pi", naive_pi),
                     ("naive_pi_logit", naive_pi_logit)):
        iv = fn(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
        rows.append({**base, "procedure": name, "family": "reference",
                     "width": iv.width, "covered": int(iv.covers(realised))})

    # Component-D sensitivity: the full procedure at each shift on the grid. The model
    # fitting above is the expensive part and is already done, so this costs four extra
    # interval constructions.
    for d in DELTA_GRID:
        iv = ncpi_variant(theta, s2, alpha=cfg.alpha, noise_separated=True, hksj=True,
                          include_s2_new=True, deployment_delta=d,
                          method=cfg.tau2_method, bounded=cfg.bounded_intervals)
        rows.append({**base, "procedure": f"delta_sensitivity[{d:.4f}]",
                     "family": "delta_sensitivity", "delta_value": d,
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
    #
    # Only the ESTIMABLE rows count. E8 marks the two K=3 tasks "K<4: not estimable" and
    # now writes NaN there; reading a 0 for them and taking the median over all twelve
    # rows gave 0.00298, a quarter of the +0.0118 section 3.8 reports over the estimable
    # rows, and so tested component D at a magnitude the study does not claim.
    delta = 0.0
    from src.training.runner import results_dir
    p = os.path.join(results_dir(), "e8_deployment_delta.csv")
    if os.path.exists(p):
        e8 = pd.read_csv(p)
        v = e8["delta"].replace([np.inf, -np.inf], np.nan)
        if "note" in e8.columns:
            v = v.where(e8["note"].isna() | (e8["note"].astype(str).str.strip() == ""))
        v = v.dropna()
        delta = float(v.median()) if len(v) else 0.0
        LOG.info("E12: deployment shift from %d estimable of %d E8 rows", len(v), len(e8))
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
    LOG.info("E12: %d fold evaluations x %d procedures + %d sensitivity arms",
         len(jobs), 19, len(DELTA_GRID))

    out = Parallel(n_jobs=cfg.n_jobs, verbose=0)(
        delayed(_one)(t, m, s, j, cfg, delta) for t, m, s, j in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    save_table(df, "e12_component_search")

    # The degenerate baseline is excluded from every summary, exactly as in E3. It scores
    # a zero-width interval at 0.5 against a realised AUROC of exactly 0.5, so it is
    # covered by construction under every procedure and deflates every mean width.
    x = df[df.model != "prevalence"].copy()
    LOG.info("E12: summarising %d of %d rows (%d prevalence-baseline rows excluded)",
             len(x), len(df), len(df) - len(x))

    # per-procedure cluster-bootstrap coverage, clustered on the held-out cohort
    ref = None
    summ = []
    for proc, g in x[x.family != "delta_sensitivity"].groupby("procedure"):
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

    # component-D sensitivity, on the same excluded-baseline denominator
    sens = []
    for proc, g in x[x.family == "delta_sensitivity"].groupby("procedure"):
        cc = cluster_coverage(g.covered.to_numpy(), g.future_cohort.to_numpy(),
                              alpha=cfg.alpha, n_boot=cfg.n_boot, seed=0)
        sens.append({"delta": float(g.delta_value.iloc[0]), "procedure": proc,
                     "coverage": cc["coverage"], "ci_lo": cc["coverage_lo"],
                     "ci_hi": cc["coverage_hi"], "mean_width": float(g.width.mean()),
                     "n_evaluations": int(len(g)),
                     "n_clusters": int(g.future_cohort.nunique()),
                     "abs_gap_to_nominal": abs(cc["coverage"] - nominal),
                     # The measured shift is 0.011752..., so it equals the 0.0118 grid
                     # point only to four decimals; an exact comparison marked none of
                     # the rows as the one used.
                     "is_delta_used": int(abs(float(g.delta_value.iloc[0]) - delta)
                                          < 5e-4)})
    save_table(pd.DataFrame(sens).sort_values("delta"), "e12_delta_sensitivity")

    winners = s[s.beats_naive_pi == 1].procedure.tolist() if ref is not None else []
    LOG.info("E12: %d of %d procedures beat the simple t PI on both criteria: %s",
             len(winners), len(s) - 1, winners or "none")
    return {"procedures": int(len(s)), "evaluations": int(len(df)),
            "evaluations_summarised": int(len(x[x.family != "delta_sensitivity"])),
            "beat_naive_pi": winners, "delta_used": delta}
