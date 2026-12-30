"""E6 - How many cohorts does a cross-cohort comparison need? (RQ4)

Two parts.

**(a) Realistic design parameters.** The between-cohort standard deviation of the
*difference* between two pipelines (tau_d) and the typical within-cohort sampling
variance of that difference (s2_d) are estimated from the real benchmarks, using the
stored predictions and DeLong covariances, so the power calculations are anchored to
observed quantities rather than invented ones.

**(b) Power and design.** Monte Carlo rejection rates for the paired t-test (current
practice) and the random-effects test, across cohort counts and true effect sizes;
the minimum detectable AUROC difference at the cohort counts actually available; and
the number of cohorts required for 80% power. Type-I error is checked at mu_d = 0.

Outputs
  results/e6_observed_effects.csv   per task/model-pair tau_d and s2_d from real data
  results/e6_power_grid.csv         power surface
  results/e6_design.csv             MDE and required-k table
"""
from __future__ import annotations

import glob
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.statistics.comparison import build_paired_data, compare_all, benjamini_hochberg
from src.statistics.decomposition import fit_random_effects
from src.statistics.power import simulate_power, cohorts_required, minimum_detectable_effect
from src.models.zoo import seeds_for
from src.training.runner import Config, results_dir, get_logger, save_table, ensure_dirs

LOG = get_logger("e6_power_design")


def _observed_effects(cfg: Config) -> pd.DataFrame:
    """tau_d and s2_d for every pair of models within every task, from real predictions."""
    rows = []
    # This experiment consumes whatever prediction files E1 left on disk. That is
    # convenient and was, for a while, wrong: the published version of this analysis was
    # computed when only seed-0 predictions existed, so every power number came from one
    # seed instead of five and nothing complained. Missing files are now counted and
    # reported, and a run that finds none for a (task, seed) that E1 should have written
    # is a failure rather than a smaller analysis.
    missing: list[str] = []
    for task in cfg.tasks:
        for seed in cfg.seeds:
            preds = {}
            for m in cfg.models:
                f = f"{results_dir()}/predictions/{task}__{m}__seed{seed}.json"
                if os.path.exists(f):
                    preds[m] = json.load(open(f))
                elif seed in seeds_for(m, cfg.seeds):
                    missing.append(os.path.basename(f))
            for a, b in itertools.combinations(sorted(preds), 2):
                d = build_paired_data(preds[a], preds[b])
                if d.k < 3:
                    continue
                try:
                    fe = fit_random_effects(d.diff, d.var_diff, method=cfg.tau2_method)
                except ValueError:
                    continue
                tests = {t["test"]: t for t in compare_all(d, seed=seed)}
                rows.append({
                    "task": task, "seed": seed, "model_a": a, "model_b": b, "k": d.k,
                    "mean_diff": float(np.mean(d.diff)),
                    "sd_diff": float(np.std(d.diff, ddof=1)),
                    "tau_d": float(np.sqrt(fe.tau2)), "tau2_d": fe.tau2,
                    "mean_s2_d": float(np.mean(d.var_diff)),
                    "i2_d": fe.i2,
                    "p_paired_t": tests["paired_t"]["p_value"],
                    "p_wilcoxon": tests["wilcoxon"]["p_value"],
                    "p_perm": tests["permutation_signs"]["p_value"],
                    "p_random_effects": tests["random_effects_hksj"]["p_value"],
                    "re_estimate": tests["random_effects_hksj"]["estimate"],
                    "re_ci_lo": tests["random_effects_hksj"]["ci_lo"],
                    "re_ci_hi": tests["random_effects_hksj"]["ci_hi"],
                })
    df = pd.DataFrame(rows)
    if missing:
        raise SystemExit(
            f"E6: {len(missing)} prediction files that E1 should have written are "
            f"absent, e.g. {missing[:3]}. Re-run stage e1 before e6; continuing would "
            "silently compute the power analysis from a partial corpus.")
    if len(df):
        for col in ["p_paired_t", "p_random_effects"]:
            adj, _ = benjamini_hochberg(df[col].tolist(), alpha=cfg.alpha)
            df[col + "_bh"] = adj
    return df


def run(cfg: Config) -> dict:
    ensure_dirs()
    obs = _observed_effects(cfg)
    p0 = save_table(obs, "e6_observed_effects")
    LOG.info("E6(a) wrote %s (%d model pairs)", p0, len(obs))

    # design parameters taken from the observed distribution (median, robust to outliers)
    tau_d_real = float(np.nanmedian(obs["tau_d"])) if len(obs) else 0.05
    s2_d_real = float(np.nanmedian(obs["mean_s2_d"])) if len(obs) else 0.004
    LOG.info("E6: realistic tau_d=%.4f, s2_d=%.5f", tau_d_real, s2_d_real)

    mu_grid = [0.0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10, 0.15] if cfg.mode == "full" else [0.0, 0.05]
    k_grid = [3, 4, 5, 6, 8, 10, 15, 20, 30, 50] if cfg.mode == "full" else [5, 10]
    tau_grid = sorted({round(tau_d_real, 4), 0.02, 0.05, 0.10}) if cfg.mode == "full" else [round(tau_d_real, 4)]

    jobs = [(k, mu, td) for k in k_grid for mu in mu_grid for td in tau_grid]
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(simulate_power)(k, mu, td, s2_d_real, cfg.n_sim_power, cfg.alpha,
                                7_000 + k * 31 + int(mu * 1000),
                                ("paired_t", "random_effects_hksj"))
        for k, mu, td in jobs)
    grid = pd.DataFrame(out)
    p1 = save_table(grid, "e6_power_grid")

    # Minimum detectable difference and required cohort count, for BOTH tests.
    #
    # These were previously computed only under `random_effects_hksj`, and the test was
    # named in the result file but nowhere in the manuscript. That is the wrong default:
    # the same section shows the random-effects test does not reach its nominal level
    # anywhere in this grid, and the 27-of-312 significance count is from the paired t.
    # Quoting an MDE from a test the paper tells readers not to use, without saying so,
    # is not defensible, and running both costs one extra Monte-Carlo sweep.
    tests = ("paired_t", "random_effects_hksj")
    design = []
    for td in tau_grid:
        for test in tests:
            for k in ([3, 5, 8, 9, 12, 20] if cfg.mode == "full" else [5]):
                design.append({**minimum_detectable_effect(
                    k, td, s2_d_real, power=0.8, alpha=cfg.alpha,
                    n_sim=max(cfg.n_sim_power // 2, 200), seed=11_000 + k, test=test),
                    "test": test})
            for mu in ([0.02, 0.05, 0.10] if cfg.mode == "full" else [0.05]):
                design.append({**cohorts_required(
                    mu, td, s2_d_real, power=0.8, alpha=cfg.alpha,
                    n_sim=max(cfg.n_sim_power // 2, 200), seed=12_000, test=test),
                    "test": test})
    p2 = save_table(pd.DataFrame(design), "e6_design")

    LOG.info("E6 wrote %s and %s", p1, p2)
    return {"pairs": len(obs), "power_points": len(grid), "tau_d_real": tau_d_real,
            "s2_d_real": s2_d_real}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
