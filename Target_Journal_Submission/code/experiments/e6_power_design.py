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

from src.statistics.comparison import (build_paired_data, compare_all,
                                       benjamini_hochberg, PairedCohortData)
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
            # Review 3, F3.5. The prevalence-only baseline pairs are *recorded* but
            # flagged, and every summary filters them out, as 2 and 3.1 say the baseline
            # is filtered out of every performance summary, decomposition and coverage
            # figure. They were previously inside the medians that calibrate tau_d and
            # s2_d for the whole power analysis, inside the median absolute difference,
            # inside the "86% below the MDE" figure and inside the BH family - 42 of 312
            # rows, mean differences around 0.204 and raw p of order 1e-4, which are
            # comparisons against a constant predictor and not the "between-family
            # differences" 3.6 reports. Keeping the rows with a flag means the effect of
            # excluding them stays recomputable from the file instead of being asserted.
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
                    "is_baseline_pair": bool(a == "prevalence" or b == "prevalence"),
                    "mean_diff": float(np.mean(d.diff)),
                    "sd_diff": float(np.std(d.diff, ddof=1)),
                    "tau_d": float(np.sqrt(fe.tau2)), "tau2_d": fe.tau2,
                    "mean_s2_d": float(np.mean(d.var_diff)),
                    "i2_d": fe.i2,
                    "p_paired_t": tests["paired_t"]["p_value"],
                    "p_wilcoxon": tests["wilcoxon"]["p_value"],
                    "p_perm": tests["permutation_signs"]["p_value"],
                    "p_random_effects": tests["random_effects_hksj"]["p_value"],
                    "p_kh_unfloored": tests["random_effects_kh_unfloored"]["p_value"],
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
        # BH is applied over the genuine family pairs only. The `_all_pairs` columns
        # repeat it over every row including the baseline pairs, which is what the
        # submitted version did, so the difference the exclusion makes stays checkable
        # from this file rather than being quoted from a deleted one.
        genuine = ~df["is_baseline_pair"]
        for col in ["p_paired_t", "p_random_effects", "p_kh_unfloored"]:
            adj, _ = benjamini_hochberg(df.loc[genuine, col].tolist(), alpha=cfg.alpha)
            df[col + "_bh"] = np.nan
            df.loc[genuine, col + "_bh"] = adj
            adj_all, _ = benjamini_hochberg(df[col].tolist(), alpha=cfg.alpha)
            df[col + "_bh_all_pairs"] = adj_all
    return df


def _aggregate_seeds(cfg: Config) -> pd.DataFrame:
    """One row per distinct (task, family pair) hypothesis, seeds averaged.

    Review 3, F3.5(b). The per-seed table repeats each (task, pair) hypothesis once per
    seed, so a BH family built over its rows counts the same hypothesis up to five times.
    Here the per-cohort differences are averaged over the seeds a pair was run with
    *before* any test is applied, which is the standard way to remove run-to-run noise
    from a replicated benchmark, and the tests are then applied once per hypothesis.

    The within-cohort variance plugged into the random-effects arm is the mean over
    seeds of the per-seed DeLong variance of the difference. Because the seeds score the
    *same* held-out samples, their estimates are strongly positively correlated, and for
    correlated estimators ``Var(mean) <= mean(Var)`` with equality only at perfect
    correlation; the plug-in is therefore an upper bound on the sampling variance of the
    seed-averaged difference, i.e. conservative for that arm. The paired t, which is the
    primary test, uses only the averaged differences and needs no such plug-in.
    """
    store: dict[tuple, dict] = {}
    for task in cfg.tasks:
        for seed in cfg.seeds:
            preds = {}
            for m in cfg.models:
                f = f"{results_dir()}/predictions/{task}__{m}__seed{seed}.json"
                if os.path.exists(f):
                    preds[m] = json.load(open(f))
            families = [m for m in sorted(preds) if m != "prevalence"]
            for a, b in itertools.combinations(families, 2):
                d = build_paired_data(preds[a], preds[b])
                if d.k < 3:
                    continue
                e = store.setdefault((task, a, b), {"cohorts": list(d.cohorts),
                                                    "diff": [], "var": [], "seeds": []})
                if list(d.cohorts) != e["cohorts"]:
                    continue       # different cohort set at this seed; not poolable
                e["diff"].append(d.diff)
                e["var"].append(d.var_diff)
                e["seeds"].append(seed)
    rows = []
    for (task, a, b), e in sorted(store.items()):
        diff = np.mean(np.vstack(e["diff"]), axis=0)
        var = np.mean(np.vstack(e["var"]), axis=0)
        pd_obj = PairedCohortData(cohorts=e["cohorts"],
                                  auc_a=np.full(len(diff), np.nan),
                                  auc_b=np.full(len(diff), np.nan),
                                  diff=diff, var_diff=var,
                                  n=np.full(len(diff), np.nan))
        fe = fit_random_effects(diff, var, method=cfg.tau2_method)
        tests = {t["test"]: t for t in compare_all(pd_obj, seed=0)}
        rows.append({
            "task": task, "model_a": a, "model_b": b, "k": len(diff),
            "n_seeds": len(e["seeds"]),
            "mean_diff": float(np.mean(diff)),
            "sd_diff": float(np.std(diff, ddof=1)),
            "tau_d": float(np.sqrt(fe.tau2)), "mean_s2_d": float(np.mean(var)),
            "p_paired_t": tests["paired_t"]["p_value"],
            "p_random_effects": tests["random_effects_hksj"]["p_value"],
            "p_kh_unfloored": tests["random_effects_kh_unfloored"]["p_value"],
        })
    df = pd.DataFrame(rows)
    if len(df):
        for col in ["p_paired_t", "p_random_effects", "p_kh_unfloored"]:
            adj, _ = benjamini_hochberg(df[col].tolist(), alpha=cfg.alpha)
            df[col + "_bh"] = adj
    return df


def run(cfg: Config) -> dict:
    ensure_dirs()
    obs = _observed_effects(cfg)
    p0 = save_table(obs, "e6_observed_effects")
    LOG.info("E6(a) wrote %s (%d model pairs)", p0, len(obs))
    agg = _aggregate_seeds(cfg)
    p0b = save_table(agg, "e6_observed_effects_by_hypothesis")
    LOG.info("E6(a) wrote %s (%d distinct hypotheses)", p0b, len(agg))

    # design parameters taken from the observed distribution (median, robust to outliers)
    gen = obs[~obs["is_baseline_pair"]] if len(obs) else obs
    tau_d_real = float(np.nanmedian(gen["tau_d"])) if len(gen) else 0.05
    s2_d_real = float(np.nanmedian(gen["mean_s2_d"])) if len(gen) else 0.004
    LOG.info("E6: realistic tau_d=%.4f, s2_d=%.5f", tau_d_real, s2_d_real)

    mu_grid = [0.0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10, 0.15] if cfg.mode == "full" else [0.0, 0.05]
    k_grid = [3, 4, 5, 6, 8, 10, 15, 20, 30, 50] if cfg.mode == "full" else [5, 10]
    tau_grid = sorted({round(tau_d_real, 4), 0.02, 0.05, 0.10}) if cfg.mode == "full" else [round(tau_d_real, 4)]

    jobs = [(k, mu, td) for k in k_grid for mu in mu_grid for td in tau_grid]
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(simulate_power)(k, mu, td, s2_d_real, cfg.n_sim_power, cfg.alpha,
                                7_000 + k * 31 + int(mu * 1000),
                                ("paired_t", "random_effects_hksj",
                                 "random_effects_kh_unfloored"))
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
    #
    # A third arm was added at review 3 (F3.2): `random_effects_kh_unfloored`, the same
    # random-effects test with the raw Knapp-Hartung standard error instead of
    # `max(raw, se_mu)`. It isolates the ad hoc variance floor, which is the only thing
    # that differs between the first two arms in this simulator.
    tests = ("paired_t", "random_effects_hksj", "random_effects_kh_unfloored")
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
    if "--grid-only" in sys.argv:
        # The power surface only, reusing the stored observed effects for calibration.
        # Adding a reported column does not touch the RNG stream, so the existing values
        # reproduce bit-for-bit and `e6_design.csv` does not need recomputing.
        ensure_dirs()
        import pandas as _pd
        o = _pd.read_csv(f"{results_dir()}/e6_observed_effects.csv")
        g = o[~o["is_baseline_pair"]]
        td = float(np.nanmedian(g["tau_d"]))
        sd = float(np.nanmedian(g["mean_s2_d"]))
        mu_grid = [0.0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10, 0.15]
        k_grid = [3, 4, 5, 6, 8, 10, 15, 20, 30, 50]
        tau_grid = sorted({round(td, 4), 0.02, 0.05, 0.10})
        jobs = [(k, mu, t) for k in k_grid for mu in mu_grid for t in tau_grid]
        out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
            delayed(simulate_power)(k, mu, t, sd, cfg.n_sim_power, cfg.alpha,
                                    7_000 + k * 31 + int(mu * 1000),
                                    ("paired_t", "random_effects_hksj",
                                     "random_effects_kh_unfloored"))
            for k, mu, t in jobs)
        save_table(pd.DataFrame(out), "e6_power_grid")
        print({"power_points": len(out), "tau_d_real": td, "s2_d_real": sd})
    elif "--observed-only" in sys.argv:
        # Part (a) only: it reads stored predictions and needs no Monte Carlo, so the
        # observed-effect tables can be rebuilt without repeating the power sweep.
        ensure_dirs()
        o = _observed_effects(cfg)
        save_table(o, "e6_observed_effects")
        a = _aggregate_seeds(cfg)
        save_table(a, "e6_observed_effects_by_hypothesis")
        print({"pairs": len(o), "hypotheses": len(a)})
    else:
        print(run(cfg))
