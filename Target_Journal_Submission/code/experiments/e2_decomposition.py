"""E2 - Variance decomposition of cross-cohort performance (RQ2).

Takes the per-cohort LOCO AUROCs and their DeLong variances from E1 and separates the
observed cross-cohort spread into

    between-cohort heterogeneity (tau^2)   +   within-cohort sampling noise (mean s_g^2)

for every task x model x seed and for each tau^2 estimator. It also reports two
quantities that bear directly on reporting practice:

  * ``ci_width`` vs ``pi_width`` - how much narrower the usual confidence interval for
    the mean is than an honest prediction interval for a new cohort;
  * ``pooled_minus_loco`` - the optimism of cohort-ignorant pooled cross-validation,
    computed against the same models' LOCO estimates.

Outputs
  results/e2_decomposition.csv
  results/e2_optimism.csv
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.statistics.decomposition import variance_components_table, fit_random_effects
from src.statistics.intervals import naive_ci, naive_pi, re_pi_hksj, ncpi
from src.training.runner import Config, results_dir, get_logger, save_table, ensure_dirs

LOG = get_logger("e2_decomposition")


def run(cfg: Config) -> dict:
    ensure_dirs()
    folds = pd.read_csv(f"{results_dir()}/e1_loco_folds.csv")
    rows = []
    for (task, model, seed), g in folds.groupby(["task", "model", "seed"]):
        theta = g["auroc"].to_numpy(dtype=float)
        s2 = g["var_delong"].to_numpy(dtype=float)
        ok = np.isfinite(theta) & np.isfinite(s2)
        theta, s2 = theta[ok], s2[ok]
        if len(theta) < 3:
            continue
        for method in cfg.tau2_methods:
            try:
                d = variance_components_table(theta, s2, method=method)
                fe = fit_random_effects(theta, s2, method=method)
            except ValueError:
                continue
            ci = naive_ci(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
            pi = naive_pi(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
            rp = re_pi_hksj(theta, s2, alpha=cfg.alpha, method=method,
                            bounded=cfg.bounded_intervals)
            np_ = ncpi(theta, s2, alpha=cfg.alpha, method=method,
                       bounded=cfg.bounded_intervals)
            rows.append({
                "task": task, "model": model, "seed": seed, "tau2_method": method,
                **d,
                "mu_random_effects": fe.mu, "se_mu": fe.se_mu, "se_mu_hksj": fe.se_mu_hksj,
                "ci_lo": ci.lower, "ci_hi": ci.upper, "ci_width": ci.width,
                "naive_pi_lo": pi.lower, "naive_pi_hi": pi.upper,
                "naive_pi_width": pi.width,
                "re_pi_lo": rp.lower, "re_pi_hi": rp.upper, "re_pi_width": rp.width,
                "ncpi_lo": np_.lower, "ncpi_hi": np_.upper, "ncpi_width": np_.width,
                # Three different intervals were all being called "the PI" in section
                # 3.2. Each ratio is now named after the procedure in its numerator, and
                # the headline width penalty is quoted for the RECOMMENDED interval
                # (naive_pi), not for the random-effects one the paper does not
                # recommend. `pi_over_ci_width` is kept, unchanged, as the
                # random-effects ratio under its original name.
                "pi_over_ci_width": float(rp.width / ci.width) if ci.width > 0 else np.nan,
                "re_pi_over_ci_width": float(rp.width / ci.width) if ci.width > 0 else np.nan,
                "naive_pi_over_ci_width": float(pi.width / ci.width) if ci.width > 0 else np.nan,
                "ncpi_over_ci_width": float(np_.width / ci.width) if ci.width > 0 else np.nan,
            })
    df = pd.DataFrame(rows)
    p1 = save_table(df, "e2_decomposition")

    # optimism of pooled, cohort-ignorant cross-validation
    pooled = pd.read_csv(f"{results_dir()}/e1_pooled_folds.csv")
    pm = pooled.groupby(["task", "model", "seed"])["auroc"].mean().rename("pooled_auroc")
    lm = folds.groupby(["task", "model", "seed"])["auroc"].mean().rename("loco_auroc")
    opt = pd.concat([pm, lm], axis=1).reset_index()
    opt["pooled_minus_loco"] = opt["pooled_auroc"] - opt["loco_auroc"]
    p2 = save_table(opt, "e2_optimism")

    LOG.info("E2 wrote %s (%d rows) and %s (%d rows)", p1, len(df), p2, len(opt))
    return {"decomposition_rows": len(df), "optimism_rows": len(opt)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
