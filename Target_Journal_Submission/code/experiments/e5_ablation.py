"""E5 - Component ablation of the proposed interval (Phase 14).

The proposed procedure has four separable components:

  A. noise-separated heterogeneity (Paule-Mandel tau^2 using DeLong within variances)
  B. Hartung-Knapp-Sidik-Jonkman standard error for the pooled mean
  C. an explicit sampling-variance term for the future cohort (OBSERVED target)
  D. a deployment (train-size) correction from the cohort learning curve

Every component is switched off independently, in simulation where the truth is
known, and the effect on coverage and width is recorded.

A result that must not be hidden: under Paule-Mandel, component B is *algebraically
redundant*. PM solves sum_i w_i (theta_i - mu)^2 = k - 1, which makes the HKSJ
standard error sqrt[ sum w (theta-mu)^2 / (k-1) / sum w ] equal to sqrt(1/sum w),
i.e. exactly the inverse-variance standard error. B therefore only matters when tau^2
is estimated by DerSimonian-Laird or REML, and this experiment reports both bases.
"""
from __future__ import annotations

import itertools
import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco, estimate_deployment_delta
from src.evaluation.metrics import auroc, delong_variance
from src.models.zoo import build_pipeline, predict_scores
from src.simulation.generator import CohortSimulator, SimConfig
from src.statistics.decomposition import fit_random_effects
from src.statistics.intervals import ncpi_variant
from src.training.runner import Config, get_logger, save_table, ensure_dirs

LOG = get_logger("e5_ablation")

SETTINGS = [
    {"tau_beta": 0.10, "shift": 0.2, "prevalence_sd": 0.0, "label": "mild"},
    {"tau_beta": 0.25, "shift": 0.4, "prevalence_sd": 0.0, "label": "moderate"},
    {"tau_beta": 0.45, "shift": 0.7, "prevalence_sd": 0.0, "label": "strong"},
]
SIZES = [40, 60, 100, 150, 250]


def _replicate(setting: dict, K: int, rep: int, tau_method: str, cfg: Config):
    seed = 2_000_000 + rep * 751 + K * 29
    sim = CohortSimulator(SimConfig(tau_beta=setting["tau_beta"], shift=setting["shift"],
                                    prevalence_sd=setting["prevalence_sd"], seed=seed))
    rng = np.random.default_rng(seed)
    cohorts, _ = sim.draw_task([int(rng.choice(SIZES)) for _ in range(K)], rng=rng)
    inner, _ = run_loco(cohorts, "logreg_l2", transform="none", seed=seed, nested=False,
                        min_prevalence=0.0, store_predictions=False)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return []

    delta_est = 0.0
    if K >= 4:
        delta_est = float(estimate_deployment_delta(cohorts, "logreg_l2", transform="none",
                                                    seed=seed, min_prevalence=0.0,
                                                    n_draws=3).get("delta", 0.0))
    if not np.isfinite(delta_est):          # not estimable -> no correction
        delta_est = 0.0

    Xtr = np.vstack([c.X for c in cohorts]); ytr = np.concatenate([c.y for c in cohorts])
    pipe = build_pipeline("logreg_l2", "none", seed, 0.0)
    pipe.fit(Xtr, ytr)
    n_new = int(rng.choice(SIZES))
    new_cohort, new_lat = sim.draw_cohort(n_new, "future", rng=rng)
    true_theta = sim.true_auroc(pipe, new_lat, n_eval=20000, rng=rng, predict_fn=predict_scores)
    sc = predict_scores(pipe, new_cohort.X)
    obs_theta = float(auroc(new_cohort.y, sc))

    fe = fit_random_effects(theta, s2, method=tau_method)
    rows = []
    for noise, hksj, s2new, use_delta in itertools.product([True, False], repeat=4):
        iv = ncpi_variant(theta, s2, alpha=cfg.alpha, noise_separated=noise, hksj=hksj,
                          include_s2_new=s2new,
                          deployment_delta=delta_est if use_delta else 0.0,
                          method=tau_method, bounded=cfg.bounded_intervals)
        rows.append({"setting": setting["label"], "K": K, "rep": rep,
                     "tau2_method": tau_method,
                     "A_noise_separated": int(noise), "B_hksj": int(hksj),
                     "C_s2_new": int(s2new), "D_delta": int(use_delta),
                     "variant": iv.procedure, "lower": iv.lower, "upper": iv.upper,
                     "width": iv.width, "centre": iv.centre,
                     "covers_true": int(iv.covers(true_theta)) if np.isfinite(true_theta) else np.nan,
                     "covers_observed": int(iv.covers(obs_theta)),
                     "tau2": fe.tau2, "se_mu": fe.se_mu, "se_hksj": fe.se_mu_hksj,
                     "hksj_ratio": float(fe.se_mu_hksj / fe.se_mu) if fe.se_mu > 0 else np.nan,
                     "delta_est": delta_est, "true_theta": true_theta,
                     "observed_theta": obs_theta})
    return rows


def run(cfg: Config) -> dict:
    ensure_dirs()
    k_grid = [5, 8] if cfg.mode == "full" else [5]
    methods = ["paule_mandel", "dersimonian_laird"] if cfg.mode == "full" else ["paule_mandel"]
    n_rep = max(cfg.n_sim_coverage // 2, 30)
    jobs = [(st, K, rep, m) for st in SETTINGS for K in k_grid
            for m in methods for rep in range(n_rep)]
    LOG.info("E5: %d replicates", len(jobs))
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5, batch_size=8)(
        delayed(_replicate)(st, K, rep, m, cfg) for st, K, rep, m in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    p = save_table(df, "e5_ablation")

    summ = (df.groupby(["tau2_method", "setting", "K", "A_noise_separated", "B_hksj",
                        "C_s2_new", "D_delta"])
              .agg(n=("width", "size"), coverage_true=("covers_true", "mean"),
                   coverage_observed=("covers_observed", "mean"),
                   mean_width=("width", "mean"),
                   mean_hksj_ratio=("hksj_ratio", "mean"))
              .reset_index())
    p2 = save_table(summ, "e5_ablation_summary")
    LOG.info("E5 wrote %s (%d rows), %s", p, len(df), p2)
    return {"rows": len(df)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
