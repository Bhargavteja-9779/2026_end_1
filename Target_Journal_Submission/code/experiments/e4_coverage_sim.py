"""E4 - Interval calibration against known ground truth (RQ3, simulation).

Real benchmarks can never reveal whether an interval procedure is *correct*, because
the true next-cohort performance is unobservable. Here the hierarchical simulator
supplies it. Each replicate:

  1. draws K cohorts from a fixed population of cohorts, at realistic sizes;
  2. runs LOCO over them to obtain (theta_hat_g, s_g^2);
  3. builds every interval procedure;
  4. draws one further, previously unseen cohort;
  5. fits the deployed model on all K cohorts and records
       * TRUE     = its true AUROC on the new cohort's own distribution (20k fresh samples)
       * OBSERVED = its AUROC measured on the new cohort's finite sample
  6. records coverage of each procedure against each target.

Varying tau_beta (signal heterogeneity), shift (covariate/batch shift), prevalence
heterogeneity and K maps out where each procedure is calibrated and where it fails.

Three estimands, not two
------------------------
The paper's argument is that the confidence interval answers a *different* question from
the one readers ask of it, so it has to be judged on its own question as well. That
question is estimand 1:

    mu(setting, K) = E[ theta ] over both the population of cohorts and the draw of the
                     K-1 training cohorts a LOCO fold uses,

i.e. the quantity a t confidence interval on the K fold estimates actually targets. It is
a single number per (setting, K), not a per-replicate one, because the K fold estimates
come from K different training sets of size K-1. Each replicate therefore also fits one
extra model on K-1 of its cohorts and scores it against a fresh cohort's own distribution
on 20 000 samples; averaged over replicates that is an unbiased, low-variance estimate of
mu, and every interval is then additionally scored for whether it contains it
(``covers_mu``). Without this the claim "the CI answers a different question" is asserted
rather than shown.
"""
from __future__ import annotations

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
from src.statistics.intervals import ALL_PROCEDURES, annotate_estimand_coverage
from src.training.runner import Config, get_logger, save_table, ensure_dirs

LOG = get_logger("e4_coverage_sim")

#: Design grid. tau_beta=0 switches heterogeneity off entirely (a useful null case).
SETTINGS = [
    {"tau_beta": 0.00, "shift": 0.0, "prevalence_sd": 0.0, "label": "homogeneous"},
    {"tau_beta": 0.10, "shift": 0.2, "prevalence_sd": 0.0, "label": "mild"},
    {"tau_beta": 0.25, "shift": 0.4, "prevalence_sd": 0.0, "label": "moderate"},
    {"tau_beta": 0.45, "shift": 0.7, "prevalence_sd": 0.0, "label": "strong"},
    {"tau_beta": 0.25, "shift": 0.4, "prevalence_sd": 0.15, "label": "moderate+prevalence"},
    # Misspecification arms: the same heterogeneity magnitude as "moderate", but the
    # between-cohort effects are NOT normal. A random-effects prediction interval assumes
    # normality, so evaluating it only under a normal draw would be partly self-fulfilling.
    {"tau_beta": 0.25, "shift": 0.4, "prevalence_sd": 0.0, "effect_dist": "t3",
     "label": "moderate, heavy-tailed effects"},
    {"tau_beta": 0.25, "shift": 0.4, "prevalence_sd": 0.0, "effect_dist": "mixture",
     "label": "moderate, two-subpopulation effects"},
]
K_GRID = [3, 5, 8, 12]
SIZES = [40, 60, 100, 150, 250]          # realistic cohort sizes (see cohort_summary.csv)


def _replicate(setting: dict, K: int, rep: int, model: str, cfg: Config,
               use_delta: bool = True):
    seed = 1_000_000 + rep * 977 + K * 13
    sim = CohortSimulator(SimConfig(tau_beta=setting["tau_beta"], shift=setting["shift"],
                                    prevalence_sd=setting["prevalence_sd"],
                                    effect_dist=setting.get("effect_dist", "normal"),
                                    seed=seed))
    rng = np.random.default_rng(seed)
    sizes = [int(rng.choice(SIZES)) for _ in range(K)]
    cohorts, _lat = sim.draw_task(sizes, rng=rng)

    inner, _ = run_loco(cohorts, model, transform="none", seed=seed, nested=False,
                        min_prevalence=0.0, store_predictions=False)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return []

    delta = 0.0
    if use_delta and K >= 4:
        delta = float(estimate_deployment_delta(cohorts, model, transform="none",
                                                seed=seed, min_prevalence=0.0,
                                                n_draws=3).get("delta", 0.0))
    if not np.isfinite(delta):          # not estimable -> no correction
        delta = 0.0

    # deployed model, fitted on all K cohorts
    Xtr = np.vstack([c.X for c in cohorts]); ytr = np.concatenate([c.y for c in cohorts])
    pipe = build_pipeline(model, "none", seed, 0.0)
    pipe.fit(Xtr, ytr)

    # the genuinely new cohort
    n_new = int(rng.choice(SIZES))
    new_cohort, new_lat = sim.draw_cohort(n_new, "future", rng=rng)
    true_theta = sim.true_auroc(pipe, new_lat, n_eval=20000, rng=rng,
                                predict_fn=predict_scores)
    sc_new = predict_scores(pipe, new_cohort.X)
    obs_theta = float(auroc(new_cohort.y, sc_new))
    obs_var = float(delong_variance(new_cohort.y, sc_new))

    # One draw of the quantity a confidence interval for the mean actually targets:
    # the true performance, in a fresh cohort, of a model trained on K-1 cohorts - which
    # is the training size every LOCO fold estimate has. Averaged over replicates within
    # a (setting, K) cell this estimates mu. The cohort dropped is the last one, which is
    # exchangeable with the others by construction.
    pipe_km1 = build_pipeline(model, "none", seed, 0.0)
    Xk1 = np.vstack([c.X for c in cohorts[:-1]])
    yk1 = np.concatenate([c.y for c in cohorts[:-1]])
    mu_draw = float("nan")
    if len(np.unique(yk1)) >= 2:
        pipe_km1.fit(Xk1, yk1)
        mu_draw = sim.true_auroc(pipe_km1, new_lat, n_eval=20000, rng=rng,
                                 predict_fn=predict_scores)

    rows = []
    for pname, fn in ALL_PROCEDURES.items():
        kw = {"alpha": cfg.alpha, "bounded": cfg.bounded_intervals}
        if pname in ("re_pi", "re_pi_hksj", "ncpi"):
            kw["method"] = cfg.tau2_method
        if pname == "bootstrap_pi":
            kw["n_boot"] = max(cfg.n_boot // 4, 200); kw["seed"] = seed
        if pname == "ncpi":
            kw["deployment_delta"] = delta
        iv = fn(theta, s2, **kw)
        rows.append({"setting": setting["label"], "tau_beta": setting["tau_beta"],
                     "shift": setting["shift"], "prevalence_sd": setting["prevalence_sd"],
                     "effect_dist": setting.get("effect_dist", "normal"),
                     "K": K, "rep": rep, "model": model, "procedure": pname,
                     "nominal_target": iv.target, "lower": iv.lower, "upper": iv.upper,
                     "width": iv.width, "centre": iv.centre,
                     "true_theta": true_theta, "observed_theta": obs_theta,
                     "observed_var": obs_var, "delta_used": delta,
                     "mu_draw": mu_draw,
                     "covers_true": int(iv.covers(true_theta)) if np.isfinite(true_theta) else np.nan,
                     "covers_observed": int(iv.covers(obs_theta)),
                     "loco_mean": float(np.mean(theta)), "loco_sd": float(np.std(theta, ddof=1)),
                     "n_future": n_new})
    return rows


def _add_mu_coverage(df: pd.DataFrame) -> pd.DataFrame:
    """Attach mu (estimand 1), its coverage, and the degeneracy diagnostics."""
    return annotate_estimand_coverage(df, ["setting", "K"])


def run(cfg: Config) -> dict:
    ensure_dirs()
    model = "logreg_l2"
    n_rep = cfg.n_sim_coverage
    k_grid = K_GRID if cfg.mode == "full" else [3, 5]
    settings = SETTINGS if cfg.mode == "full" else SETTINGS[:3]
    jobs = [(st, K, rep) for st in settings for K in k_grid for rep in range(n_rep)]
    LOG.info("E4: %d replicates (%d settings x %d K x %d reps)",
             len(jobs), len(settings), len(k_grid), n_rep)
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5, batch_size=8)(
        delayed(_replicate)(st, K, rep, model, cfg) for st, K, rep in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    df = _add_mu_coverage(df)
    p = save_table(df, "e4_coverage_sim")

    summ = (df.groupby(["setting", "K", "procedure", "nominal_target"])
              .agg(n=("covers_true", "size"),
                   coverage_mu=("covers_mu", "mean"),
                   coverage_true=("covers_true", "mean"),
                   coverage_observed=("covers_observed", "mean"),
                   mean_width=("width", "mean"),
                   mean_true_theta=("true_theta", "mean"),
                   mu_population=("mu_population", "mean"),
                   clip_rate=("clipped", "mean"),
                   wide_rate=("wide", "mean"),
                   mean_loco=("loco_mean", "mean"))
              .reset_index())
    p2 = save_table(summ, "e4_coverage_sim_summary")
    LOG.info("E4 wrote %s (%d rows) and %s", p, len(df), p2)
    return {"rows": len(df)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
