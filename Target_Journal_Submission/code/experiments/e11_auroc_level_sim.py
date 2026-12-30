"""E11 - Interval calibration under AUROC-level heterogeneity (robustness for RQ3).

E4's misspecification arms vary the per-cohort *coefficient vector*, so a non-normal draw
is applied to the features. By the time that reaches a cohort's AUROC the central limit
theorem has largely normalised it: the induced AUROC kurtosis moves only from 3.12 to 3.65
across those arms. They therefore test feature-level, not AUROC-level, misspecification -
stated as a limitation of E4, and the reason for this experiment.

Here the between-cohort heterogeneity is injected **directly into the AUROC** by a binormal
construction that solves for the class separation achieving a requested per-cohort AUROC
(``AurocTargetSimulator``). The shape of the between-cohort AUROC distribution is then
exactly what we ask for. At matched mean and nominal SD the induced kurtosis spans
2.49 (bimodal) to 5.26 (heavy-tailed) - a far more severe test of the normality that a
random-effects prediction interval assumes.

Each replicate follows E4 so the two are comparable:

  1. draw K cohorts at realistic sizes;
  2. LOCO over them for (theta_hat_g, s_g^2);
  3. build every interval procedure;
  4. draw one further, unseen cohort;
  5. fit the deployed model on all K and record its TRUE AUROC there (20k fresh samples)
     and its OBSERVED AUROC on that cohort's finite sample;
  6. record coverage of each procedure against each target.

The realised moments of the per-cohort true AUROC are recorded per replicate, because
AUROC is bounded and the heavy-tailed arm therefore loses a little spread to clipping;
that is reported rather than hidden.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco, estimate_deployment_delta
from src.evaluation.metrics import auroc, delong_variance
from src.models.zoo import build_pipeline, predict_scores
from src.simulation.generator import AurocTargetSimulator, AurocSimConfig
from src.statistics.intervals import ALL_PROCEDURES, annotate_estimand_coverage
from src.training.runner import Config, get_logger, save_table, ensure_dirs

LOG = get_logger("e11_auroc_level_sim")

#: Matched mean and nominal SD; only the SHAPE of the AUROC distribution changes.
SETTINGS = [
    {"auroc_dist": "normal", "label": "AUROC-level normal"},
    {"auroc_dist": "t3", "label": "AUROC-level heavy-tailed"},
    {"auroc_dist": "mixture", "label": "AUROC-level bimodal"},
]
SIZES = [40, 60, 100, 150, 250]
AUROC_MEAN = 0.75
AUROC_SD = 0.08


def _replicate(setting: dict, K: int, rep: int, model: str, cfg: Config):
    seed = 7_000_000 + rep * 977 + K * 13
    sim = AurocTargetSimulator(AurocSimConfig(
        auroc_dist=setting["auroc_dist"], auroc_mean=AUROC_MEAN, auroc_sd=AUROC_SD,
        seed=seed))
    rng = np.random.default_rng(seed)
    sizes = [int(rng.choice(SIZES)) for _ in range(K)]
    cohorts, lat = sim.draw_task(sizes, rng=rng)

    inner, _ = run_loco(cohorts, model, transform="none", seed=seed, nested=False,
                        min_prevalence=0.0, store_predictions=False)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return []

    delta = 0.0
    if K >= 4:
        delta = float(estimate_deployment_delta(cohorts, model, transform="none",
                                                seed=seed, min_prevalence=0.0,
                                                n_draws=3).get("delta", 0.0))
    if not np.isfinite(delta):          # not estimable -> no correction
        delta = 0.0

    Xtr = np.vstack([c.X for c in cohorts]); ytr = np.concatenate([c.y for c in cohorts])
    pipe = build_pipeline(model, "none", seed, 0.0)
    pipe.fit(Xtr, ytr)

    n_new = int(rng.choice(SIZES))
    new_cohort, new_lat = sim.draw_cohort(n_new, "future", rng=rng)
    true_theta = sim.true_auroc(pipe, new_lat, n_eval=20000, rng=rng,
                                predict_fn=predict_scores)
    sc_new = predict_scores(pipe, new_cohort.X)
    obs_theta = float(auroc(new_cohort.y, sc_new))

    # One draw of estimand 1 (mu): the true performance in a fresh cohort of a model
    # trained on K-1 cohorts, which is the training size of every LOCO fold estimate the
    # intervals are built from. Averaged over replicates within a (setting, K) cell this
    # estimates the quantity a confidence interval for the mean actually targets.
    pipe_km1 = build_pipeline(model, "none", seed, 0.0)
    Xk1 = np.vstack([c.X for c in cohorts[:-1]])
    yk1 = np.concatenate([c.y for c in cohorts[:-1]])
    mu_draw = float("nan")
    if len(np.unique(yk1)) >= 2:
        pipe_km1.fit(Xk1, yk1)
        mu_draw = sim.true_auroc(pipe_km1, new_lat, n_eval=20000, rng=rng,
                                 predict_fn=predict_scores)

    # realised oracle-AUROC moments for this replicate's cohort population
    oracle = np.array([d["theta_g"] for d in lat] + [new_lat["theta_g"]], dtype=float)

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
        rows.append({"setting": setting["label"], "auroc_dist": setting["auroc_dist"],
                     "generator": "auroc_level",
                     "K": K, "rep": rep, "model": model, "procedure": pname,
                     "nominal_target": iv.target, "lower": iv.lower, "upper": iv.upper,
                     "width": iv.width, "centre": iv.centre,
                     "true_theta": true_theta, "observed_theta": obs_theta,
                     "mu_draw": mu_draw,
                     "covers_true": int(iv.covers(true_theta)) if np.isfinite(true_theta) else np.nan,
                     "covers_observed": int(iv.covers(obs_theta)),
                     "oracle_mean": float(np.mean(oracle)),
                     "oracle_sd": float(np.std(oracle, ddof=1)),
                     "clip_rate": float(sim.n_clipped / max(sim.n_drawn, 1)),
                     "n_future": n_new})
    return rows


def run(cfg: Config) -> dict:
    ensure_dirs()
    model = "logreg_l2"
    settings = SETTINGS if cfg.mode == "full" else SETTINGS[:2]
    Ks = [3, 5, 8, 12] if cfg.mode == "full" else [3, 5]
    reps = cfg.n_sim_coverage          # the config already scales this by mode

    jobs = [(s, K, r) for s in settings for K in Ks for r in range(reps)]
    LOG.info("E11: %d replicates (%d settings x %d K x %d reps)",
             len(jobs), len(settings), len(Ks), reps)
    out = Parallel(n_jobs=cfg.n_jobs, verbose=0)(
        delayed(_replicate)(s, K, r, model, cfg) for s, K, r in jobs)
    rows = [r for chunk in out for r in chunk]
    df = pd.DataFrame(rows)
    df = annotate_estimand_coverage(df, ["setting", "K"])
    save_table(df, "e11_auroc_level_sim")

    # per-arm summary, including the realised shape of the AUROC distribution
    summ = []
    for (lab, K), g in df.groupby(["setting", "K"]):
        for proc, gp in g.groupby("procedure"):
            summ.append({
                "setting": lab, "K": K, "procedure": proc,
                "coverage_mu": float(gp.covers_mu.mean(skipna=True)),
                "coverage_true": float(gp.covers_true.mean(skipna=True)),
                "coverage_observed": float(gp.covers_observed.mean()),
                "mu_population": float(gp.mu_population.mean()),
                "mean_width": float(gp.width.mean()),
                "clip_rate": float(gp.clipped.mean()),
                "wide_rate": float(gp.wide.mean()),
                "n": int(len(gp)),
            })
    save_table(pd.DataFrame(summ), "e11_summary")

    shapes = []
    for lab, g in df.groupby("setting"):
        one = g.drop_duplicates(["K", "rep"])
        th = one.true_theta.dropna().to_numpy()
        shapes.append({"setting": lab,
                       "realised_true_auroc_mean": float(np.mean(th)),
                       "realised_true_auroc_sd": float(np.std(th, ddof=1)),
                       "realised_true_auroc_kurtosis": float(stats.kurtosis(th, fisher=False)),
                       "oracle_sd_mean": float(one.oracle_sd.mean()),
                       "clip_rate": float(one.clip_rate.mean()),
                       "n_replicates": int(len(one))})
    save_table(pd.DataFrame(shapes), "e11_shapes")
    LOG.info("E11: %d interval evaluations", len(df))
    return {"rows": int(len(df)), "settings": len(settings), "Ks": Ks, "reps": reps}
