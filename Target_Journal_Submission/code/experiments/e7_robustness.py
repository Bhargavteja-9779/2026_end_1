"""E7 - Robustness and sensitivity (Phase 15, Phase 17 sensitivity).

Checks whether the study's conclusions depend on choices that were made for
convenience rather than principle:

  1. **Compositional transform** - log, CLR, within-sample rank.
  2. **tau^2 estimator** - DerSimonian-Laird, Paule-Mandel, REML.
  3. **Within-cohort variance estimator** - DeLong vs stratified bootstrap vs the
     Hanley-McNeil closed form.
  4. **Scale** - AUROC bounded in [0,1] vs the variance-stabilised logit scale.
  5. **Nested hyperparameter selection** - on vs off, on one task, to confirm that
     switching it off in E3 does not drive the coverage conclusions.
  6. **Feature filtering threshold** - prevalence filter at 0, 5 and 20 per cent.
  7. **Cohort subsampling** - shrinking every cohort to 50 samples, which raises
     within-cohort noise while leaving heterogeneity untouched; the noise share must
     rise accordingly if the decomposition is doing what it claims.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.data.microbiomehd import Cohort
from src.evaluation.loco import run_loco
from src.evaluation.metrics import (bootstrap_variance, hanley_mcneil_variance, logit,
                                    delong_variance_logit)
from src.statistics.decomposition import variance_components_table
from src.training.runner import Config, get_logger, load_task_cohorts, save_table, ensure_dirs

LOG = get_logger("e7_robustness")


def _subsample(cohorts: list[Cohort], n_max: int, seed: int) -> list[Cohort]:
    rng = np.random.default_rng(seed)
    out = []
    for c in cohorts:
        if c.n <= n_max:
            out.append(c); continue
        # stratified subsample preserving class balance
        idx = []
        for cls in (0, 1):
            ii = np.flatnonzero(c.y == cls)
            take = max(2, int(round(n_max * len(ii) / c.n)))
            idx += list(rng.choice(ii, min(take, len(ii)), replace=False))
        idx = np.sort(np.array(idx))
        out.append(Cohort(name=c.name, task=c.task, X=c.X[idx], y=c.y[idx],
                          features=c.features, sample_ids=[c.sample_ids[i] for i in idx],
                          depth=c.depth[idx], meta=c.meta))
    return out


def _one(task: str, model: str, seed: int, transform: str, min_prev: float,
         nested: bool, subsample: int | None, cfg: Config):
    cohorts = load_task_cohorts(task)
    if subsample:
        cohorts = _subsample(cohorts, subsample, seed)
    if len(cohorts) < 3:
        return []
    res, preds = run_loco(cohorts, model, transform=transform, seed=seed, nested=nested,
                          min_prevalence=min_prev, store_predictions=True)
    theta = np.array([r.auroc for r in res], dtype=float)
    s2_delong = np.array([r.var_delong for r in res], dtype=float)
    names = [r.held_out for r in res]

    # alternative within-cohort variance estimators on the same predictions
    s2_boot, s2_hm = [], []
    for r in res:
        pr = preds.get(r.held_out)
        if pr is None:
            s2_boot.append(np.nan); s2_hm.append(np.nan); continue
        y = np.asarray(pr["y"], dtype=int); sc = np.asarray(pr["score"], dtype=float)
        try:
            s2_boot.append(bootstrap_variance(y, sc, n_boot=max(cfg.n_boot // 4, 200), seed=seed))
        except Exception:
            s2_boot.append(np.nan)
        s2_hm.append(hanley_mcneil_variance(r.auroc, int(y.sum()), int((1 - y).sum())))
    s2_boot = np.array(s2_boot); s2_hm = np.array(s2_hm)

    rows = []
    for var_name, s2 in [("delong", s2_delong), ("bootstrap", s2_boot), ("hanley_mcneil", s2_hm)]:
        ok = np.isfinite(theta) & np.isfinite(s2)
        if ok.sum() < 3:
            continue
        for method in cfg.tau2_methods:
            try:
                d = variance_components_table(theta[ok], s2[ok], method=method)
            except ValueError:
                continue
            rows.append({"task": task, "model": model, "seed": seed, "transform": transform,
                         "min_prevalence": min_prev, "nested": int(nested),
                         "subsample": subsample or 0, "variance_estimator": var_name,
                         "scale": "auroc", **d})
        # variance-stabilised logit scale
        th_l = logit(theta[ok])
        s2_l = np.array([delong_variance_logit(a, v) for a, v in zip(theta[ok], s2[ok])])
        try:
            d = variance_components_table(th_l, s2_l, method=cfg.tau2_method)
            rows.append({"task": task, "model": model, "seed": seed, "transform": transform,
                         "min_prevalence": min_prev, "nested": int(nested),
                         "subsample": subsample or 0, "variance_estimator": var_name,
                         "scale": "logit", **d})
        except ValueError:
            pass
    return rows


def run(cfg: Config) -> dict:
    ensure_dirs()
    models = ["logreg_l2", "random_forest"] if cfg.mode == "full" else ["logreg_l2"]
    transforms = cfg.transforms
    jobs = []
    # 1-3,4: transforms x tau2 estimators x variance estimators x scale
    for task in cfg.tasks:
        for model in models:
            for tr in transforms:
                jobs.append((task, model, cfg.seeds[0], tr, cfg.min_prevalence, False, None))
    # 5: nested selection on/off, one task
    probe = cfg.tasks[0]
    for nested in (True, False):
        jobs.append((probe, "logreg_l2", cfg.seeds[0], cfg.transform,
                     cfg.min_prevalence, nested, None))
    # 6: feature filtering threshold
    for mp in ([0.0, 0.05, 0.20] if cfg.mode == "full" else [0.05]):
        jobs.append((probe, "logreg_l2", cfg.seeds[0], cfg.transform, mp, False, None))
    # 7: cohort subsampling raises noise, not heterogeneity
    for task in cfg.tasks:
        jobs.append((task, "logreg_l2", cfg.seeds[0], cfg.transform,
                     cfg.min_prevalence, False, 50))

    LOG.info("E7: %d configurations", len(jobs))
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(delayed(_one)(*j, cfg) for j in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    p = save_table(df, "e7_robustness")
    LOG.info("E7 wrote %s (%d rows)", p, len(df))
    return {"rows": len(df)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
