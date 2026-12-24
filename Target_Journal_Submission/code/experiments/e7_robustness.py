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
  7. **Feature space** - the union of genera across cohorts (the default, so that no
     cohort's information is discarded) versus the "core" set observed in *every*
     cohort. Under the union, a median of a third to a half of the columns are entirely
     zero in any one cohort, and such a structural zero is ambiguous: the genus may be
     truly absent, or unobservable given that cohort's primers and pipeline. If the
     measured heterogeneity were mostly an artefact of that ambiguity, restricting to
     the core set would remove it.
  8. **Cohort subsampling** - shrinking every cohort to 50 samples, which raises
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


def _core_features(cohorts: list[Cohort]) -> list[Cohort]:
    """Restrict every cohort to the genera observed (non-zero) in all of them.

    Removes structural zeros, at the cost of discarding genuinely cohort-specific taxa.
    Used only as a sensitivity arm; the main analysis keeps the union.
    """
    keep = None
    for c in cohorts:
        seen = set(np.asarray(c.features)[(c.X > 0).any(axis=0)])
        keep = seen if keep is None else (keep & seen)
    feats = [f for f in cohorts[0].features if f in keep]
    if len(feats) < 10:
        return []
    idx = np.array([cohorts[0].features.index(f) for f in feats])
    return [Cohort(name=c.name, task=c.task, X=c.X[:, idx], y=c.y, features=feats,
                   sample_ids=c.sample_ids, depth=c.depth, meta=c.meta)
            for c in cohorts]


def _one(task: str, model: str, seed: int, transform: str, min_prev: float,
         nested: bool, subsample: int | None, cfg: Config,
         feature_space: str = "union"):
    cohorts = load_task_cohorts(task)
    if feature_space == "core":
        cohorts = _core_features(cohorts)
        if not cohorts:
            return []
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
                         "feature_space": feature_space, "scale": "auroc", **d})
        # variance-stabilised logit scale
        th_l = logit(theta[ok])
        s2_l = np.array([delong_variance_logit(a, v) for a, v in zip(theta[ok], s2[ok])])
        try:
            d = variance_components_table(th_l, s2_l, method=cfg.tau2_method)
            rows.append({"task": task, "model": model, "seed": seed, "transform": transform,
                         "min_prevalence": min_prev, "nested": int(nested),
                         "subsample": subsample or 0, "variance_estimator": var_name,
                         "feature_space": feature_space, "scale": "logit", **d})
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
                jobs.append((task, model, cfg.seeds[0], tr, cfg.min_prevalence, False,
                             None, "union"))
    # 5: nested hyperparameter selection on/off.
    # Run on EVERY task and both probe models, not just one task: E3 evaluates coverage
    # with selection switched off while E1 reports tuned models, so the claim that this
    # asymmetry does not drive the coverage conclusions is load-bearing and needs more
    # than a single probe to support it.
    probe = cfg.tasks[0]
    for task in cfg.tasks:
        for model in models:
            for nested in (True, False):
                jobs.append((task, model, cfg.seeds[0], cfg.transform,
                             cfg.min_prevalence, nested, None, "union"))
    # 6: feature filtering threshold.
    # Run on EVERY task and both probe models, as arms 5 and 7 already are. This arm used
    # a single task and a single model, so the 0.0 and 0.20 thresholds each rested on ONE
    # task-model fit while the supplement reported them as medians beside arms covering
    # twelve - and the conclusion "heterogeneity is no longer detectable at a 20% filter"
    # was drawn from that one fit. Widening it makes the comparison like-for-like.
    for mp in ([0.0, 0.05, 0.20] if cfg.mode == "full" else [0.05]):
        for task in cfg.tasks:
            for model in models:
                jobs.append((task, model, cfg.seeds[0], cfg.transform, mp, False,
                             None, "union"))
    # 7: feature space - union (default) vs the core set observed in every cohort.
    # Run on every task and both models, because this arm answers whether the measured
    # heterogeneity is an artefact of harmonisation, which bears on the whole paper.
    for task in cfg.tasks:
        for model in models:
            for fs in ("union", "core"):
                jobs.append((task, model, cfg.seeds[0], cfg.transform,
                             cfg.min_prevalence, False, None, fs))
    # 8: cohort subsampling raises noise, not heterogeneity
    for task in cfg.tasks:
        jobs.append((task, "logreg_l2", cfg.seeds[0], cfg.transform,
                     cfg.min_prevalence, False, 50, "union"))

    LOG.info("E7: %d configurations", len(jobs))
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_one)(*j[:-1], cfg, j[-1]) for j in jobs)
    df = pd.DataFrame([r for rows in out for r in rows])
    p = save_table(df, "e7_robustness")
    LOG.info("E7 wrote %s (%d rows)", p, len(df))
    return {"rows": len(df)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
