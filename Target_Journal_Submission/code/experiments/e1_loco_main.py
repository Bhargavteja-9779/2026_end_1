"""E1 - Main cross-cohort evaluation (answers RQ1 inputs and feeds every later experiment).

For every task x model x seed this runs:
  * leave-one-cohort-out (LOCO) evaluation, storing per-cohort AUROC, its DeLong
    variance, and the prediction vector (needed for paired comparisons);
  * cohort-ignorant pooled stratified k-fold CV, as the contrast that quantifies the
    optimism of sample-level cross-validation.

Outputs
  results/e1_loco_folds.csv        one row per (task, model, seed, held-out cohort)
  results/e1_pooled_folds.csv      one row per pooled CV fold
  results/predictions/*.json       stored scores per (task, model, seed)
"""
from __future__ import annotations

import os
import sys

import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco, run_pooled_cv, results_to_rows, save_predictions
from src.models.zoo import seeds_for
from src.training.runner import (Config, results_dir, get_logger, load_task_cohorts,
                                 save_table, ensure_dirs)

LOG = get_logger("e1_loco_main")


def _one(task: str, model: str, seed: int, cfg: Config):
    cohorts = load_task_cohorts(task)
    if len(cohorts) < 3:
        return [], [], None
    loco, preds = run_loco(cohorts, model, transform=cfg.transform, seed=seed,
                           nested=cfg.nested_selection,
                           min_prevalence=cfg.min_prevalence)
    pooled = run_pooled_cv(cohorts, model, transform=cfg.transform, seed=seed,
                           min_prevalence=cfg.min_prevalence)
    return results_to_rows(loco), results_to_rows(pooled), (task, model, seed, preds)


def run(cfg: Config) -> dict:
    ensure_dirs()
    os.makedirs(f"{results_dir()}/predictions", exist_ok=True)
    jobs = [(t, m, s) for t in cfg.tasks for m in cfg.models
            for s in seeds_for(m, cfg.seeds)]
    LOG.info("E1: %d (task, model, seed) combinations", len(jobs))

    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_one)(t, m, s, cfg) for t, m, s in jobs)

    loco_rows, pooled_rows = [], []
    for lo, po, pr in out:
        loco_rows += lo
        pooled_rows += po
        if pr is not None:
            task, model, seed, preds = pr
            save_predictions(preds, f"{results_dir()}/predictions/{task}__{model}__seed{seed}.json")

    df_loco = pd.DataFrame(loco_rows)
    df_pool = pd.DataFrame(pooled_rows)
    p1 = save_table(df_loco, "e1_loco_folds")
    p2 = save_table(df_pool, "e1_pooled_folds")
    LOG.info("E1 wrote %s (%d rows) and %s (%d rows)", p1, len(df_loco), p2, len(df_pool))
    return {"loco_rows": len(df_loco), "pooled_rows": len(df_pool),
            "paths": [p1, p2]}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
