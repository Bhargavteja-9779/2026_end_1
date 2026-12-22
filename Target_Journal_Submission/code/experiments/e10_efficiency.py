"""E10 - Computational cost (Phase 12 efficiency, Phase 29 reviewer concern).

Reports what the proposed inference actually costs relative to the model fitting it
sits on top of. The claim to be checked is that the inference layer is negligible:
if it were expensive relative to training, a reviewer would reasonably ask whether
the extra rigour is worth it.
"""
from __future__ import annotations

import os, sys, time, tracemalloc
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco
from src.evaluation.metrics import delong_variance, bootstrap_variance
from src.statistics.intervals import ALL_PROCEDURES
from src.training.runner import (Config, get_logger, load_task_cohorts, save_table,
                                 ensure_dirs, hardware_info, save_json)

LOG = get_logger("e10_efficiency")


def run(cfg: Config) -> dict:
    ensure_dirs()
    save_json(hardware_info(), "hardware")
    rows = []
    for task in cfg.tasks:
        cohorts = load_task_cohorts(task)
        if len(cohorts) < 3:
            continue
        p = cohorts[0].X.shape[1]
        n = sum(c.n for c in cohorts)
        for model in (["logreg_l2", "random_forest"] if cfg.mode == "full" else ["logreg_l2"]):
            tracemalloc.start()
            t0 = time.perf_counter()
            res, preds = run_loco(cohorts, model, transform=cfg.transform, seed=0,
                                  nested=False, min_prevalence=cfg.min_prevalence)
            t_fit = time.perf_counter() - t0
            _, peak = tracemalloc.get_traced_memory(); tracemalloc.stop()

            theta = np.array([r.auroc for r in res]); s2 = np.array([r.var_delong for r in res])
            # cost of the DeLong variances alone
            t0 = time.perf_counter()
            for r in res:
                pr = preds[r.held_out]
                delong_variance(np.array(pr["y"]), np.array(pr["score"]))
            t_delong = time.perf_counter() - t0
            # cost of a bootstrap alternative, for contrast
            pr = preds[res[0].held_out]
            t0 = time.perf_counter()
            bootstrap_variance(np.array(pr["y"]), np.array(pr["score"]), n_boot=2000, seed=0)
            t_boot_one = time.perf_counter() - t0

            for pname, fn in ALL_PROCEDURES.items():
                kw = {"alpha": cfg.alpha}
                if pname == "bootstrap_pi":
                    kw["n_boot"] = cfg.n_boot
                t0 = time.perf_counter()
                for _ in range(20):
                    fn(theta, s2, **kw)
                t_iv = (time.perf_counter() - t0) / 20
                rows.append({"task": task, "model": model, "n_samples": n, "n_features": p,
                             "k_cohorts": len(res), "loco_fit_seconds": t_fit,
                             "loco_peak_mem_mb": peak / 1e6,
                             "delong_all_cohorts_seconds": t_delong,
                             "bootstrap_one_cohort_seconds": t_boot_one,
                             "procedure": pname, "interval_seconds": t_iv,
                             "interval_pct_of_fit": 100 * t_iv / t_fit if t_fit > 0 else np.nan})
    df = pd.DataFrame(rows)
    p = save_table(df, "e10_efficiency")
    LOG.info("E10 wrote %s (%d rows)", p, len(df))
    return {"rows": len(df)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
