"""E9 - Error analysis (Phase 18): which cohorts are mispredicted, and why.

Takes the realised-vs-predicted results from E3 and asks what distinguishes the
cohorts that fall outside their prediction interval, and the cohorts on which every
pipeline performs badly. Candidate explanatory variables are all properties that are
knowable *before* the cohort is labelled: sample size, class prevalence, sequencing
depth, and the distance of the cohort's feature profile from the training cohorts.
"""
from __future__ import annotations

import glob, json, os, sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.training.runner import (Config, results_dir, PROCESSED, get_logger, save_table,
                                 ensure_dirs, load_task_cohorts)

LOG = get_logger("e9_error_analysis")


def _cohort_features(task: str) -> pd.DataFrame:
    """Pre-label descriptors of each cohort, including distance to the other cohorts."""
    cohorts = load_task_cohorts(task)
    centroids = {c.name: c.X.mean(axis=0) for c in cohorts}
    rows = []
    for c in cohorts:
        others = [v for k, v in centroids.items() if k != c.name]
        ref = np.mean(others, axis=0) if others else np.zeros_like(centroids[c.name])
        d_euc = float(np.linalg.norm(centroids[c.name] - ref))
        # Bray-Curtis between this cohort's mean profile and the mean of the others
        num = np.abs(centroids[c.name] - ref).sum()
        den = (centroids[c.name] + ref).sum()
        rows.append({"task": task, "future_cohort": c.name, "n": c.n,
                     "prevalence": float(c.y.mean()),
                     "median_depth": float(np.median(c.depth)),
                     "centroid_euclidean_to_rest": d_euc,
                     "bray_curtis_to_rest": float(num / den) if den > 0 else np.nan,
                     "n_features_present": int((c.X > 0).any(axis=0).sum())})
    return pd.DataFrame(rows)


def run(cfg: Config) -> dict:
    ensure_dirs()
    cov = pd.read_csv(f"{results_dir()}/e3_coverage_real.csv")
    feats = pd.concat([_cohort_features(t) for t in cov["task"].unique()], ignore_index=True)
    merged = cov.merge(feats, on=["task", "future_cohort"], how="left")

    # prevalence shift relative to the cohorts used to build the interval
    prev_mean = (feats.groupby("task")["prevalence"].transform("mean"))
    feats = feats.assign(task_mean_prevalence=prev_mean)
    merged = merged.merge(feats[["task", "future_cohort", "task_mean_prevalence"]],
                          on=["task", "future_cohort"], how="left")
    merged["prevalence_shift"] = (merged["prevalence"] - merged["task_mean_prevalence"]).abs()
    merged["miss_distance"] = np.where(
        merged["covered"] == 1, 0.0,
        np.where(merged["realised_auroc"] < merged["lower"],
                 merged["lower"] - merged["realised_auroc"],
                 merged["realised_auroc"] - merged["upper"]))
    p0 = save_table(merged, "e9_coverage_with_features")

    rows = []
    for proc, g in merged.groupby("procedure"):
        for var in ["n", "prevalence", "median_depth", "centroid_euclidean_to_rest",
                    "bray_curtis_to_rest", "prevalence_shift"]:
            sub = g[["covered", var]].dropna()
            if sub[var].nunique() < 3 or sub["covered"].nunique() < 2:
                rows.append({"procedure": proc, "variable": var, "n": len(sub),
                             "test": "point_biserial", "statistic": np.nan,
                             "p_value": np.nan, "note": "insufficient variation"})
                continue
            r, p = stats.pointbiserialr(sub["covered"], sub[var])
            rows.append({"procedure": proc, "variable": var, "n": len(sub),
                         "test": "point_biserial", "statistic": float(r),
                         "p_value": float(p),
                         "mean_covered": float(sub.loc[sub.covered == 1, var].mean()),
                         "mean_missed": float(sub.loc[sub.covered == 0, var].mean())})
    p1 = save_table(pd.DataFrame(rows), "e9_miss_correlates")

    # hardest cohorts: mean realised AUROC across models (excluding the null baseline)
    hard = (merged[merged.model != "prevalence"]
            .groupby(["task", "future_cohort"])
            .agg(mean_realised=("realised_auroc", "mean"),
                 sd_realised=("realised_auroc", "std"),
                 n_rows=("realised_auroc", "size"),
                 coverage_rate=("covered", "mean"),
                 n=("n", "first"), prevalence=("prevalence", "first"),
                 bray_curtis_to_rest=("bray_curtis_to_rest", "first"))
            .reset_index().sort_values("mean_realised"))
    p2 = save_table(hard, "e9_hardest_cohorts")
    LOG.info("E9 wrote %s, %s, %s", p0, p1, p2)
    return {"rows": len(merged)}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "full"
    cfg = Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "config", "default.yaml"), mode)
    print(run(cfg))
