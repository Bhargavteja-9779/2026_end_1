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

    # --- correlates of a miss ------------------------------------------------
    #
    # Three defects were fixed here at review 3 (F3.4), all of them things the paper
    # requires of others:
    #
    # 1. The prevalence-only baseline was inside every correlation (576 rows instead of
    #    552), although 3.1 says it is "excluded from every performance summary,
    #    decomposition and coverage figure in this paper".
    # 2. The p-value treated 552 evaluations as independent trials while every candidate
    #    predictor is a *cohort-level* covariate, constant across the ~23 evaluations of
    #    a cohort. The honest unit is the cohort, so the p-value is now obtained by a
    #    permutation that moves whole cohorts (equivalently: permutes the cohort-level
    #    covariate against the cohort-level coverage rates), and the number of cohorts is
    #    reported next to r.
    # 3. The 54 tests carried no multiplicity control although BH is applied elsewhere in
    #    the paper; BH is now applied across them.
    #
    # The fold-level point-biserial r is kept as the descriptive effect size, because it
    # is the quantity the manuscript quotes, but it is reported beside the cohort-level
    # correlation and only the cluster p-value is interpreted.
    corr = merged[merged.model != "prevalence"]
    rng = np.random.default_rng(20260101)
    n_perm = 20000
    rows = []
    for proc, g in corr.groupby("procedure"):
        for var in ["n", "prevalence", "median_depth", "centroid_euclidean_to_rest",
                    "bray_curtis_to_rest", "prevalence_shift"]:
            sub = g[["covered", var, "task", "future_cohort"]].dropna()
            if sub[var].nunique() < 3 or sub["covered"].nunique() < 2:
                rows.append({"procedure": proc, "variable": var, "n": len(sub),
                             "n_cohorts": sub.groupby(["task", "future_cohort"]).ngroups,
                             "test": "point_biserial", "statistic": np.nan,
                             "p_value": np.nan, "p_value_cluster": np.nan,
                             "note": "insufficient variation"})
                continue
            r, p = stats.pointbiserialr(sub["covered"], sub[var])
            # cohort-level aggregation: coverage rate per cohort against the covariate
            cl = (sub.groupby(["task", "future_cohort"])
                  .agg(cov_rate=("covered", "mean"), x=(var, "first"),
                       n_rows=("covered", "size")).reset_index())
            r_cl = float(np.corrcoef(cl.cov_rate, cl.x)[0, 1]) if len(cl) > 2 else np.nan
            # cluster permutation: shuffle the cohort-level covariate against the
            # cohort-level coverage rates, recomputing the same statistic each time.
            if np.isfinite(r_cl) and len(cl) > 2:
                xv = cl.x.to_numpy(dtype=float)
                yv = cl.cov_rate.to_numpy(dtype=float)
                null = np.empty(n_perm)
                for i in range(n_perm):
                    null[i] = np.corrcoef(yv, rng.permutation(xv))[0, 1]
                p_cl = float((np.abs(null) >= abs(r_cl) - 1e-12).mean())
            else:
                p_cl = float("nan")
            rows.append({"procedure": proc, "variable": var, "n": len(sub),
                         "n_cohorts": int(len(cl)),
                         "test": "point_biserial", "statistic": float(r),
                         "p_value": float(p),
                         "statistic_cohort_level": r_cl,
                         "p_value_cluster": p_cl,
                         "mean_covered": float(sub.loc[sub.covered == 1, var].mean()),
                         "mean_missed": float(sub.loc[sub.covered == 0, var].mean())})
    cdf_corr = pd.DataFrame(rows)
    if len(cdf_corr):
        from src.statistics.comparison import benjamini_hochberg
        for col in ("p_value", "p_value_cluster"):
            adj, _ = benjamini_hochberg(cdf_corr[col].tolist(), alpha=cfg.alpha)
            cdf_corr[col + "_bh"] = adj
    p1 = save_table(cdf_corr, "e9_miss_correlates")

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
