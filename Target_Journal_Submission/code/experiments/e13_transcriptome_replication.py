"""E13 - Does any of this depend on the assay? (replication on blood transcriptomics)

Every number in this paper up to here comes from gut microbiome data. A referee is
entitled to ask whether the behaviour of cross-cohort intervals is a property of 16S
count data - its sparsity, its compositionality, its protocol-driven batch effects -
rather than a property of multi-cohort evaluation. This experiment answers that by
repeating the two central analyses on a corpus chosen to share none of those features.

The corpus is six whole-blood microarray cohorts for active tuberculosis (GPL10558,
47 231 probes, n = 157-300), recruited in Malawi, South Africa, Kenya and the UK, in
adults and in children, with HIV prevalence from 0 to 52%. Dense continuous expression
replaces sparse compositional counts; country and age group replace sequencing protocol
as the reason cohorts differ.

What is repeated
  1. the variance decomposition of E2 - tau^2, I^2, noise share, CI and PI widths;
  2. the nested cohort hold-out coverage design of E3 - identical procedures, identical
     cluster bootstrap, the same realised-AUROC target.

What is deliberately different, and why
  * ``transform="none"``: the compositional transforms (relative abundance, CLR) are
    meaningless for array intensities, which are already log2 here.
  * ``min_prevalence=0``: every probe has a value in every sample, so a prevalence
    filter removes nothing.
  * ``top_k_variance``: the highest-variance probes are kept, and the ranking is fitted
    **inside the pipeline**, on training cohorts only. Ranking probes over the whole
    corpus would let the held-out cohort choose the features - the exact cohort leakage
    this paper is about.

This experiment can confirm the finding or refute it. If the intervals behave differently
here, that is reported as the result.

Outputs
  results/e13_tb_decomposition.csv   one row per (model, seed) with its decomposition
  results/e13_tb_coverage.csv        one row per (model, seed, cohort, procedure)
  results/e13_tb_summary.csv         coverage per procedure, cluster-bootstrap CIs
  results/e13_tb_folds.csv           the per-cohort AUROCs behind both
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.loco import run_loco
from src.evaluation.metrics import auroc, delong_variance
from src.models.zoo import build_pipeline, predict_scores, seeds_for
from src.statistics.decomposition import fit_random_effects
from src.statistics.intervals import ALL_PROCEDURES, cluster_coverage, naive_ci, naive_pi
from src.training.runner import (Config, get_logger, load_task_cohorts, save_table,
                                 ensure_dirs)

#: Named explicitly rather than taken from `__name__`: run through `run_all.py` that is
#: "experiments.e13_transcriptome_replication", but running the file directly makes it
#: "__main__", so the same experiment wrote its log to two different files. Every other
#: experiment names its logger.
LOG = get_logger("e13_transcriptome_replication")

TASK = "tb_blood"

#: Array-appropriate pipeline settings, fixed here rather than at the call site so the
#: same choices are used by the decomposition and the coverage analysis.
TB_KW = dict(transform="none", min_prevalence=0.0, top_k_variance=2000)


def _outer(model: str, seed: int, j_name: str, cfg: Config):
    """One held-out-cohort evaluation: the E3 design, on the transcriptomic corpus."""
    cohorts = load_task_cohorts(TASK)
    S = [c for c in cohorts if c.name != j_name]
    j = next(c for c in cohorts if c.name == j_name)
    if len(S) < 3 or len(np.unique(j.y)) < 2:
        return []

    inner, _ = run_loco(S, model, seed=seed, nested=False, store_predictions=False,
                        **TB_KW)
    theta = np.array([r.auroc for r in inner], dtype=float)
    s2 = np.array([r.var_delong for r in inner], dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2)
    theta, s2 = theta[ok], s2[ok]
    if len(theta) < 3:
        return []

    Xtr = np.vstack([c.X for c in S])
    ytr = np.concatenate([c.y for c in S])
    pipe = build_pipeline(model, TB_KW["transform"], seed, TB_KW["min_prevalence"],
                          TB_KW["top_k_variance"])
    pipe.fit(Xtr, ytr)
    sc = predict_scores(pipe, j.X)
    realised = float(auroc(j.y, sc))

    rows = []
    for pname, fn in ALL_PROCEDURES.items():
        kw = {"alpha": cfg.alpha, "bounded": cfg.bounded_intervals}
        if pname in ("re_pi", "re_pi_hksj", "ncpi"):
            kw["method"] = cfg.tau2_method
        if pname == "bootstrap_pi":
            kw["n_boot"] = cfg.n_boot
            kw["seed"] = seed
        iv = fn(theta, s2, **kw)
        rows.append({"task": TASK, "model": model, "seed": seed,
                     "future_cohort": j_name, "procedure": pname, "target": iv.target,
                     "k_used": int(len(theta)), "lower": iv.lower, "upper": iv.upper,
                     "centre": iv.centre, "width": iv.width,
                     "realised_auroc": realised, "covered": int(iv.covers(realised)),
                     "inner_mean": float(np.mean(theta)),
                     "inner_sd": float(np.std(theta, ddof=1)),
                     "n_future": int(j.n),
                     "prevalence_future": round(float(j.y.mean()), 4)})
    return rows


def _folds(model: str, seed: int):
    """The plain LOCO pass, for the decomposition and for reporting per-cohort AUROCs."""
    cohorts = load_task_cohorts(TASK)
    res, _ = run_loco(cohorts, model, seed=seed, nested=False,
                      store_predictions=False, **TB_KW)
    return [{"task": TASK, "model": model, "seed": seed, "held_out": r.held_out,
             "n": r.n, "n_case": r.n_case, "prevalence": r.prevalence,
             "auroc": r.auroc, "var_delong": r.var_delong, "auprc": r.auprc}
            for r in res]


def run(cfg: Config) -> dict:
    ensure_dirs()
    cohorts = load_task_cohorts(TASK)
    if len(cohorts) < 4:
        LOG.info("E13: %s has K=%d cohorts, needs >=4; skipping", TASK, len(cohorts))
        return {}
    LOG.info("E13: %s, K=%d cohorts, %d probes",
             TASK, len(cohorts), cohorts[0].X.shape[1])

    combos = [(m, s) for m in cfg.models for s in seeds_for(m, cfg.seeds)]

    # --- per-cohort AUROCs and the variance decomposition (the E2 analysis) ---
    LOG.info("E13: %d LOCO passes for the decomposition", len(combos))
    folds = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_folds)(m, s) for m, s in combos)
    fdf = pd.DataFrame([r for rows in folds for r in rows])
    save_table(fdf, "e13_tb_folds")

    # The prevalence baseline is excluded from the decomposition, as it is from E2's
    # published medians and from both coverage summaries. It scores exactly 0.5 in every
    # cohort, so it contributes tau = 0, I^2 = 0 and an undefined noise share - a row that
    # is not a measurement of heterogeneity but an artefact of a constant predictor.
    dec = []
    for (model, seed), g in fdf[fdf.model != "prevalence"].groupby(["model", "seed"]):
        theta = g["auroc"].to_numpy(dtype=float)
        s2 = g["var_delong"].to_numpy(dtype=float)
        ok = np.isfinite(theta) & np.isfinite(s2)
        theta, s2 = theta[ok], s2[ok]
        if len(theta) < 3:
            continue
        # Same estimator object E2 uses, so the two decompositions are comparable by
        # construction rather than by my re-deriving the same formulae here.
        fe = fit_random_effects(theta, s2, method=cfg.tau2_method)
        ci = naive_ci(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
        pi = naive_pi(theta, s2, alpha=cfg.alpha, bounded=cfg.bounded_intervals)
        # Review 3, F3.6: this column previously carried `fe.noise_share`, which is
        # mean_s2 / observed_variance - a *different* estimator from the one 3.2 defines
        # as "the noise share", mean_s2 / (tau2_hat + mean_s2), and not bounded by 1
        # (the svm_rbf row returned 1.0031). The microbiome comparator in 3.13 is the
        # 3.2 statistic, so the comparison was not like-for-like. The column now carries
        # the 3.2 statistic; `noise_share_of_observed` is kept beside it, named for what
        # it is, so the earlier figure is still traceable.
        implied = float(fe.tau2 + fe.mean_within_var)
        dec.append({"task": TASK, "model": model, "seed": seed, "k": int(fe.k),
                    "tau": float(fe.tau), "tau2": float(fe.tau2),
                    "i_squared": float(fe.i2),
                    "mean_within_var": float(fe.mean_within_var),
                    "noise_share": (float(fe.mean_within_var / implied)
                                    if implied > 0 else float("nan")),
                    "noise_share_of_observed": float(fe.noise_share_of_observed),
                    "mean_auroc": float(np.mean(theta)),
                    "sd_auroc": float(np.std(theta, ddof=1)),
                    "ci_width": ci.width, "pi_width": pi.width,
                    "pi_over_ci": pi.width / ci.width if ci.width > 0 else float("nan")})
    ddf = pd.DataFrame(dec)
    save_table(ddf, "e13_tb_decomposition")

    # --- the nested cohort hold-out coverage analysis (the E3 design) ---
    jobs = [(m, s, c.name) for m, s in combos for c in cohorts]
    LOG.info("E13: %d held-out-cohort evaluations", len(jobs))
    out = Parallel(n_jobs=cfg.n_jobs, verbose=5)(
        delayed(_outer)(m, s, j, cfg) for m, s, j in jobs)
    cdf = pd.DataFrame([r for rows in out for r in rows])
    save_table(cdf, "e13_tb_coverage")

    x = cdf[cdf.model != "prevalence"].copy()
    rows = []
    for proc, g in x.groupby("procedure"):
        c = cluster_coverage(g["covered"].to_numpy(),
                             g["future_cohort"].to_numpy(), alpha=cfg.alpha, seed=0)
        rows.append({"procedure": proc, "target": g["target"].iloc[0],
                     "n_eval": int(len(g)), "n_cohorts": int(g["future_cohort"].nunique()),
                     "coverage": c["coverage"], "coverage_lo": c["coverage_lo"],
                     "coverage_hi": c["coverage_hi"],
                     "mean_width": float(g["width"].mean()),
                     "abs_gap_to_nominal": abs(c["coverage"] - (1 - cfg.alpha))})
    sdf = pd.DataFrame(rows).sort_values("abs_gap_to_nominal")
    p = save_table(sdf, "e13_tb_summary")

    LOG.info("E13: median tau=%.4f, median noise share=%.3f, median I2=%.3f",
             ddf["tau"].median(), ddf["noise_share"].median(),
             ddf["i_squared"].median())
    for _, r in sdf.iterrows():
        LOG.info("E13: %-14s coverage %.3f [%.3f-%.3f] width %.3f",
                 r["procedure"], r["coverage"], r["coverage_lo"], r["coverage_hi"],
                 r["mean_width"])
    return {"table": p, "n_eval": int(len(cdf))}


if __name__ == "__main__":
    # Every other experiment loads the pinned configuration here; this one constructed a
    # bare `Config()`, whose defaults name no models and no seeds, so running the file
    # directly silently produced "0 LOCO passes" and then crashed on an empty frame. It
    # only ever worked through `run_all.py`, which loads the config itself.
    mode = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else "full"
    run(Config.load(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                 "config", "default.yaml"), mode))
