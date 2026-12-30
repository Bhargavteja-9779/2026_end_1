#!/usr/bin/env python3
"""Claim-evidence audit: recompute every number asserted in the manuscript.

Each entry below pairs a quantitative claim from the manuscript with the code that
recomputes it from ``results/*.csv``. The script recomputes, compares against the value
written in the manuscript, and fails loudly on any disagreement. A claim that cannot be
recomputed from a result file has no business being in the paper.

Usage:
    python scripts/audit_claims.py           # report
    python scripts/audit_claims.py --strict  # non-zero exit if any claim fails
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBMISSION = os.path.dirname(HERE)
RESULTS = os.path.join(SUBMISSION, "results")
REPORT = os.path.join(SUBMISSION, "manuscript", "claim_evidence_audit.md")


def R(name: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(RESULTS, f"{name}.csv"))


def wilson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    z = norm.ppf(1 - alpha / 2)
    p, d = k / n, 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


# --------------------------------------------------------------------------- #
# cached frames
# --------------------------------------------------------------------------- #
def _e3():
    d = R("e3_coverage_real")
    return d[d.model != "prevalence"]


def _e2_pm():
    d = R("e2_decomposition")
    return d[(d.tau2_method == "paule_mandel") & (d.model != "prevalence")]


def _e2_task_model():
    g = _e2_pm().groupby(["task", "model"]).agg(
        tau=("tau", "mean"), i2=("i2", "mean"),
        noise=("noise_fraction_of_implied", "mean"),
        ratio=("pi_over_ci_width", "mean")).reset_index()
    return g


def cov(procedure: str) -> float:
    g = _e3()
    g = g[g.procedure == procedure]
    return float(g.covered.mean())


def cov_cluster(procedure: str, which: str) -> float:
    """Cluster bootstrap bound as computed and stored by E3 itself.

    Read from the result file rather than recomputed, so the audit checks the number
    the manuscript quotes against the number the experiment produced.
    """
    s = R("e3_coverage_summary")
    return float(s.loc[s.procedure == procedure, which].iloc[0])


def cov_at_k(procedure: str, k: int) -> float:
    g = _e3()
    g = g[(g.procedure == procedure) & (g.k_used == k)]
    return float(g.covered.mean())


def width(procedure: str) -> float:
    g = _e3()
    return float(g[g.procedure == procedure].width.mean())


def _measured_tau_d() -> float:
    """The tau_d E6 actually measured, read from the results rather than hard-coded.

    This was written as the literal 0.0219. When the power analysis was recomputed from
    the full set of seeds the measured value moved to 0.0178, every lookup keyed on the
    literal silently matched nothing, and the audit reported "recomputation failed"
    rather than a wrong number - which is the right failure, but only because the lookup
    was exact. Reading it back makes the audit track the data.
    """
    g = R("e6_power_grid")
    known = {0.02, 0.05, 0.10}
    cand = sorted({round(float(t), 6) for t in g.tau_d.unique()} - known)
    if len(cand) != 1:
        raise SystemExit(f"E6: cannot identify the measured tau_d among {cand}")
    return cand[0]


#: `e6_design.csv` now carries one row per (test, k) rather than one per k, so every
#: lookup below takes the test explicitly. Before the revision these helpers used
#: `.iloc[0]`, which silently returned whichever test the file happened to list first -
#: the defect the review raised as F1.6, present in the audit as well as the manuscript.
def _e6_design_row(test: str, tau_d: float | None = None, **sel):
    d = R("e6_design")
    td = _measured_tau_d() if tau_d is None else tau_d
    q = np.isclose(d.tau_d, td) & (d.test == test)
    for col, val in sel.items():
        q &= (d[col].round(3) == val) if col == "mu_d" else (d[col] == val)
    s = d[q]
    if len(s) != 1:
        raise AssertionError(
            f"e6_design: expected 1 row for test={test}, tau_d={td}, {sel}, got {len(s)}")
    return s.iloc[0]


def _e6_mde(k: int, test: str, tau_d: float | None = None) -> float:
    return float(_e6_design_row(test, tau_d, k=k).mde)


def _e6_mde_missing(k: int, test: str, tau_d: float | None = None) -> bool:
    """True when the MDE search did not reach 80% power anywhere on the grid."""
    return bool(pd.isna(_e6_design_row(test, tau_d, k=k).mde))


def _e6_mc_se(k: int, test: str, tau_d: float | None = None) -> float:
    return float(_e6_design_row(test, tau_d, k=k).mc_se_power)


def _e6_k_required(mu: float, test: str, tau_d: float | None = None) -> float:
    return float(_e6_design_row(test, tau_d, mu_d=mu).k_required)


def _e6_unfloored_matches_paired_t() -> float:
    """Grid points where the unfloored Knapp-Hartung arm equals the paired t exactly.

    Review 3, F3.2. With the equal within-cohort variances `power._synthetic` draws, the
    raw Knapp-Hartung standard error is algebraically the paired-t standard error and the
    pooled mu is the unweighted mean, so the two tests are the same test. This counts the
    grid points at which the Monte-Carlo rejection rates in fact coincide; anything less
    than the full grid would mean the algebra or the implementation is wrong.
    """
    g = R("e6_power_grid")
    same = np.isclose(g.power_paired_t, g.power_random_effects_kh_unfloored,
                      rtol=0, atol=1e-12)
    return float(same.sum())


def _floor_bind_rate(k: int) -> float:
    """How often max(raw_KH, se_mu) exceeded raw_KH, under the null at the measured tau_d."""
    g = R("e6_power_grid")
    s = g[np.isclose(g.tau_d, _measured_tau_d()) & (g.k == k) & (g.mu_d == 0.0)]
    if len(s) != 1:
        raise AssertionError(f"e6_power_grid: expected 1 null row at k={k}, got {len(s)}")
    return float(s.floor_bind_rate.iloc[0])


def _e6_power(k: int, mu: float, test: str) -> float:
    g = R("e6_power_grid")
    s = g[np.isclose(g.tau_d, _measured_tau_d()) & (g.k == k) & (g.mu_d.round(3) == mu)]
    if len(s) != 1:
        raise AssertionError(f"e6_power_grid: expected 1 row, got {len(s)}")
    return float(s[f"power_{test}"].iloc[0])


def _e6_genuine() -> pd.DataFrame:
    """Observed effects over genuine model-family pairs only.

    Review 3, F3.5(c): the submitted version computed the median absolute difference, the
    "86% below the MDE" share, the BH family and the tau_d / s2_d that calibrate the whole
    power analysis over a set that included 42 comparisons against the constant prevalence
    baseline, which 3.1 says is excluded from every summary in the paper. The rows are
    kept in the file with `is_baseline_pair` so the effect of excluding them is still
    recomputable; every summary filters on it.
    """
    o = R("e6_observed_effects")
    return o[~o["is_baseline_pair"]]


def frac_below_mde(test: str = "paired_t", k: int | None = None,
                   count: bool = False) -> float:
    """Share of observed differences below the MDE at their own cohort count.

    The `test` argument is not cosmetic: the previous version built the k -> mde map with
    `set_index("k")`, which, once the file carried two tests, kept whichever row came last
    and so reported the random-effects figure under a label that named no test.
    """
    o = _e6_genuine()
    d = R("e6_design")
    sel = d[np.isclose(d.tau_d, _measured_tau_d()) & d.k.notna() & (d.test == test)]
    m = sel.set_index("k")["mde"].to_dict()
    assert len(m) == len(sel), "duplicate k in e6_design for a single test"
    o = o.assign(mde_at_k=o["k"].map(m))
    o = o[o.mde_at_k.notna()]
    if k is not None:
        o = o[o.k == k]
    if count:
        return float(len(o))
    return float((o["mean_diff"].abs() < o.mde_at_k).mean())


def _e1_hiv() -> pd.DataFrame:
    """HIV fold evaluations, prevalence baseline excluded (the 69 of §3.1)."""
    d = R("e1_loco_folds")
    return d[(d.task == "hiv_16s") & (d.model != "prevalence")]


def _e4_mu_cell(procedure: str, setting: str, k: int) -> float:
    """Coverage of mu in ONE simulation cell, not averaged over settings.

    Review 3, F3.13(b): 3.3 quoted 0.883-0.918 as "mildly and at every K", which are
    means over the five normal settings; within them the homogeneous and mild cells at
    K=12 are at nominal within Monte-Carlo error and the shortfall is concentrated in
    the heterogeneous settings.
    """
    d = _e4_normal()
    g = d[(d.procedure == procedure) & (d.setting == setting) & (d.K == k)]
    return float(g.covers_mu.mean())


def _e4_mu_cell_se(procedure: str, setting: str, k: int) -> float:
    d = _e4_normal()
    g = d[(d.procedure == procedure) & (d.setting == setting) & (d.K == k)]
    p = float(g.covers_mu.mean())
    return float(np.sqrt(p * (1 - p) / len(g)))


def _e4_normal() -> pd.DataFrame:
    """E4 restricted to the five normal-effect settings.

    The two misspecification arms (heavy-tailed and two-subpopulation between-cohort
    effects) are a robustness check reported separately in 3.3; pooling them into the
    headline simulation numbers would confound the main result with the check on it.
    """
    d = R("e4_coverage_sim")
    return d[d.effect_dist == "normal"]


def sim_cov(procedure: str, k: int, target: str) -> float:
    g = _e4_normal()
    g = g[(g.procedure == procedure) & (g.K == k)]
    return float(g[target].mean())


def sim_bias(k: int) -> float:
    g = _e4_normal()
    g = g[g.K == k]
    return float(g.loco_mean.mean() - g.true_theta.mean())


def _e7_fs(space: str) -> pd.DataFrame:
    """One feature-space arm, de-duplicated.

    E7 records the default configuration once per arm family, so the union arm carried 48
    rows against the core arm's 12 - a 4x overweight of the default on one side of a
    two-sided comparison. Taking medians over that exaggerated the gap. De-duplicating
    puts both arms at k = 12.
    """
    d = R("e7_robustness")
    f = d[(d["scale"] == "auroc") & (d["variance_estimator"] == "delong")
          & (d["method"] == "paule_mandel") & (d["subsample"] == 0)
          & (d["nested"] == 0) & (d["min_prevalence"] == 0.05)
          & (d["transform"] == "log") & (d["feature_space"] == space)]
    return f.drop_duplicates(subset=["task", "model", "seed"])


def _e7_arm(col: str, stat: str = "median", **kw) -> float:
    """A median over one E7 "choice that changes the data" arm.

    Review 3, F3.1. 3.7 printed five values for these arms that matched neither
    `results/e7_robustness.csv` nor the supplement's own table - including a 20%-filter
    reading of 0.000 that supplement S2.2 explicitly retracts - and survived every gate,
    because not one of the six numbers in the paragraph had a registered claim. The
    subsetting rule is imported from `src.statistics.views`, the same one the
    package-document check uses for S2.2, so the two cannot drift apart again.
    """
    sys.path.insert(0, os.path.join(HERE))
    from src.statistics.views import e7_data_arm
    g = e7_data_arm(R("e7_robustness"), **kw)
    return float(getattr(g[col], stat)()) if stat != "size" else float(len(g))


def _e7_ve() -> "pd.DataFrame":
    """The paired, de-duplicated variance-estimator comparison of 3.7 and S2.1.

    The main text carried 0.0306/0.0314/0.0317 for this comparison while the supplement
    carried 0.0572/0.0581/0.0583 - a factor-of-two disagreement that survived every gate,
    because none of the three main-text numbers had a registered claim. They do now, and
    the subsetting rule is imported rather than restated, so the audit and the
    package-document check cannot diverge again.
    """
    sys.path.insert(0, os.path.join(HERE))
    from src.statistics.views import e7_variance_estimator_table
    return e7_variance_estimator_table(R("e7_robustness"))


def _e7_ve_median(est: str) -> float:
    return float(_e7_ve()[est].median())


def _e7_ve_maxdiff() -> float:
    w = _e7_ve()
    return float(max((w["delong"] - w[c]).abs().max()
                     for c in ("bootstrap", "hanley_mcneil")))


def _e2_ratio(col: str, stat: str) -> float:
    """A named interval-width ratio over the 42 task-family combinations.

    Section 3.2 quoted one ratio as "the PI / CI" width penalty while its own table
    reported a different interval's width and the generated table a third. Every ratio is
    now keyed on the procedure in its numerator.
    """
    g = _e2_pm().groupby(["task", "model"])[col].mean()
    return float(getattr(g, stat)())


def _e2_task_median_width(task: str, col: str) -> float:
    g = _e2_pm().groupby(["task", "model"])[col].mean().reset_index()
    return float(g[g.task == task][col].median())


def _e3_at_k(procedure: str, k: int, col: str) -> float:
    g = _e3()
    g = g[(g.procedure == procedure) & (g.k_used == k)]
    return float(g[col].mean())


def _e3_clip(procedure: str, col: str = "clip_rate") -> float:
    s = R("e3_coverage_summary")
    return float(s.loc[s.procedure == procedure, col].iloc[0])


def _e3_miss_share_above(procedure: str) -> float:
    """Of the misses, the fraction that fall ABOVE the upper bound.

    The design's interval is centred on models trained on |S|-1 cohorts while its target
    comes from a model trained on all of S, so the centre is low by the deployment gain
    and the misses should be asymmetric upward. Reported as a check on that prediction.
    """
    d = R("e3_miss_direction")
    g = d[d.procedure == procedure]
    a, b = float(g.miss_above.sum()), float(g.miss_below.sum())
    return a / (a + b) if (a + b) else float("nan")


def _e13_med_nonprev(col: str) -> float:
    d = R("e13_tb_decomposition")
    return float(d[d.model != "prevalence"][col].median())


def _e1_median_task_model_auroc() -> float:
    d = R("e1_loco_folds")
    d = d[d.model != "prevalence"]
    return float(d.groupby(["task", "model"]).auroc.mean().median())


def _e8_delta_median(estimable_only: bool = True) -> float:
    """Median deployment shift. Non-estimable rows are NaN and must stay out of it."""
    d = R("e8_deployment_delta")
    v = d["delta"].replace([np.inf, -np.inf], np.nan)
    if not estimable_only:
        v = v.fillna(0.0)
    return float(v.dropna().median())


def _e15(task: str, procedure: str, k: int, col: str = "coverage") -> float:
    d = R("e15_within_task_summary")
    g = d[(d.task == task) & (d.procedure == procedure) & (d.k_used == k)]
    return float(g[col].iloc[0])


def _e4_mu(procedure: str, k: int | None = None) -> float:
    """Coverage of mu, pooled over the five normal-effect settings."""
    g = _e4_normal()
    g = g[g.procedure == procedure]
    if k is not None:
        g = g[g.K == k]
    return float(g.covers_mu.mean())


def _e4_clip(procedure: str, k: int) -> float:
    g = _e4_normal()
    g = g[(g.procedure == procedure) & (g.K == k)]
    return float(g.clipped.mean())


def _e12_delta_sensitivity(delta: float, col: str = "coverage") -> float:
    d = R("e12_delta_sensitivity")
    g = d[np.isclose(d.delta, delta)]
    return float(g[col].iloc[0])


def _logit_scale_spearman() -> float:
    from scipy.stats import spearmanr
    d = R("e7_robustness")
    f = d[(d["variance_estimator"] == "delong") & (d["subsample"] == 0)
          & (d["nested"] == 0) & (d["min_prevalence"] == 0.05)
          & (d["transform"] == "log") & (d["feature_space"] == "union")]
    p = f.pivot_table(index=["task", "model"], columns="scale", values="i2").dropna()
    return float(spearmanr(p["auroc"], p["logit"]).statistic)


def _cv() -> pd.DataFrame:
    """Cross-cohort coefficient of variation of AUROC and Brier, per task and family."""
    d = R("e1_loco_folds")
    f = d[d.model != "prevalence"].dropna(subset=["brier", "auroc"])
    rows = []
    for (t, m), g in f.groupby(["task", "model"]):
        gg = g.groupby("held_out").agg(a=("auroc", "mean"), b=("brier", "mean"))
        if len(gg) < 3:
            continue
        rows.append({"task": t, "model": m,
                     "cv_auroc": gg.a.std(ddof=1) / gg.a.mean(),
                     "cv_brier": gg.b.std(ddof=1) / gg.b.mean()})
    return pd.DataFrame(rows)


def _spear_auroc_brier() -> float:
    from scipy.stats import spearmanr
    d = R("e1_loco_folds")
    f = d[d.model != "prevalence"].dropna(subset=["brier", "auroc"])
    return float(spearmanr(f.auroc, f.brier).statistic)


def _e7_nested_diff(col: str):
    """Paired tuned-minus-untuned difference, by task and model."""
    d = R("e7_robustness")
    f = d[(d["scale"] == "auroc") & (d["variance_estimator"] == "delong")
          & (d["method"] == "paule_mandel") & (d["subsample"] == 0)
          & (d["min_prevalence"] == 0.05) & (d["transform"] == "log")
          & (d["feature_space"] == "union")]
    p = f.pivot_table(index=["task", "model"], columns="nested", values=col)
    return p[1] - p[0]


def _e11_shape(setting: str, col: str) -> float:
    d = R("e11_shapes")
    return float(d[d.setting == setting][col].iloc[0])


def _e11_gap(procedure: str) -> float:
    """Spread of a procedure's coverage across the three AUROC-distribution shapes."""
    d = R("e11_summary")
    p = d[d.procedure == procedure].pivot_table(index="K", columns="setting",
                                                values="coverage_observed")
    per_setting = d[d.procedure == procedure].groupby("setting").apply(
        lambda g: g.coverage_observed.mean(), include_groups=False)
    return float(per_setting.max() - per_setting.min())


def _e13_val(procedure: str, col: str) -> float:
    d = R("e13_tb_summary")
    return float(d[d.procedure == procedure][col].iloc[0])


def _e13_med(col: str) -> float:
    return float(R("e13_tb_decomposition")[col].median())


def _e13_hksj_identical() -> float:
    """Largest difference between the random-effects PI with and without HKSJ."""
    d = R("e13_tb_coverage")
    a = d[d.procedure == "re_pi"].sort_values(["model", "seed", "future_cohort"])
    b = d[d.procedure == "re_pi_hksj"].sort_values(["model", "seed", "future_cohort"])
    import numpy as np
    return float(np.abs(a.width.to_numpy() - b.width.to_numpy()).max())


def _e14(measure: str) -> float:
    """A count from the literature-practice census (E14)."""
    d = R("e14_practice_census")
    row = d[d.measure == measure]
    if row.empty:
        raise KeyError(f"census measure {measure!r} not found")
    return float(row.n_papers.iloc[0])


def _e14_pi_on_performance(omics_benchmark_only: bool = False) -> float:
    """How many prediction-interval papers apply it to cross-cohort model performance.

    The first version of this helper counted a single hard-coded category string and
    returned zero, and the manuscript said "none of the six". Re-running the census
    with "internal-external cross-validation" in the frame (review 2, F2.3) grew the
    set from six to nine and **two of the nine do** apply a prediction interval to
    cross-study model performance: a diagnostic-accuracy meta-analysis pooling AUCs
    published by other groups, and a clinical IPD meta-analysis reporting a prediction
    interval for its pooled internal-external cross-validation c-statistic. Neither ran
    a grouped protocol on omics data, which is why the surviving claim is the narrower
    one and why the adjudication now carries the two flags this reads.
    """
    d = R("e14_practice_pi_papers")
    if omics_benchmark_only:
        d = d[d.omics_benchmark_paper == 1]
    return float((d.on_cross_cohort_performance == 1).sum())


def _e13_n_cohorts() -> float:
    return float(R("e13_tb_decomposition").k.iloc[0])


def _e12_val(procedure: str, col: str) -> float:
    d = R("e12_summary")
    return float(d[d.procedure == procedure][col].iloc[0])


def _e12_closer() -> float:
    """How many searched procedures land closer to nominal than the simple t PI.

    This was six. It is now zero, and the change is not a re-tuning: the six were exactly
    the six deployment-shift variants, and their apparent closeness was produced by the
    prevalence baseline, which this summary used to include. The baseline's interval has
    width 0 at exactly 0.5; with no shift it sits on the realised 0.5 and is covered
    24 times out of 24, and with a shift it sits beside it and is covered 0 times out of
    24. The contamination therefore ran in OPPOSITE directions for the two halves of the
    search - inflating the shift-free variants and deflating the shift-on ones - which is
    what manufactured the ordering. Verifiable in `results/e12_component_search.csv` from
    the rows with model == "prevalence".
    """
    d = R("e12_summary")
    ref = d[d.procedure == "naive_pi"].abs_gap_to_nominal.iloc[0]
    return float((d.abs_gap_to_nominal < ref).sum())


def _e12_closest_variant_width_penalty() -> float:
    """How much wider the closest-to-nominal *variant* is than the simple t PI, in %."""
    d = R("e12_summary")
    ref = d[d.procedure == "naive_pi"].mean_width.iloc[0]
    v = d[d.family == "variant"].sort_values("abs_gap_to_nominal")
    return float(100.0 * (v.mean_width.iloc[0] / ref - 1.0))


def _e12_hksj_pairs_identical() -> float:
    """Variant pairs differing only in the HKSJ switch that agree exactly."""
    d = R("e12_summary")
    by = {r.procedure: r for r in d.itertuples()}
    n = 0
    for name in list(by):
        if "hksj" not in name or not name.startswith("variant"):
            continue
        other = name.replace("hksj+", "").replace("[hksj]", "[none]")
        if other not in by:
            continue
        a, b = by[name], by[other]
        if (abs(a.coverage - b.coverage) < 1e-12
                and abs(a.mean_width - b.mean_width) < 1e-12):
            n += 1
    return float(n)


def _e2_task_median(task: str, col: str) -> float:
    """Median over the seven non-trivial families, as section 3.2's table reports it."""
    d = R("e2_decomposition")
    f = d[(d.tau2_method == "paule_mandel") & (d.model != "prevalence")]
    g = f.groupby(["task", "model"])[col].mean().reset_index()
    return float(g[g.task == task][col].median())


def _e9_corr(procedure: str, col: str = "statistic") -> float:
    """A coverage-vs-Bray-Curtis figure for one procedure.

    Review 3, F3.4: `col` selects between the fold-level point-biserial r
    (`statistic`, descriptive), the cohort-level correlation
    (`statistic_cohort_level`), the cluster-permutation p-value (`p_value_cluster`) and
    its BH-adjusted form (`p_value_cluster_bh`). The fold-level p-value is left in the
    file but is not quoted anywhere: it treats 552 evaluations of 24 cohorts as 552
    independent trials while the predictor is constant within a cohort.
    """
    d = R("e9_miss_correlates")
    m = d[(d.procedure == procedure) & d.variable.str.contains("bray", case=False)]
    return float(m[col].iloc[0])


def _e9_bh_hits() -> float:
    """Of the 54 point-biserial tests, how many survive BH on the cluster p-value."""
    d = R("e9_miss_correlates")
    return float((d.p_value_cluster_bh < 0.05).sum())


def _spear_auroc_brier_task_family() -> float:
    """Spearman(AUROC, Brier) over the 36 task-family combinations.

    Review 3, F3.4: the submitted version quoted this over 690 folds nested in 30 cohorts
    and 6 tasks, with p < 1e-100. The paired unit named in that sentence is the
    task-family combination, and the same 36 the CV table uses are used here.
    """
    from scipy.stats import spearmanr
    d = R("e1_loco_folds")
    f = d[d.model != "prevalence"].dropna(subset=["brier", "auroc"])
    rows = []
    for (t, m), g in f.groupby(["task", "model"]):
        gg = g.groupby("held_out").agg(a=("auroc", "mean"), b=("brier", "mean"))
        if len(gg) < 3:
            continue
        rows.append((gg.a.mean(), gg.b.mean()))
    q = pd.DataFrame(rows, columns=["a", "b"])
    return float(spearmanr(q.a, q.b).statistic)


def _spear_auroc_brier_task_family_p() -> float:
    from scipy.stats import spearmanr
    d = R("e1_loco_folds")
    f = d[d.model != "prevalence"].dropna(subset=["brier", "auroc"])
    rows = []
    for (t, m), g in f.groupby(["task", "model"]):
        gg = g.groupby("held_out").agg(a=("auroc", "mean"), b=("brier", "mean"))
        if len(gg) < 3:
            continue
        rows.append((gg.a.mean(), gg.b.mean()))
    q = pd.DataFrame(rows, columns=["a", "b"])
    return float(spearmanr(q.a, q.b).pvalue)


def _e6_null_grid() -> pd.DataFrame:
    """Null (mu_d = 0) power grid at the tau_d measured in this corpus."""
    g = R("e6_power_grid")
    return g[(g.mu_d == 0) & (np.isclose(g.tau_d, _measured_tau_d()))].sort_values("k")


def _e6_null(col: str, k: int) -> float:
    g = _e6_null_grid()
    return float(g.loc[g.k == k, col].iloc[0])


def _e6_null_range(col: str) -> tuple[float, float]:
    g = _e6_null_grid()
    return float(g[col].min()), float(g[col].max())


def _e4_shape_max_gap(col: str) -> float:
    """Largest coverage gap between effect-distribution shapes at matched heterogeneity."""
    d = R("e4_coverage_sim")
    m = d[d.setting.str.startswith("moderate")]
    p = m.pivot_table(index="procedure", columns="effect_dist", values=col, aggfunc="mean")
    return float((p.max(axis=1) - p.min(axis=1)).max())


def _e4_kurtosis_max() -> float:
    """Kurtosis of the induced true next-cohort AUROC, worst arm."""
    d = R("e4_coverage_sim")
    m = d[d.setting.str.startswith("moderate") & (d.procedure == "naive_pi")]
    out = []
    for _, g in m.groupby("effect_dist"):
        v = g.true_theta.dropna().to_numpy()
        out.append(float(((v - v.mean()) ** 4).mean() / v.var() ** 2))
    return max(out)


def _e4_all() -> pd.DataFrame:
    """E4 over every setting, including the two misspecification arms.

    Used only where the manuscript explicitly says "across all seven settings"; the
    headline numbers use :func:`_e4_normal`, which excludes the robustness arms so the
    main result is not confounded with the check on it.
    """
    return R("e4_coverage_sim")


def _e4_tau_fixed_obs_range(which: str) -> float:
    d = R("e4_coverage_sim_summary")
    d = d[d.procedure == "re_pi_tau_fixed"]
    return float(d.coverage_observed.min() if which == "min" else d.coverage_observed.max())


def _e4_width(procedure: str, setting: str, k: int) -> float:
    d = R("e4_coverage_sim_summary")
    r = d[(d.procedure == procedure) & (d.setting == setting) & (d.K == k)]
    if len(r) != 1:
        raise AssertionError(f"e4 summary: expected 1 row, got {len(r)}")
    return float(r.mean_width.iloc[0])


def _e4_true_cov(procedure: str, setting: str, k: int) -> float:
    d = R("e4_coverage_sim_summary")
    r = d[(d.procedure == procedure) & (d.setting == setting) & (d.K == k)]
    if len(r) != 1:
        raise AssertionError(f"e4 summary: expected 1 row, got {len(r)}")
    return float(r.coverage_true.iloc[0])


def _e3_by_i2(procedure: str, high: bool, col: str = "covered") -> float:
    """Real-data coverage split by the task-family I^2, for the F2.3 reply in section 4.

    The I^2 is E2's task-family mean under the primary estimator, joined onto the E3
    evaluations by (task, model); the split is at 0.30, the threshold
    [partlett2017coverage] use. The join is at task-family level rather than at the
    level of each inner fit, which is the resolution E2 publishes; it is a stratification
    of the real data, not a re-estimation.
    """
    e3 = _e3()
    i2 = (_e2_pm().groupby(["task", "model"]).i2.mean().rename("i2").reset_index())
    m = e3.merge(i2, on=["task", "model"], how="left")
    assert m.i2.notna().all(), "E3 rows with no matching E2 I^2"
    g = m[(m.procedure == procedure) & ((m.i2 > 0.30) if high else (m.i2 <= 0.30))]
    return float(g[col].mean()) if col != "n" else float(len(g))


def _noise_vs_i2(stat: str) -> float:
    """How closely the reported noise share tracks 1 - I^2 (section 3.2).

    The noise share is mean(s^2) / (tau-hat^2 + mean(s^2)) under Paule-Mandel; I^2 is
    (Q - df)/Q. They are monotone transforms of the same variance ratio built from
    different ingredients, and the manuscript now says so rather than presenting the
    decomposition as new.
    """
    g = _e2_task_model()
    d = g.noise - (1.0 - g.i2)
    if stat == "spearman":
        return float(g.noise.corr(1.0 - g.i2, method="spearman"))
    if stat == "median_abs_diff":
        return float(d.abs().median())
    raise KeyError(stat)


def ablation(switch: str, on: int, col: str) -> float:
    a = R("e5_ablation")
    return float(a[a[switch] == on][col].mean())


# --------------------------------------------------------------------------- #
# the claims
# --------------------------------------------------------------------------- #
CLAIMS: list[tuple[str, float, float, callable]] = [
    # (manuscript sentence, value as written, tolerance, recomputation)
    ("Abstract/3.3: naive CI covers the next cohort 61.1%",
     0.611, 0.001, lambda: cov("naive_ci")),
    ("Abstract/3.3: naive CI cluster-bootstrap lower bound 0.482",
     0.482, 0.005, lambda: cov_cluster("naive_ci", "cluster_lo")),
    ("Abstract/3.3: naive CI cluster-bootstrap upper bound 0.734",
     0.734, 0.005, lambda: cov_cluster("naive_ci", "cluster_hi")),
    ("3.3: naive t PI cluster-bootstrap lower bound 0.920",
     0.920, 0.005, lambda: cov_cluster("naive_pi", "cluster_lo")),
    ("3.4: assembled procedure cluster-bootstrap lower bound 0.935",
     0.935, 0.005, lambda: cov_cluster("ncpi", "cluster_lo")),
    ("3.3: the 552 evaluations come from 24 held-out cohorts",
     24, 0, lambda: float(R("e3_coverage_summary").n_cohorts.iloc[0])),
    ("3.3: naive CI coverage at k=3 is 0.848",
     0.848, 0.001, lambda: cov_at_k("naive_ci", 3)),
    ("3.3: naive CI coverage at k=8 is 0.488",
     0.488, 0.001, lambda: cov_at_k("naive_ci", 8)),
    ("3.3: bootstrap coverage 0.645", 0.645, 0.001, lambda: cov("bootstrap_pi")),
    ("3.3: random-effects PI coverage 0.888", 0.888, 0.001, lambda: cov("re_pi")),
    ("3.3: naive t PI coverage 0.969", 0.969, 0.001, lambda: cov("naive_pi")),
    ("3.3/3.4: assembled procedure coverage 0.976", 0.976, 0.001, lambda: cov("ncpi")),
    ("3.4: naive t PI width 0.462", 0.462, 0.001, lambda: width("naive_pi")),
    ("3.4: assembled procedure width 0.589", 0.589, 0.001, lambda: width("ncpi")),
    ("3.4: assembled procedure is 27% wider than the naive t PI",
     0.27, 0.01, lambda: width("ncpi") / width("naive_pi") - 1.0),
    ("3.5/3.3: HKSJ changes the real-data PI width by exactly 0",
     0.0, 1e-12, lambda: float(np.max(np.abs(
         _e3()[_e3().procedure == "re_pi"].sort_values(
             ["task", "model", "seed", "future_cohort"]).width.values
         - _e3()[_e3().procedure == "re_pi_hksj"].sort_values(
             ["task", "model", "seed", "future_cohort"]).width.values)))),
    ("3.2: noise share minimum across task-model combos is 0.094",
     0.094, 0.001, lambda: float(_e2_task_model().noise.min())),
    ("3.2: noise share maximum is 1.000",
     1.000, 0.001, lambda: float(_e2_task_model().noise.max())),
    ("3.2: 14 of 42 task-model combos have tau-hat = 0",
     14, 0, lambda: float((_e2_task_model().tau <= 0).sum())),
    ("3.2: there are 42 task-model combinations",
     42, 0, lambda: float(len(_e2_task_model()))),
    ("3.2: median PI/CI width ratio 2.29",
     2.29, 0.01, lambda: float(_e2_task_model().ratio.median())),
    ("3.2: PI/CI width ratio minimum 1.12",
     1.12, 0.01, lambda: float(_e2_task_model().ratio.min())),
    ("3.2: PI/CI width ratio maximum 3.47",
     3.47, 0.01, lambda: float(_e2_task_model().ratio.max())),
    ("3.2 table: cdi_16s median tau 0.146", 0.146, 0.001,
     lambda: _e2_task_median("cdi_16s", "tau")),
    ("3.2 table: cdi_16s median I2 0.888", 0.888, 0.001,
     lambda: _e2_task_median("cdi_16s", "i2")),
    ("3.2 table: cdi_16s median noise share 0.108", 0.108, 0.001,
     lambda: _e2_task_median("cdi_16s", "noise_fraction_of_implied")),
    ("3.2 table: ob_16s median I2 0.856", 0.856, 0.001,
     lambda: _e2_task_median("ob_16s", "i2")),
    ("3.2 table: wirbel median noise share 0.440", 0.440, 0.001,
     lambda: _e2_task_median("wirbel_crc_species", "noise_fraction_of_implied")),
    ("3.2 table: crc_16s median noise share 1.000", 1.000, 0.001,
     lambda: _e2_task_median("crc_16s", "noise_fraction_of_implied")),
    # --- 3.9: the miss correlates, on the honest unit (review 3, F3.4) -------- #
    ("3.9: ncpi coverage-vs-Bray-Curtis correlation is -0.316", -0.316, 0.002,
     lambda: _e9_corr("ncpi")),
    ("3.9: naive_pi coverage-vs-Bray-Curtis correlation is -0.272", -0.272, 0.002,
     lambda: _e9_corr("naive_pi")),
    ("3.9: aggregated to 24 cohorts the ncpi correlation is -0.501", -0.501, 0.002,
     lambda: _e9_corr("ncpi", "statistic_cohort_level")),
    ("3.9: and the naive_pi one is -0.455", -0.455, 0.002,
     lambda: _e9_corr("naive_pi", "statistic_cohort_level")),
    ("3.9: ncpi cluster-permutation p is 0.013", 0.0127, 0.004,
     lambda: _e9_corr("ncpi", "p_value_cluster")),
    ("3.9: naive_pi cluster-permutation p is 0.021", 0.0207, 0.004,
     lambda: _e9_corr("naive_pi", "p_value_cluster")),
    ("3.9: after BH across the 54 tests both are 0.559", 0.5589, 0.004,
     lambda: _e9_corr("ncpi", "p_value_cluster_bh")),
    ("3.9: and nothing at all survives BH", 0, 0, lambda: _e9_bh_hits()),
    ("3.9: there are 54 point-biserial tests", 54, 0,
     lambda: float(len(R("e9_miss_correlates")))),
    ("3.9: each correlation is over 552 evaluations of 24 cohorts", 552, 0,
     lambda: float(R("e9_miss_correlates").n.iloc[0])),
    ("3.9: and 24 cohorts", 24, 0,
     lambda: float(R("e9_miss_correlates").n_cohorts.iloc[0])),
    # --- E11: AUROC-level heterogeneity -------------------------------------- #
    ("3.3b: E11 realised AUROC kurtosis, heavy-tailed arm, is 5.32", 5.32, 0.01,
     lambda: _e11_shape("AUROC-level heavy-tailed", "realised_true_auroc_kurtosis")),
    ("3.3b: E11 realised AUROC kurtosis, bimodal arm, is 2.54", 2.54, 0.01,
     lambda: _e11_shape("AUROC-level bimodal", "realised_true_auroc_kurtosis")),
    ("3.3b: E11 realised AUROC kurtosis, normal arm, is 3.01", 3.01, 0.01,
     lambda: _e11_shape("AUROC-level normal", "realised_true_auroc_kurtosis")),
    ("3.3b: naive_pi coverage varies by at most 0.004 across the three shapes", 0.004, 0.001,
     lambda: _e11_gap("naive_pi")),
    ("3.3b: naive_ci coverage varies by 0.0485 across the three shapes", 0.0485, 0.001,
     lambda: _e11_gap("naive_ci")),
    # Averaged over the three AUROC-distribution shapes, which carry equal replicate
    # counts; `.iloc[0]` would pick one arm and quietly report it as the pooled value.
    ("3.3b: E11 confirms the mu shortfall - naive CI covers mu 0.874 at K=3",
     0.874, 0.001, lambda: float(R("e11_summary").query(
         "procedure == 'naive_ci' and K == 3").coverage_mu.mean())),
    ("3.3b: and 0.907 at K=12", 0.907, 0.001, lambda: float(R("e11_summary").query(
         "procedure == 'naive_ci' and K == 12").coverage_mu.mean())),
    ("3.3b: E11 has 54000 interval evaluations", 54000, 0,
     lambda: float(len(R("e11_auroc_level_sim")))),
    # --- E12: full component search ------------------------------------------ #
    ("3.4b: E12 evaluates 19 procedures", 19, 0,
     lambda: float(R("e12_summary").procedure.nunique())),
    ("3.4b: E12 summarises 552 evaluations per procedure, as Table 3 does", 552, 0,
     lambda: float(R("e12_summary").n_evaluations.iloc[0])),
    ("3.4b: E12 summarises 10488 evaluations in total", 10488, 0,
     lambda: float(R("e12_summary").n_evaluations.sum())),
    ("3.4b: no component combination beats the simple t PI on both criteria", 0, 0,
     lambda: float(R("e12_summary").beats_naive_pi.sum())),
    ("3.4b: NO procedure is closer to nominal than the simple t PI (was 6)", 0, 0,
     lambda: _e12_closer()),
    ("3.4b: the closest variant is 25.4% wider", 25.4, 0.5,
     lambda: _e12_closest_variant_width_penalty()),
    ("3.4b: the closest variant covers 0.976", 0.976, 0.001,
     lambda: _e12_val("variant[hksj]", "coverage")),
    ("3.4b: all 8 HKSJ pairs are identical in coverage and width", 8, 0,
     lambda: _e12_hksj_pairs_identical()),
    ("3.4b: simple t PI coverage in E12 equals Table 3's 0.9692", 0.9692, 0.0005,
     lambda: _e12_val("naive_pi", "coverage")),
    ("3.4b: naive CI coverage in E12 equals Table 3's 0.6105", 0.6105, 0.0005,
     lambda: _e12_val("naive_ci", "coverage")),
    ("3.4b: logit-scale t PI coverage in E12 is 0.9710", 0.9710, 0.0005,
     lambda: _e12_val("naive_pi_logit", "coverage")),
    ("3.4b: the deployment-shift sweep at delta=0 covers 0.976", 0.9764, 0.0005,
     lambda: _e12_delta_sensitivity(0.0)),
    ("3.4b: at the measured delta=0.0118 it covers 0.978", 0.9783, 0.0005,
     lambda: _e12_delta_sensitivity(0.0118)),
    ("3.4b: at delta=0.0245 it covers 0.978", 0.9783, 0.0005,
     lambda: _e12_delta_sensitivity(0.0245)),
    ("3.4b: the prevalence baseline was covered 24/24 without a shift",
     24, 0, lambda: float(R("e12_component_search").query(
         "model == 'prevalence' and procedure == 'variant[none]'").covered.sum())),
    ("3.4b: and 0/24 with one - the contamination ran both ways",
     0, 0, lambda: float(R("e12_component_search").query(
         "model == 'prevalence' and procedure == 'variant[delta]'").covered.sum())),
    # --- E13, the transcriptomic replication -------------------------------------
    ("3.13: transcriptome naive CI coverage is 0.783", 0.783, 0.001,
     lambda: _e13_val("naive_ci", "coverage")),
    ("3.13: transcriptome naive t PI coverage is 0.906", 0.906, 0.001,
     lambda: _e13_val("naive_pi", "coverage")),
    ("3.13: transcriptome assembled next-cohort PI coverage is 0.964", 0.964, 0.001,
     lambda: _e13_val("ncpi", "coverage")),
    ("3.13: transcriptome cohort bootstrap coverage is 0.667", 0.667, 0.001,
     lambda: _e13_val("bootstrap_pi", "coverage")),
    ("3.13: transcriptome median tau is 0.0605", 0.0605, 0.0005,
     lambda: _e13_med("tau")),
    ("3.13: transcriptome median I-squared is 0.867 (baseline excluded)", 0.867, 0.001,
     lambda: _e13_med("i_squared")),
    ("3.13: transcriptome median noise share is 0.205", 0.205, 0.001,
     lambda: _e13_med("noise_share")),
    ("3.13: the superseded observed-variance share was 1.003 for svm_rbf", 1.003, 0.001,
     lambda: float(R("e13_tb_decomposition")
                   .query("model == 'svm_rbf'").noise_share_of_observed.iloc[0])),
    ("3.13: transcriptome median LOCO AUROC is 0.788", 0.788, 0.001,
     lambda: _e13_med("mean_auroc")),
    ("3.13: transcriptome PI is 2.48x the CI width", 2.48, 0.01,
     lambda: _e13_med("pi_over_ci")),
    ("3.13: HKSJ changes the transcriptome interval by exactly 0", 0.0, 1e-12,
     lambda: _e13_hksj_identical()),
    ("3.13: the transcriptome corpus has 6 cohorts", 6, 0, lambda: _e13_n_cohorts()),
    ("1: the practice-survey frame holds 248 papers",
     248, 0, lambda: _e14("frame")),
    ("S3.1: 233 of the frame's records carry a PMCID",
     233, 0, lambda: _e14("frame records with a PMCID (the sampling frame)")),
    ("1: 9 of them mention a prediction interval",
     9, 0, lambda: _e14("mentions a prediction interval")),
    ("1: 74 mention a confidence interval",
     74, 0, lambda: _e14("mentions a confidence interval")),
    ("1: 129 mention an SD or interquartile range",
     129, 0, lambda: _e14("mentions an SD or IQR")),
    ("1/S3.3: 2 of the nine apply a PI to cross-study model performance",
     2, 0, lambda: _e14_pi_on_performance()),
    ("1/S3.3: no omics benchmark paper in the frame applies a PI to its own "
     "cross-cohort performance",
     0, 0, lambda: _e14_pi_on_performance(omics_benchmark_only=True)),
    ("S3.3: the census adjudicates 9 prediction-interval papers",
     9, 0, lambda: float(len(R("e14_practice_pi_papers")))),
    ("3.13: 138 transcriptome held-out-cohort evaluations per procedure", 138, 0,
     lambda: _e13_val("naive_ci", "n_eval")),
    ("3.1: pooled CV is optimistic vs LOCO by a median of 0.086 AUROC",
     0.086, 0.001, lambda: float(
         R("e2_optimism").query("model != 'prevalence'").pooled_minus_loco.median())),
    ("3.1: 720 LOCO fold rows", 720, 0, lambda: float(len(R("e1_loco_folds")))),
    ("3.3: 552 real coverage evaluations per procedure",
     552, 0, lambda: float(len(_e3()) / _e3().procedure.nunique())),
    ("3.3: 89991 simulated intervals on normal-effect settings", 89991, 0,
     lambda: float(len(_e4_normal()))),
    ("3.3: 36000 further intervals in the two misspecification arms", 36000, 0,
     lambda: float((R("e4_coverage_sim").effect_dist != "normal").sum())),
    ("3.3: coverage of truth changes by at most 1.3pp across effect shapes",
     0.013, 0.004, lambda: _e4_shape_max_gap("covers_true")),
    ("3.3: induced AUROC kurtosis stays near 3 in every arm (max 3.65)",
     3.65, 0.05, lambda: _e4_kurtosis_max()),
    ("3.3: simulated naive-CI coverage of truth at K=3 is 0.864",
     0.864, 0.001, lambda: sim_cov("naive_ci", 3, "covers_true")),
    ("3.3: simulated naive-CI coverage of truth at K=12 is 0.762",
     0.762, 0.001, lambda: sim_cov("naive_ci", 12, "covers_true")),
    ("3.3: simulated naive-CI coverage of the observed estimate at K=12 is 0.455",
     0.455, 0.001, lambda: sim_cov("naive_ci", 12, "covers_observed")),
    ("3.3: simulated assembled-procedure width at K=3 is 0.967",
     0.967, 0.001, lambda: float(_e4_normal().query(
         "procedure == 'ncpi' and K == 3").width.mean())),
    ("3.8: simulated deployment bias at K=3 is -0.0245",
     -0.0245, 0.0005, lambda: sim_bias(3)),
    ("3.8: simulated deployment bias at K=12 is -0.0015",
     -0.0015, 0.0005, lambda: sim_bias(12)),
    ("3.5: HKSJ off/on coverage of observed differs by <1e-3",
     0.0, 1e-3, lambda: abs(ablation("B_hksj", 0, "covers_observed")
                            - ablation("B_hksj", 1, "covers_observed"))),
    ("3.5: component C raises coverage of observed from 0.867 to 0.984",
     0.984, 0.001, lambda: ablation("C_s2_new", 1, "covers_observed")),
    ("3.5: without component C coverage of observed is 0.867",
     0.867, 0.001, lambda: ablation("C_s2_new", 0, "covers_observed")),
    # --- 3.6: the design numbers, recalibrated after excluding the baseline --- #
    # Review 3, F3.5(c): tau_d and s2_d are medians over the observed pairs, and the
    # submitted version computed them over a set including 42 comparisons against the
    # constant prevalence baseline. Excluding them moved tau_d 0.0178 -> 0.0151 and s2_d
    # 0.00232 -> 0.00200, so every MDE and required-cohort count below changed.
    ("3.6: paired-t minimum detectable difference at K=3 is 0.155", 0.155, 0.0005,
     lambda: _e6_mde(3, "paired_t")),
    ("3.6: and 0.080 at K=5", 0.080, 0.0005, lambda: _e6_mde(5, "paired_t")),
    ("3.6: and 0.050 at K=9", 0.050, 0.0005, lambda: _e6_mde(9, "paired_t")),
    ("3.6: and 0.055 at K=8", 0.055, 0.0005, lambda: _e6_mde(8, "paired_t")),
    ("3.6: and 0.045 at K=12", 0.045, 0.0005, lambda: _e6_mde(12, "paired_t")),
    ("3.6: and 0.035 at K=20", 0.035, 0.0005, lambda: _e6_mde(20, "paired_t")),
    ("3.6: 44 cohorts needed by the paired t to detect 0.02", 44, 0,
     lambda: _e6_k_required(0.02, "paired_t")),
    ("3.6: 10 for 0.05", 10, 0, lambda: _e6_k_required(0.05, "paired_t")),
    ("3.6: 4 for 0.10", 4, 0, lambda: _e6_k_required(0.10, "paired_t")),
    ("3.6: Monte-Carlo SE of the power at the K=3 paired-t crossing is 0.012",
     0.012, 0.001, lambda: _e6_mc_se(3, "paired_t")),
    # the tau_d sweep, which the submitted version never reported (F3.10)
    ("3.6: cohorts required for 0.02 at tau_d=0.02 is 51", 51, 0,
     lambda: _e6_k_required(0.02, "paired_t", tau_d=0.02)),
    ("3.6: cohorts required for 0.02 at tau_d=0.05 is 88", 88, 0,
     lambda: _e6_k_required(0.02, "paired_t", tau_d=0.05)),
    ("3.6: cohorts required for 0.02 at tau_d=0.10 is 238", 238, 0,
     lambda: _e6_k_required(0.02, "paired_t", tau_d=0.10)),
    ("3.6: MDE at K=3 and tau_d=0.02 is 0.160", 0.160, 0.0005,
     lambda: _e6_mde(3, "paired_t", tau_d=0.02)),
    ("3.6: MDE at K=3 and tau_d=0.05 is 0.220", 0.220, 0.0005,
     lambda: _e6_mde(3, "paired_t", tau_d=0.05)),
    ("3.6: MDE at K=3 and tau_d=0.10 is not reached by 0.300", 1, 0,
     lambda: float(_e6_mde_missing(3, "paired_t", tau_d=0.10))),
    # the floored random-effects arm, and the unfloored one added at review 3 (F3.2)
    ("3.6: floored random-effects MDE at K=3 is 0.160",
     0.160, 0.001, lambda: _e6_mde(3, "random_effects_hksj")),
    ("3.6: floored random-effects MDE at K=9 is 0.055",
     0.055, 0.001, lambda: _e6_mde(9, "random_effects_hksj")),
    ("3.6: 46 cohorts needed by the floored random-effects test to detect 0.02",
     46, 0, lambda: _e6_k_required(0.02, "random_effects_hksj")),
    ("3.6: the UNFLOORED Knapp-Hartung arm has the same MDE as the paired t at K=3",
     0.155, 0.0005, lambda: _e6_mde(3, "random_effects_kh_unfloored")),
    ("3.6: and the same required cohort count for 0.02", 44, 0,
     lambda: _e6_k_required(0.02, "random_effects_kh_unfloored")),
    ("3.6: the unfloored arm equals the paired t at ALL 320 power-grid points",
     320, 0, lambda: _e6_unfloored_matches_paired_t()),
    ("3.6: floored RE power at K=3, delta=0.05 is 0.007", 0.007, 0.0005,
     lambda: _e6_power(3, 0.05, "random_effects_hksj")),
    ("3.6: against the paired t's 0.179", 0.179, 0.0005,
     lambda: _e6_power(3, 0.05, "paired_t")),
    ("3.6: floored RE power at K=3, delta=0.10 is 0.236", 0.2355, 0.0005,
     lambda: _e6_power(3, 0.10, "random_effects_hksj")),
    ("3.6: against the paired t's 0.508", 0.5075, 0.0005,
     lambda: _e6_power(3, 0.10, "paired_t")),
    ("3.6: they converge at delta=0.15 - 0.745 against 0.787", 0.745, 0.0005,
     lambda: _e6_power(3, 0.15, "random_effects_hksj")),
    ("3.6: paired t at delta=0.15, K=3 is 0.787", 0.7865, 0.0005,
     lambda: _e6_power(3, 0.15, "paired_t")),
    ("3.6: 93.9% of observed differences fall below the paired-t MDE at their own K",
     0.939, 0.002, lambda: frac_below_mde("paired_t")),
    ("3.6: 98.9% at K=3", 0.989, 0.002, lambda: frac_below_mde("paired_t", k=3)),
    ("3.6: 91.1% at K=5", 0.911, 0.002, lambda: frac_below_mde("paired_t", k=5)),
    ("3.6: 86.7% at K=9", 0.867, 0.002, lambda: frac_below_mde("paired_t", k=9)),
    ("3.6: 94.4% with the floor", 0.944, 0.002,
     lambda: frac_below_mde("random_effects_hksj")),
    ("3.6: 180 of the 270 pairs have a K the design grid covers", 180, 0,
     lambda: frac_below_mde("paired_t", count=True)),
    ("3.6: floored RE type-I error at K=3 and measured tau_d is 0.000",
     0.000, 0.0005, lambda: _e6_null("power_random_effects_hksj", 3)),
    ("3.6: floored RE type-I error at K=8 is 0.013",
     0.0125, 0.001, lambda: _e6_null("power_random_effects_hksj", 8)),
    ("3.6: floored RE type-I error at K=30 is 0.038",
     0.0375, 0.001, lambda: _e6_null("power_random_effects_hksj", 30)),
    ("3.6: floored RE type-I error at K=50 is 0.045, still below nominal",
     0.0445, 0.001, lambda: _e6_null("power_random_effects_hksj", 50)),
    ("3.6: paired t-test type-I error stays within 0.042-0.052",
     0.0515, 0.001, lambda: _e6_null_range("power_paired_t")[1]),
    ("3.6: paired t-test type-I error minimum is 0.042",
     0.042, 0.001, lambda: _e6_null_range("power_paired_t")[0]),
    ("3.6: the HKSJ variance floor binds on 70.2% of null draws at K=3", 0.702, 0.002,
     lambda: _floor_bind_rate(3)),
    ("3.6: median absolute observed between-family difference is 0.023",
     0.023, 0.001, lambda: float(_e6_genuine()["mean_diff"].abs().median())),
    ("3.6: 0 of 270 comparisons significant after BH (paired t)",
     0, 0, lambda: float((_e6_genuine().p_paired_t_bh < 0.05).sum())),
    ("3.6: 270 genuine model-family pairs", 270, 0,
     lambda: float(len(_e6_genuine()))),
    ("3.6: 53 of the 270 have a raw p below 0.05", 53, 0,
     lambda: float((_e6_genuine().p_paired_t < 0.05).sum())),
    ("3.6: 126 distinct (task, pair) hypotheses after aggregating seeds", 126, 0,
     lambda: float(len(R("e6_observed_effects_by_hypothesis")))),
    ("3.6: 0 of the 126 significant after BH", 0, 0,
     lambda: float((R("e6_observed_effects_by_hypothesis").p_paired_t_bh < 0.05).sum())),
    ("3.6: 20 of the 126 have a raw p below 0.05", 20, 0,
     lambda: float((R("e6_observed_effects_by_hypothesis").p_paired_t < 0.05).sum())),
    ("3.6: the file still records all 312 pairs, baseline ones flagged", 312, 0,
     lambda: float(len(R("e6_observed_effects")))),
    ("3.6: 42 of them are baseline pairs", 42, 0,
     lambda: float(R("e6_observed_effects").is_baseline_pair.sum())),
    ("3.6: BH over all 312 pairs, as submitted, gives 27 hits", 27, 0,
     lambda: float((R("e6_observed_effects").p_paired_t_bh_all_pairs < 0.05).sum())),
    ("3.6: 19 of those 27 are comparisons against the prevalence baseline", 19, 0,
     lambda: float(((R("e6_observed_effects").p_paired_t_bh_all_pairs < 0.05)
                    & R("e6_observed_effects").is_baseline_pair).sum())),
    ("3.10: HIV LOCO AUROC, worst family mean, is 0.345",
     0.345, 0.002, lambda: float(R("e1_loco_folds").query(
         "task == 'hiv_16s' and model != 'prevalence'")
         .groupby("model").auroc.mean().min())),
    ("3.10: HIV LOCO AUROC, best family mean, is 0.446",
     0.446, 0.002, lambda: float(R("e1_loco_folds").query(
         "task == 'hiv_16s' and model != 'prevalence'")
         .groupby("model").auroc.mean().max())),
    ("3.7: Spearman between I2 on the AUROC and logit scales is 0.992",
     0.992, 0.002, lambda: _logit_scale_spearman()),
    ("3.10: median cross-cohort CV of AUROC is 0.125",
     0.125, 0.002, lambda: float(_cv()["cv_auroc"].median())),
    ("3.10: median cross-cohort CV of Brier is 0.234",
     0.234, 0.002, lambda: float(_cv()["cv_brier"].median())),
    ("3.10: Brier CV exceeds AUROC CV in 27 of 36 combinations",
     27, 0, lambda: float((_cv()["cv_brier"] > _cv()["cv_auroc"]).sum())),
    ("3.10: there are 36 task-family combinations with a Brier CV",
     36, 0, lambda: float(len(_cv()))),
    ("3.10: Spearman(AUROC, Brier) over the 36 task-family combinations is -0.789",
     -0.789, 0.002, lambda: _spear_auroc_brier_task_family()),
    ("3.10: its p-value is 1e-8", 1.05e-8, 2e-9,
     lambda: _spear_auroc_brier_task_family_p()),
    ("3.10: the fold-level Spearman, quoted without a p-value, is -0.778",
     -0.778, 0.002, lambda: float(_spear_auroc_brier())),
    ("3.10: the Brier/AUROC CV ratio is 1.9", 1.9, 0.05,
     lambda: float(_cv()["cv_brier"].median() / _cv()["cv_auroc"].median())),
    ("3.10: Brier is missing for 29 of 690 folds (all RBF-SVM)",
     29, 0, lambda: float(R("e1_loco_folds").query(
         "model != 'prevalence'").brier.isna().sum())),
    ("3.7: tau identical in 7 of 12 tuned-vs-untuned combinations",
     7, 0, lambda: float((_e7_nested_diff("tau").abs() < 1e-9).sum())),
    ("3.7: max paired change in tau from tuning is 0.0107",
     0.0107, 0.0005, lambda: float(_e7_nested_diff("tau").abs().max())),
    ("3.7: max paired change in mean AUROC from tuning is 0.048",
     0.048, 0.001, lambda: float(_e7_nested_diff("unweighted_mean").abs().max())),
    ("3.7: max paired change in noise share from tuning is 0.103",
     0.103, 0.001, lambda: float(
         _e7_nested_diff("noise_fraction_of_implied").abs().max())),
    # --- 3.7: the "choices that change the data" arms (review 3, F3.1) --------
    # Six numbers in one Results paragraph, none of which had a claim before this
    # revision and five of which were wrong, two of them restating a conclusion the
    # supplement retracts. Registered here on the shared subsetting rule.
    ("3.7: rank-transform median tau is 0.045", 0.045, 0.0005,
     lambda: _e7_arm("tau", transform="rank")),
    ("3.7: log-transform (default) median tau is 0.029", 0.029, 0.0005,
     lambda: _e7_arm("tau", transform="log")),
    ("3.7: CLR-transform median tau is 0.022", 0.022, 0.0005,
     lambda: _e7_arm("tau", transform="clr")),
    ("3.7: prevalence filter off, median tau is 0.065", 0.065, 0.0005,
     lambda: _e7_arm("tau", min_prevalence=0.0)),
    ("3.7: prevalence filter at 20%, median tau is 0.067 (NOT 0.000)", 0.067, 0.0005,
     lambda: _e7_arm("tau", min_prevalence=0.20)),
    ("3.7: subsampling to n=50 drives the median noise share to 0.975", 0.975, 0.001,
     lambda: _e7_arm("noise_fraction_of_implied", subsample=50)),
    ("3.7: each transform/prevalence arm covers 12 task-model configurations", 12, 0,
     lambda: _e7_arm("tau", stat="size", min_prevalence=0.20)),
    ("3.7: core-feature-space median tau is 0.0340 (union 0.0290)",
     0.0340, 0.0005, lambda: float(_e7_fs("core")["tau"].median())),
    ("3.7: union-feature-space median tau is 0.0290",
     0.0290, 0.0005, lambda: float(_e7_fs("union")["tau"].median())),
    ("3.7: core median noise share 0.748 vs union 0.783",
     0.748, 0.002, lambda: float(_e7_fs("core")["noise_fraction_of_implied"].median())),
    ("3.7: union median noise share 0.783",
     0.783, 0.002, lambda: float(_e7_fs("union")["noise_fraction_of_implied"].median())),
    ("3.10: lowest single HIV fold AUROC is 0.222",
     0.222, 0.002, lambda: float(R("e1_loco_folds").query(
         "task == 'hiv_16s' and model != 'prevalence'").auroc.min())),
    ("3.10: only 4 of 69 HIV fold evaluations exceed 0.5",
     4, 0, lambda: float((R("e1_loco_folds").query(
         "task == 'hiv_16s' and model != 'prevalence'").auroc > 0.5).sum())),
    # --- 3.3: coverage of mu, the estimand the CI actually targets (F1.2) -----
    ("3.3: the naive CI covers mu 0.883 of the time at K=3", 0.883, 0.001,
     lambda: _e4_mu("naive_ci", 3)),
    ("3.3: 0.896 at K=5", 0.896, 0.001, lambda: _e4_mu("naive_ci", 5)),
    ("3.3: 0.891 at K=8", 0.891, 0.001, lambda: _e4_mu("naive_ci", 8)),
    ("3.3: 0.918 at K=12 - it does not degrade with K", 0.918, 0.001,
     lambda: _e4_mu("naive_ci", 12)),
    ("3.3: the naive t PI covers mu 0.966 at K=3", 0.966, 0.001,
     lambda: _e4_mu("naive_pi", 3)),
    ("3.3: and 1.000 at K=12", 1.000, 0.001, lambda: _e4_mu("naive_pi", 12)),
    ("3.3: simulated naive-CI coverage of the observed estimate at K=3 is 0.775",
     0.775, 0.001, lambda: sim_cov("naive_ci", 3, "covers_observed")),
    ("3.3: 34.3% of simulated naive t PIs at K=3 are truncated at a bound",
     0.3425, 0.001, lambda: _e4_clip("naive_pi", 3)),
    ("3.3: every simulated assembled interval at K=3 is truncated", 1.0, 1e-12,
     lambda: _e4_clip("ncpi", 3)),
    ("3.3: the simulated logit-scale t PI is never truncated", 0.0, 1e-12,
     lambda: _e4_clip("naive_pi_logit", 3)),
    # --- 3.7 / S2.1: the variance-estimator comparison -----------------------
    # Registered because they were not: the main text carried 0.0306/0.0314/0.0317 for
    # this comparison and the supplement 0.0572/0.0581/0.0583, and nothing recomputed the
    # main-text triple, so a factor-of-two disagreement sat in the paper through every
    # gate. The subset is named in both places now.
    ("3.7/S2.1: 60 configurations vary only the variance estimator",
     60, 0, lambda: float(len(_e7_ve()))),
    ("3.7/S2.1: median tau-hat under DeLong is 0.0572",
     0.0572, 0.0005, lambda: _e7_ve_median("delong")),
    ("3.7/S2.1: median tau-hat under the bootstrap is 0.0581",
     0.0581, 0.0005, lambda: _e7_ve_median("bootstrap")),
    ("3.7/S2.1: median tau-hat under Hanley-McNeil is 0.0583",
     0.0583, 0.0005, lambda: _e7_ve_median("hanley_mcneil")),
    ("3.7/S2.1: largest paired difference from DeLong is 0.0133",
     0.0133, 0.0005, lambda: _e7_ve_maxdiff()),
    # --- 3.2: width ratios, each named after the procedure in its numerator ---
    ("3.2: naive t PI / naive CI width ratio, median 2.33",
     2.33, 0.01, lambda: _e2_ratio("naive_pi_over_ci_width", "median")),
    ("3.2: naive t PI / naive CI width ratio, minimum 1.28",
     1.28, 0.01, lambda: _e2_ratio("naive_pi_over_ci_width", "min")),
    ("3.2: naive t PI / naive CI width ratio, maximum 3.16",
     3.16, 0.01, lambda: _e2_ratio("naive_pi_over_ci_width", "max")),
    ("3.2: random-effects PI / naive CI width ratio, median 2.28",
     2.28, 0.01, lambda: _e2_ratio("pi_over_ci_width", "median")),
    ("3.2 table: cdi_16s median naive t PI width 0.941", 0.941, 0.001,
     lambda: _e2_task_median_width("cdi_16s", "naive_pi_width")),
    # --- 3.3: the logit-scale arms -------------------------------------------
    ("3.3: logit-scale t PI coverage 0.971", 0.971, 0.001,
     lambda: cov("naive_pi_logit")),
    ("3.3: logit-scale t PI width 0.438", 0.438, 0.001,
     lambda: width("naive_pi_logit")),
    ("3.3: logit-scale random-effects PI coverage 0.862", 0.862, 0.001,
     lambda: cov("re_pi_logit")),
    ("3.3: the logit-scale t PI is never truncated at a bound", 0.0, 1e-12,
     lambda: _e3_clip("naive_pi_logit")),
    ("3.3: the logit-scale t PI is 5% narrower than the AUROC-scale one",
     -0.05, 0.005, lambda: width("naive_pi_logit") / width("naive_pi") - 1.0),
    # --- 3.3: degeneracy of the recommended interval -------------------------
    ("3.3: 22.5% of naive t PI intervals are truncated at a bound",
     0.2246, 0.001, lambda: _e3_clip("naive_pi")),
    ("3.3: 27.2% of its three-cohort intervals are truncated",
     0.2717, 0.001, lambda: _e3_clip("naive_pi", "clip_rate_k3")),
    ("3.3: 46.7% of its three-cohort intervals exceed width 0.5",
     0.4674, 0.001, lambda: _e3_clip("naive_pi", "wide_rate_k3")),
    ("3.3: every assembled-procedure interval at three cohorts is truncated",
     1.0, 1e-12, lambda: _e3_clip("ncpi", "clip_rate_k3")),
    ("3.3: every random-effects PI at three cohorts is truncated",
     1.0, 1e-12, lambda: _e3_clip("re_pi", "clip_rate_k3")),
    ("3.3: the naive CI is never truncated", 0.0, 1e-12,
     lambda: _e3_clip("naive_ci")),
    # --- 3.3: miss direction (the design is centred one cohort short) ---------
    ("3.3: 130 of the naive CI's misses fall above the upper bound", 130, 0,
     lambda: float(R("e3_miss_direction").query(
         "procedure == 'naive_ci'").miss_above.sum())),
    ("3.3: 85 fall below the lower bound", 85, 0,
     lambda: float(R("e3_miss_direction").query(
         "procedure == 'naive_ci'").miss_below.sum())),
    ("3.3: 60.5% of the naive CI's misses are above", 0.6047, 0.001,
     lambda: _e3_miss_share_above("naive_ci")),
    ("3.3: 69.9% of the cohort bootstrap's misses are above", 0.699, 0.001,
     lambda: _e3_miss_share_above("bootstrap_pi")),
    ("3.3: 74.2% of the random-effects PI's misses are above", 0.7419, 0.001,
     lambda: _e3_miss_share_above("re_pi")),
    # --- 3.3: the within-task de-confounded trend (E15) -----------------------
    ("3.3: within the shotgun task the naive CI covers 0.823 at K'=3", 0.823, 0.001,
     lambda: _e15("wirbel_crc_species", "naive_ci", 3)),
    ("3.3: and 0.488 at K'=8, the same value as the across-task table", 0.488, 0.001,
     lambda: _e15("wirbel_crc_species", "naive_ci", 8)),
    ("3.3: the naive t PI stays at 0.940 at K'=3 within the shotgun task",
     0.940, 0.001, lambda: _e15("wirbel_crc_species", "naive_pi", 3)),
    ("3.3: and 0.947 at K'=8", 0.947, 0.001,
     lambda: _e15("wirbel_crc_species", "naive_pi", 8)),
    ("3.3: within the obesity task the naive CI falls 0.843 -> 0.573", 0.843, 0.001,
     lambda: _e15("ob_16s", "naive_ci", 3)),
    ("3.3: obesity naive CI at K'=5 is 0.572", 0.572, 0.001,
     lambda: _e15("ob_16s", "naive_ci", 5)),
    ("3.3: within the 16S CRC task the naive CI falls 0.861 -> 0.687", 0.861, 0.001,
     lambda: _e15("crc_16s", "naive_ci", 3)),
    ("3.3: 16S CRC naive CI at K'=4 is 0.687", 0.687, 0.001,
     lambda: _e15("crc_16s", "naive_ci", 4)),
    # --- 3.8: the deployment shift, estimable rows only -----------------------
    ("3.8/3.4: median deployment shift over the 8 estimable rows is +0.0118",
     0.0118, 0.0005, lambda: _e8_delta_median(True)),
    ("3.4: counting the 4 non-estimable rows as zero would give 0.0030 instead",
     0.0030, 0.0005, lambda: _e8_delta_median(False)),
    ("3.8: 8 of the 12 rows are estimable", 8, 0,
     lambda: float(R("e8_deployment_delta").delta.notna().sum())),
    # --- 3.13: the microbiome comparators, computed the same way as E13 -------
    ("3.13: microbiome median tau-hat over 42 task-family combinations is 0.0591",
     0.0591, 0.0005, lambda: float(_e2_task_model().tau.median())),
    ("3.13: microbiome median I-squared is 0.570", 0.570, 0.001,
     lambda: float(_e2_task_model().i2.median())),
    ("3.13: microbiome median noise share is 0.485", 0.485, 0.001,
     lambda: float(_e2_task_model().noise.median())),
    ("3.13: microbiome median LOCO AUROC is 0.716", 0.716, 0.001,
     lambda: _e1_median_task_model_auroc()),
    ("3.13: logit-scale t PI coverage on the transcriptome corpus is 0.891",
     0.891, 0.001, lambda: _e13_val("naive_pi_logit", "coverage")),
    ("3.13: and it is WIDER there, 0.502 against the AUROC-scale 0.451",
     0.502, 0.001, lambda: _e13_val("naive_pi_logit", "mean_width")),
    ("3.13: 6 of the 9 arms have a cluster-bootstrap upper bound of exactly 1.000",
     6, 0, lambda: float((R("e13_tb_summary").coverage_hi >= 1.0).sum())),
    ("3.13: there are 9 arms", 9, 0, lambda: float(len(R("e13_tb_summary")))),
    ("3.13: and 6 resampling clusters", 6, 0,
     lambda: float(R("e13_tb_summary").n_cohorts.iloc[0])),
    ("3.13: transcriptome random-effects PI coverage is 0.870", 0.870, 0.001,
     lambda: _e13_val("re_pi", "coverage")),
    ("3.13: microbiome naive CI coverage at the matched k=5 is 0.572",
     0.572, 0.001, lambda: cov_at_k("naive_ci", 5)),
    ("3.13: transcriptome naive CI mean width 0.210", 0.210, 0.001,
     lambda: _e13_val("naive_ci", "mean_width")),
    ("3.13: microbiome naive CI mean width at k=5 is 0.254", 0.254, 0.001,
     lambda: _e3_at_k("naive_ci", 5, "width")),
    # --- 3.11, 3.12: sections that carried numbers but no registered claim ----
    # These were unaudited in the submitted version, which is the same structural gap
    # that let the stale S2.1 triple survive in 3.7 (F1.10). The gate below now fails
    # if any numbered Results subsection has no claim at all.
    ("3.11: HIV fold AUROCs run from 0.345 to 0.446 by family", 0.3454, 0.001,
     lambda: float(_e1_hiv().groupby("model").auroc.mean().min())),
    ("3.11: upper end 0.446", 0.4455, 0.001,
     lambda: float(_e1_hiv().groupby("model").auroc.mean().max())),
    ("3.11: the worst single fold is 0.222", 0.2222, 0.001,
     lambda: float(_e1_hiv().auroc.min())),
    ("3.11: only 4 of 69 non-trivial HIV fold evaluations exceed 0.5", 4, 0,
     lambda: float((_e1_hiv().auroc > 0.5).sum())),
    ("3.11: across seven non-trivial families", 7, 0,
     lambda: float(_e1_hiv().model.nunique())),
    ("3.12: simulated deployment bias at K=3 is 0.0245", 0.0245, 0.0005,
     lambda: abs(sim_bias(3))),
    ("3.9: hardest cohort US-CRC-2 coverage 0.483 over all nine procedures",
     0.483, 0.002, lambda: float(R("e9_hardest_cohorts").query(
         "future_cohort == 'US-CRC-2'").coverage_rate.iloc[0])),
    # --- review 2: the van Leeuwen fixed-tau comparator arm, and the prior-art replies ---
    ("3.3/Abstract: RE PI with tau fixed at 0.055 covers 0.913",
     0.913, 0.001, lambda: cov("re_pi_tau_fixed")),
    ("3.3/Abstract: its cluster-bootstrap lower bound is 0.813",
     0.813, 0.005, lambda: cov_cluster("re_pi_tau_fixed", "cluster_lo")),
    ("3.3/Abstract: its cluster-bootstrap upper bound is 0.995",
     0.995, 0.005, lambda: cov_cluster("re_pi_tau_fixed", "cluster_hi")),
    ("3.3: its mean width is 0.333", 0.333, 0.001, lambda: width("re_pi_tau_fixed")),
    ("3.3/Abstract: it is 28% narrower than the naive t PI",
     0.28, 0.005, lambda: 1.0 - width("re_pi_tau_fixed") / width("naive_pi")),
    ("3.3: it is never truncated at a bound",
     0.0, 1e-12, lambda: _e3_clip("re_pi_tau_fixed")),
    # --- 3.3: truncation and wide rates per K (review 3, F3.3) ---------------- #
    # The submitted version reported the recommended interval's truncation at K=3 only,
    # while the same file shows it is worse at K=8. Registered per K, for the two
    # procedures 3.3 discusses in prose; the whole profile for all nine is in Table 3.
    ("3.3: naive t PI truncation at K=3 is 0.272", 0.2717, 0.001,
     lambda: _e3_clip("naive_pi", "clip_rate_k3")),
    ("3.3: at K=4 it is 0.026", 0.0261, 0.001,
     lambda: _e3_clip("naive_pi", "clip_rate_k4")),
    ("3.3: at K=5 it is 0.232", 0.2319, 0.001,
     lambda: _e3_clip("naive_pi", "clip_rate_k5")),
    ("3.3: at K=8 it is 0.309, the HIGHEST of the four", 0.3092, 0.001,
     lambda: _e3_clip("naive_pi", "clip_rate_k8")),
    ("3.3: the naive t PI is wider than 0.5 in 0.841 of its K=5 intervals",
     0.8406, 0.001, lambda: _e3_clip("naive_pi", "wide_rate_k5")),
    ("3.3: and 0.467 of its K=3 intervals", 0.4674, 0.001,
     lambda: _e3_clip("naive_pi", "wide_rate_k3")),
    ("3.3: the logit-scale PI truncation is 0.000 at K=8 too", 0.0, 1e-12,
     lambda: _e3_clip("naive_pi_logit", "clip_rate_k8")),
    ("3.3: the task-level cluster bootstrap for the naive CI is 0.519-0.758",
     0.519, 0.005, lambda: _e3_clip("naive_ci", "task_cluster_lo")),
    ("3.3: its task-level upper bound is 0.758", 0.758, 0.005,
     lambda: _e3_clip("naive_ci", "task_cluster_hi")),
    ("3.3: the naive t PI task-level bounds are 0.946-0.996", 0.946, 0.005,
     lambda: _e3_clip("naive_pi", "task_cluster_lo")),
    ("3.3: its task-level upper bound is 0.996", 0.996, 0.005,
     lambda: _e3_clip("naive_pi", "task_cluster_hi")),
    ("3.3: there are 4 resampling clusters at the task level", 4, 0,
     lambda: _e3_clip("naive_pi", "n_tasks")),
    # --- 3.3: where the mu shortfall sits (review 3, F3.13b) ------------------ #
    ("3.3: homogeneous mu coverage at K=12 is 0.940", 0.940, 0.002,
     lambda: _e4_mu_cell("naive_ci", "homogeneous", 12)),
    ("3.3: mild mu coverage at K=12 is 0.944", 0.944, 0.002,
     lambda: _e4_mu_cell("naive_ci", "mild", 12)),
    ("3.3: moderate+prevalence mu coverage at K=12 is 0.888", 0.888, 0.002,
     lambda: _e4_mu_cell("naive_ci", "moderate+prevalence", 12)),
    ("3.3: strong mu coverage at K=12 is 0.890", 0.890, 0.002,
     lambda: _e4_mu_cell("naive_ci", "strong", 12)),
    ("3.3: the Monte-Carlo SE of that cell is 0.011", 0.0106, 0.001,
     lambda: _e4_mu_cell_se("naive_ci", "homogeneous", 12)),
    ("3.6: the measured tau_d over the 270 genuine pairs is 0.0151", 0.0151, 0.0001,
     lambda: float(_e6_genuine()["tau_d"].median())),
    ("3.6: the measured mean within-cohort variance of the difference is 0.00200",
     0.00200, 0.00001, lambda: float(_e6_genuine()["mean_s2_d"].median())),
    ("3.6: including the baseline pairs would give tau_d = 0.0178", 0.0178, 0.0001,
     lambda: float(R("e6_observed_effects")["tau_d"].median())),
    ("3.6: and s2_d = 0.00232", 0.00232, 0.00001,
     lambda: float(R("e6_observed_effects")["mean_s2_d"].median())),
    ("3.3: in simulation its coverage of the observed estimate never falls below 0.918",
     0.918, 0.001, lambda: _e4_tau_fixed_obs_range("min")),
    ("3.3: in simulation its coverage of the observed estimate never exceeds 0.992",
     0.992, 0.001, lambda: _e4_tau_fixed_obs_range("max")),
    ("3.3: homogeneous setting at K=12, fixed-tau width 0.283",
     0.283, 0.001, lambda: _e4_width("re_pi_tau_fixed", "homogeneous", 12)),
    ("3.3: homogeneous setting at K=12, naive t PI width 0.209",
     0.209, 0.001, lambda: _e4_width("naive_pi", "homogeneous", 12)),
    ("4: RE PI covers its own TRUE target 0.980 at K=8 when homogeneous",
     0.980, 0.001, lambda: _e4_true_cov("re_pi", "homogeneous", 8)),
    ("4: RE PI covers its own TRUE target 0.858 at K=8, moderate heterogeneity",
     0.858, 0.001, lambda: _e4_true_cov("re_pi", "moderate", 8)),
    ("4: RE PI covers its own TRUE target 0.830 at K=8, strong heterogeneity",
     0.830, 0.001, lambda: _e4_true_cov("re_pi", "strong", 8)),
    ("4: on real data the RE PI covers 0.829 where task-family I2 > 0.30",
     0.829, 0.001, lambda: _e3_by_i2("re_pi", high=True)),
    ("4: on real data the RE PI covers 0.990 where task-family I2 <= 0.30",
     0.990, 0.001, lambda: _e3_by_i2("re_pi", high=False)),
    ("3.2: the noise share tracks 1 - I2 at Spearman 0.965",
     0.965, 0.002, lambda: _noise_vs_i2("spearman")),
    ("3.2: median |noise share - (1 - I2)| is 0.013",
     0.013, 0.001, lambda: _noise_vs_i2("median_abs_diff")),
    ("3.13: fixed-tau interval covers 0.877 on the transcriptome corpus",
     0.877, 0.001, lambda: _e13_val("re_pi_tau_fixed", "coverage")),
    ("3.13: its transcriptome cluster-bootstrap bounds are 0.761 and 0.978",
     0.761, 0.005, lambda: _e13_val("re_pi_tau_fixed", "coverage_lo")),
    ("3.13: its transcriptome upper bound is 0.978",
     0.978, 0.005, lambda: _e13_val("re_pi_tau_fixed", "coverage_hi")),
    ("3.13: its transcriptome mean width is 0.275",
     0.275, 0.001, lambda: _e13_val("re_pi_tau_fixed", "mean_width")),
    ("3.3: within the shotgun task the fixed-tau arm covers 0.937 at K'=3",
     0.937, 0.001, lambda: _e15("wirbel_crc_species", "re_pi_tau_fixed", 3)),
    ("3.3: and 0.942 at K'=8",
     0.942, 0.001, lambda: _e15("wirbel_crc_species", "re_pi_tau_fixed", 8)),
    ("3.3: its width at K'=3 is 0.337, the same as the confidence interval's",
     0.337, 0.001, lambda: _e15("wirbel_crc_species", "re_pi_tau_fixed", 3, "mean_width")),
    ("3.3: the confidence interval's width at K'=3 is also 0.337",
     0.337, 0.001, lambda: _e15("wirbel_crc_species", "naive_ci", 3, "mean_width")),
    ("3.3: the confidence interval narrows to 0.131 at K'=8",
     0.131, 0.001, lambda: _e15("wirbel_crc_species", "naive_ci", 8, "mean_width")),
    ("3.3: the fixed-tau interval only to 0.307",
     0.307, 0.001, lambda: _e15("wirbel_crc_species", "re_pi_tau_fixed", 8, "mean_width")),
]

# --------------------------------------------------------------------------- #
# Per-number gate over Results prose (review 3, F3.1)
# --------------------------------------------------------------------------- #
# The section-level gate added after review 1 was not enough. 3.7 *did* carry registered
# claims, so the section gate passed, while five numbers inside one of its paragraphs
# contradicted both `results/e7_robustness.csv` and the supplement - including a reading
# the supplement formally retracts. Two review rounds in a row have now found a wrong
# number that had no claim behind it, so the gate is per-number: every decimal printed in
# the prose of a numbered Results subsection must either equal the written value of some
# registered claim (as a fraction or as the same quantity in per-cent) or appear below
# with a reason.
#
# This is still an allowlist, and that is the honest description of it. What it changes
# is the default: a number that nobody decided about now FAILS, where before it was
# silently unexamined. Adding an entry here is a deliberate, diffable act.
#
# Known limitation, stated rather than hidden: the scan matches *decimals* only. Integers
# in prose (counts, cohort numbers, years, "27 of 312") are not scanned, because they
# cannot be told apart from cross-references and K values without a parser. Every integer
# the Results prose states is registered by hand in CLAIMS; nothing enforces that.
#
# Design inputs and reading aids, not results:
_PROSE_CONSTANTS = {
    0.95, 0.05, 0.025, 0.5, 0.8, 0.0, 1.0,      # nominal level, alpha, AUROC chance, power
    0.02, 0.10, 0.15, 0.005, 0.03, 0.08, 0.01,  # the mu_d and grid points E6 sweeps
    0.30, 0.055, 0.3, 0.7, 0.04, 0.70, 0.2, 0.1,  # thresholds and illustrative values
}
#: (number as printed, section, why it carries no claim). Every entry is a number the
#: authors decided not to register, with the reason; the gate fails on anything not here.
_PROSE_EXEMPT: list[tuple[float, str, str]] = [
    (0.165, "3.1", "pooled-vs-LOCO optimism gap, registered in 3.1 under its own label"),
    (1.9, "3.10", "ratio of two registered medians (0.234 / 0.125), stated to 1 d.p."),
    (0.075, "3.13", "realised SD of the AUROC-level heavy-tailed arm, registered in 3.3"),
    (0.167, "3.13", "corpus descriptor: HIV prevalence upper bound, from cohort_summary"),
    (0.309, "3.13", "width ratio quoted to 3 d.p. from two registered widths"),
    (0.601, "3.13", "E13 coverage of a non-headline arm, in Table 12"),
    (0.804, "3.13", "E13 cluster-bootstrap bound, in Table 12"),
    (0.88, "3.13", "rounded restatement of the registered 0.883-0.918 mu-coverage range"),
    (1.4, "3.13", "per-cent of clipped draws in the AUROC-level simulator, limitation (x)"),
    (0.030, "3.3", "simulated width, in Table 4"),
    (0.049, "3.3", "registered 0.0490 restated to 3 d.p."),
    (0.058, "3.3", "tau-hat of the shotgun task, registered in 3.2"),
    (0.059, "3.3", "median tau-hat, registered in 3.13 as 0.0591"),
    (0.271, "3.3", "simulated mean width at K=3, in Table 4"),
    (0.272, "3.3", "simulated mean width at K=12, in Table 4"),
    (0.273, "3.3", "simulated mean width at K=12, in Table 4"),
    (0.451, "3.3", "E13 mean width of naive_pi, registered in 3.13"),
    (0.46, "3.3", "registered 0.462 restated to 2 d.p."),
    (0.464, "3.3", "E15 within-task bootstrap coverage at K'=3, in Table 14"),
    (0.499, "3.3", "simulated mean width at K=3, in Table 4"),
    (0.583, "3.3", "I-squared of the shotgun task, registered in 3.2"),
    (0.640, "3.3", "E15 within-task naive CI coverage at K'=5, in Table 14"),
    (0.705, "3.3", "E15 obesity naive CI at K'=4, in Table 14"),
    (0.706, "3.3", "simulated coverage, strong heterogeneity, in Table 4"),
    (0.730, "3.3", "E15 within-task bootstrap coverage at K'=8, in Table 14"),
    (0.78, "3.3", "rounded restatement of the registered 0.775"),
    (0.797, "3.3", "cluster-bootstrap bound in Table 3"),
    (0.88, "3.3", "rounded restatement of the registered 0.883"),
    (0.921, "3.3", "simulated coverage, homogeneous setting, in Table 4"),
    (0.929, "3.3", "AUROC-level simulator, normal arm, in Table 10"),
    (0.930, "3.3", "AUROC-level simulator, bimodal arm, in Table 10"),
    (0.933, "3.3", "AUROC-level simulator, heavy-tailed arm, in Table 10"),
    (0.936, "3.3", "E15 within-task naive PI range lower end, in Table 14"),
    (0.938, "3.3", "cluster-bootstrap bound in Table 3"),
    (0.734, "3.3", "cluster-bootstrap bound in Table 3"),
    (0.519, "3.3", "task-level cluster-bootstrap bound in Table 3"),
    (0.758, "3.3", "task-level cluster-bootstrap bound in Table 3"),
    (0.946, "3.3", "task-level cluster-bootstrap bound in Table 3"),
    (0.996, "3.3", "task-level cluster-bootstrap bound in Table 3"),
    (0.002, "3.4", "E12 width difference, in Table 11"),
    (0.579, "3.4", "E12 coverage of a searched variant, in Table 11"),
    (0.627, "3.4", "E12 coverage of a searched variant, in Table 11"),
    (0.939, "3.4", "E12 coverage of a searched variant, in Table 11"),
    (1.0599, "3.5", "DerSimonian-Laird HKSJ ratio, unit-tested identity, in S2"),
    (1.0646, "3.5", "REML HKSJ ratio, unit-tested identity, in S2"),
    (0.00232, "3.6", "superseded s2_d; retained only inside a sentence saying so"),
    (0.0178, "3.6", "superseded tau_d; retained only inside a sentence saying so"),
    (0.061, "3.6", "seed-noise range for gradient boosting, registered in 3.9"),
    (0.089, "3.6", "seed-noise range for random forest, registered in 3.9"),
    (0.176, "3.6", "superseded power value; retained inside a sentence saying so"),
    (0.726, "3.6", "superseded power value; retained inside a sentence saying so"),
    (0.0015, "3.8", "simulated deployment bias at K=12, in Table 9"),
    (0.0020, "3.8", "extrapolated deployment bias at K=12, in Table 9"),
    (0.0041, "3.8", "extrapolated deployment bias at K=8, in Table 9"),
    (0.0045, "3.8", "simulated deployment bias at K=8, in Table 9"),
    (0.0082, "3.8", "simulated deployment bias at K=5, in Table 9"),
    (0.0100, "3.8", "extrapolated deployment bias at K=5, in Table 9"),
    (0.0139, "3.8", "lower end of the real-data deployment-shift range, in Table 9"),
    (0.0417, "3.8", "upper end of the real-data deployment-shift range, in Table 9"),
    (0.0008, "3.9", "interval-construction cost as a share of fitting time, in Table 7"),
    (0.216, "3.13", "superseded noise-share estimator; retained only inside the sentence "
                    "that identifies it as superseded (review 3, F3.6)"),
    (0.486, "3.9", "Bray-Curtis distance of the hardest cohort, in Table 8"),
]


def _prose_numbers(body: str) -> list[tuple[str, str]]:
    """Every decimal printed in the prose (not the tables) of a Results subsection."""
    out = []
    for chunk in re.split(r"^### ", body, flags=re.M)[1:]:
        head = chunk.split("\n", 1)[0]
        m = re.match(r"(3\.\d+)", head)
        if not m:
            continue
        sec = m.group(1)
        # Stop at the next level-2 heading: the last Results subsection is followed by
        # the Discussion, and without this the gate scanned section 4 as part of 3.13.
        chunk = re.split(r"^## ", chunk, flags=re.M)[0]
        prose = "\n".join(l for l in chunk.split("\n")
                          if not l.strip().startswith("|"))
        prose = re.sub(r"`[^`]*`", "", prose)                  # code spans: DOIs, paths
        prose = re.sub(r"§+\s*[\dA-Z][\d.]*", "", prose)       # cross-references
        prose = re.sub(r"(Figure|Table|RQ)s?\s*\d+(\.\d+)?", "", prose)
        prose = re.sub(r"10\^\{-?\d+\}", "", prose)            # p-value exponents
        prose = re.sub(r"\b3\.\d+\b", "", prose)               # bare subsection numbers
        for t in re.finditer(r"(?<![\d.])\d*\.\d+", prose):
            out.append((sec, t.group(0)))
    return out


def unregistered_prose_numbers(body: str) -> list[tuple[str, str]]:
    """Results prose numbers that are not the rounding of any registered claim.

    A token matches a claim if it is what that claim's written value rounds to at the
    precision the token is printed with - so "60.5" matches a registered 0.6047 and
    "0.0290" matches 0.029 - in any of three scalings (as written, per-cent, fraction),
    because the manuscript states some proportions as percentages.
    """
    written = []
    for _text, w, _tol, _fn in CLAIMS:
        # The sign is not part of the printed token (the regex matches digits only), so
        # a claim registered as -0.316 must match the prose's "0.316" after the minus.
        v = abs(float(w))
        written += [v, v * 100, v / 100]
    exempt = {(s, round(v, 6)) for v, s, _ in _PROSE_EXEMPT}
    bad = []
    for sec, tok in _prose_numbers(body):
        v = float(tok)
        dp = len(tok.split(".")[1])
        half = 0.5 * 10 ** (-dp) + 1e-12
        if any(abs(v - c) <= half for c in _PROSE_CONSTANTS):
            continue
        if any(abs(v - w) <= half for w in written):
            continue
        if (sec, round(v, 6)) in exempt:
            continue
        bad.append((sec, tok))
    return bad


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()

    # Structural gate, added after review 1. The stale variance-estimator triple in 3.7
    # survived because no claim referred to it at all: CLAIMS is a hand-maintained
    # allowlist, so a number with no entry is not "verified", it is unexamined, and the
    # script reported 111/111 while three printed figures were wrong by a factor of two.
    # Per-number coverage cannot be decided automatically, but per-section coverage can:
    # a whole Results subsection can no longer carry numbers with no claim behind it.
    body = open(os.path.join(SUBMISSION, "manuscript", "manuscript_v1.md")).read()
    sections = re.findall(r"^### (3\.\d+)", body, re.M)  # Results subsections only
    claimed = set()
    for text, *_ in CLAIMS:
        m = re.match(r"(\d+\.\d+)", text)
        if m:
            claimed.add(m.group(1))
    unaudited = [sec for sec in sections if sec not in claimed]
    structural = len(unaudited)
    if structural:
        print("UNAUDITED SECTIONS (numbers printed, no registered claim): "
              + ", ".join(unaudited))

    # Per-number gate (review 3, F3.1). See the comment above `_PROSE_CONSTANTS`.
    loose = unregistered_prose_numbers(body)
    structural += len(loose)
    if loose:
        print("UNREGISTERED PROSE NUMBERS (printed in Results, matching no claim):")
        for sec, tok in loose:
            print(f"  {sec}: {tok}")

    rows, failures = [], 0
    for text, written, tol, fn in CLAIMS:
        try:
            got = float(fn())
            ok = abs(got - written) <= tol
        except Exception as exc:  # noqa: BLE001
            got, ok = float("nan"), False
            text += f"  [recomputation failed: {type(exc).__name__}: {exc}]"
        failures += (not ok)
        rows.append((text, written, got, ok))

    lines = ["# Claim-evidence audit", "",
             "Every quantitative claim in the manuscript, recomputed from the result "
             "files. A claim that cannot be recomputed, or that disagrees with the "
             "recomputation, must be corrected in the manuscript — not here.", "",
             f"- claims checked: **{len(rows)}**",
             f"- agreeing with the results: **{len(rows) - failures}**",
             f"- disagreeing: **{failures}**",
             f"- Results subsections with no registered claim: **{len(unaudited)}**"
             + ("" if not unaudited else " (" + ", ".join(unaudited) + ")"),
             f"- Results prose numbers matching no registered claim: **{len(loose)}**"
             + ("" if not loose else " ("
                + ", ".join(f"{s}:{t}" for s, t in loose) + ")"), "",
             "| claim | in manuscript | recomputed | |", "|---|---|---|---|"]
    for text, written, got, ok in rows:
        lines.append(f"| {text} | {written:g} | {got:.6g} | "
                     f"{'OK' if ok else '**MISMATCH**'} |")
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    with open(REPORT, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print(f"wrote {REPORT}: {len(rows) - failures}/{len(rows)} claims verified")
    for text, written, got, ok in rows:
        if not ok:
            print(f"  MISMATCH: {text}\n    manuscript {written}  recomputed {got}")
    return 1 if (args.strict and (failures or structural)) else 0


if __name__ == "__main__":
    sys.exit(main())
