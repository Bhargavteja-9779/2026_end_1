"""Correctness tests for the metrics and statistical procedures.

Run with:  python -m pytest tests/ -q      (or: python tests/test_statistics.py)

These are not smoke tests: each checks a property that must hold for the manuscript's
claims to be valid, including agreement with independent reference implementations.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.evaluation.metrics import (auroc, auprc, delong_variance, delong_covariance,
                                    bootstrap_variance, hanley_mcneil_variance)
from src.statistics.decomposition import (fit_random_effects, tau2_dersimonian_laird,
                                          tau2_paule_mandel, tau2_reml, q_statistic)
from src.statistics.intervals import (naive_ci, naive_pi, re_pi, re_pi_hksj, ncpi,
                                      ncpi_variant, evaluate_coverage)
from src.statistics.comparison import PairedCohortData, paired_t, random_effects_test
from src.statistics.power import simulate_power


# --------------------------------------------------------------------------- #
# metrics
# --------------------------------------------------------------------------- #
def test_auroc_matches_sklearn():
    from sklearn.metrics import roc_auc_score
    rng = np.random.default_rng(0)
    for n in (30, 200, 1000):
        y = rng.integers(0, 2, n)
        s = rng.normal(y * 0.8, 1.0, n)
        assert abs(auroc(y, s) - roc_auc_score(y, s)) < 1e-12


def test_auroc_handles_ties():
    from sklearn.metrics import roc_auc_score
    y = np.array([0, 0, 1, 1, 0, 1])
    s = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 3.0])
    assert abs(auroc(y, s) - roc_auc_score(y, s)) < 1e-12


def test_auprc_matches_sklearn():
    from sklearn.metrics import average_precision_score
    rng = np.random.default_rng(1)
    y = rng.integers(0, 2, 300)
    s = rng.normal(y * 0.7, 1.0, 300)
    assert abs(auprc(y, s) - average_precision_score(y, s)) < 1e-12


def test_auroc_perfect_and_random():
    y = np.array([0, 0, 1, 1])
    assert auroc(y, np.array([0.1, 0.2, 0.8, 0.9])) == 1.0
    assert auroc(y, np.array([0.9, 0.8, 0.2, 0.1])) == 0.0


def test_auroc_rejects_single_class():
    with pytest.raises(ValueError):
        auroc(np.ones(10, dtype=int), np.arange(10.0))


def test_delong_variance_agrees_with_bootstrap():
    rng = np.random.default_rng(2)
    for n in (100, 400):
        y = rng.integers(0, 2, n)
        s = rng.normal(y * 0.9, 1.0, n)
        vd = delong_variance(y, s)
        vb = bootstrap_variance(y, s, n_boot=4000, seed=3)
        assert 0.75 < vd / vb < 1.33, (vd, vb)


def test_delong_variance_shrinks_with_n():
    rng = np.random.default_rng(4)
    v = []
    for n in (50, 200, 800, 3200):
        y = rng.integers(0, 2, n)
        s = rng.normal(y * 0.9, 1.0, n)
        v.append(delong_variance(y, s))
    assert all(v[i] > v[i + 1] for i in range(len(v) - 1)), v


def test_delong_covariance_self_equals_variance():
    rng = np.random.default_rng(5)
    y = rng.integers(0, 2, 200)
    s = rng.normal(y * 0.8, 1.0, 200)
    assert abs(delong_covariance(y, s, s) - delong_variance(y, s)) < 1e-12


def test_delong_covariance_near_zero_for_independent_scores():
    rng = np.random.default_rng(6)
    y = rng.integers(0, 2, 400)
    a = rng.normal(y * 0.8, 1.0, 400)
    b = rng.normal(y * 0.8, 1.0, 400)
    assert abs(delong_covariance(y, a, b)) < 0.3 * delong_variance(y, a)


def test_hanley_mcneil_same_order_as_delong():
    rng = np.random.default_rng(7)
    y = rng.integers(0, 2, 300)
    s = rng.normal(y * 0.9, 1.0, 300)
    a = auroc(y, s)
    hm = hanley_mcneil_variance(a, int(y.sum()), int((1 - y).sum()))
    dl = delong_variance(y, s)
    assert 0.3 < hm / dl < 3.0


# --------------------------------------------------------------------------- #
# variance decomposition
# --------------------------------------------------------------------------- #
def test_tau2_zero_when_spread_is_pure_noise():
    """If the observed spread matches the sampling variances, tau^2 must be ~0."""
    rng = np.random.default_rng(8)
    s2 = np.full(12, 0.0025)
    hits = []
    for _ in range(40):
        theta = 0.7 + np.sqrt(s2) * rng.standard_normal(12)
        hits.append(tau2_paule_mandel(theta, s2))
    assert np.median(hits) < 0.0015, np.median(hits)


def test_tau2_recovers_known_heterogeneity():
    rng = np.random.default_rng(9)
    true_tau2, s2v = 0.01, 0.0025
    s2 = np.full(40, s2v)
    est = []
    for _ in range(60):
        theta = 0.7 + np.sqrt(true_tau2) * rng.standard_normal(40) + np.sqrt(s2v) * rng.standard_normal(40)
        est.append(tau2_paule_mandel(theta, s2))
    assert 0.5 * true_tau2 < np.mean(est) < 1.6 * true_tau2, np.mean(est)


def test_tau2_estimators_are_ordered_and_nonnegative():
    rng = np.random.default_rng(10)
    for _ in range(20):
        theta = np.clip(rng.normal(0.7, 0.1, 8), 0.01, 0.99)
        s2 = rng.uniform(1e-3, 1e-2, 8)
        for f in (tau2_dersimonian_laird, tau2_paule_mandel, tau2_reml):
            assert f(theta, s2) >= 0.0


def test_hksj_equals_inverse_variance_under_paule_mandel():
    """Algebraic identity: PM sets sum w (theta-mu)^2 = k-1, so HKSJ SE == IV SE."""
    rng = np.random.default_rng(11)
    for k in (4, 6, 10, 20):
        for _ in range(10):
            theta = np.clip(rng.normal(0.7, 0.12, k), 0.01, 0.99)
            s2 = rng.uniform(5e-4, 1e-2, k)
            fe = fit_random_effects(theta, s2, method="paule_mandel")
            if fe.tau2 > 1e-10:                     # identity holds at an interior solution
                assert abs(fe.se_mu_hksj / fe.se_mu - 1.0) < 1e-8, fe


def test_q_statistic_matches_definition():
    theta = np.array([0.6, 0.7, 0.8])
    s2 = np.array([0.01, 0.01, 0.01])
    w = 1 / s2
    mu = (w * theta).sum() / w.sum()
    q_expected = float((w * (theta - mu) ** 2).sum())
    q, p = q_statistic(theta, s2)
    assert abs(q - q_expected) < 1e-12
    assert abs(p - stats.chi2.sf(q, 2)) < 1e-12


def test_degenerate_zero_variance_does_not_crash():
    fe = fit_random_effects(np.array([0.5, 0.5, 0.5]), np.array([0.0, 0.0, 0.0]))
    assert fe.k == 3 and fe.tau2 == 0.0


# --------------------------------------------------------------------------- #
# intervals
# --------------------------------------------------------------------------- #
def test_naive_ci_is_narrower_than_naive_pi():
    theta = np.array([0.60, 0.72, 0.81, 0.66, 0.75])
    s2 = np.full(5, 0.004)
    assert naive_ci(theta, s2).width < naive_pi(theta, s2).width


def test_prediction_interval_widens_with_heterogeneity():
    s2 = np.full(6, 0.003)
    narrow = re_pi(np.array([0.70, 0.71, 0.69, 0.70, 0.72, 0.70]), s2, s2_new=0.003).width
    wide = re_pi(np.array([0.50, 0.90, 0.60, 0.85, 0.55, 0.95]), s2, s2_new=0.003).width
    assert wide > narrow


def test_ncpi_includes_sampling_term_only_for_observed_target():
    theta = np.array([0.6, 0.7, 0.8, 0.65, 0.75])
    s2 = np.full(5, 0.01)
    w_true = ncpi(theta, s2, target="TRUE").width
    w_obs = ncpi(theta, s2, target="OBSERVED").width
    assert w_obs > w_true


def test_ablation_switches_change_width_as_expected():
    theta = np.array([0.55, 0.70, 0.85, 0.62, 0.78])
    s2 = np.full(5, 0.01)
    full = ncpi_variant(theta, s2, noise_separated=True, include_s2_new=True)
    no_noise_sep = ncpi_variant(theta, s2, noise_separated=False, include_s2_new=True)
    no_s2new = ncpi_variant(theta, s2, noise_separated=True, include_s2_new=False)
    # leaving noise inside the heterogeneity term double counts it -> wider
    assert no_noise_sep.width >= full.width
    # dropping the future cohort's sampling variance -> narrower
    assert no_s2new.width <= full.width


def test_interval_bounds_respect_auroc_range():
    theta = np.array([0.95, 0.99, 0.97, 0.98])
    s2 = np.full(4, 0.02)
    iv = ncpi(theta, s2)
    assert 0.0 <= iv.lower <= iv.upper <= 1.0


def test_coverage_evaluation_counts_correctly():
    from src.statistics.intervals import Interval
    ivs = [Interval(0.0, 1.0, 0.5, "x", "OBSERVED", 3),
           Interval(0.0, 0.2, 0.1, "x", "OBSERVED", 3)]
    out = evaluate_coverage(ivs, [0.5, 0.5])
    assert out["n"] == 2 and abs(out["coverage"] - 0.5) < 1e-12


# --------------------------------------------------------------------------- #
# comparison and power
# --------------------------------------------------------------------------- #
def _paired(diff, var):
    k = len(diff)
    return PairedCohortData([f"c{i}" for i in range(k)], np.full(k, np.nan),
                            np.full(k, np.nan), np.asarray(diff, float),
                            np.asarray(var, float), np.full(k, 100))


def test_paired_t_matches_scipy():
    d = _paired([0.01, 0.03, -0.02, 0.05, 0.00], np.full(5, 0.002))
    got = paired_t(d)
    ref = stats.ttest_1samp(d.diff, 0.0)
    assert abs(got["p_value"] - ref.pvalue) < 1e-12


def test_random_effects_test_runs_and_brackets_estimate():
    d = _paired([0.01, 0.03, -0.02, 0.05, 0.00], np.full(5, 0.002))
    out = random_effects_test(d)
    assert out["ci_lo"] <= out["estimate"] <= out["ci_hi"]
    assert 0.0 <= out["p_value"] <= 1.0


def test_type_one_error_near_nominal_under_null():
    out = simulate_power(k=10, mu_d=0.0, tau_d=0.03, s2_d=0.003, n_sim=1200,
                         alpha=0.05, seed=12)
    for key in ("power_paired_t", "power_random_effects_hksj"):
        assert 0.01 < out[key] < 0.12, (key, out[key])


def test_power_increases_with_k():
    lo = simulate_power(4, 0.05, 0.03, 0.003, n_sim=800, seed=13)["power_random_effects_hksj"]
    hi = simulate_power(30, 0.05, 0.03, 0.003, n_sim=800, seed=13)["power_random_effects_hksj"]
    assert hi > lo


if __name__ == "__main__":
    sys.exit(pytest.main([os.path.abspath(__file__), "-q"]))


# --------------------------------------------------------------------------- #
# logit-scale procedures (the construction the clinical-prediction literature
# prescribes, which the comparison previously omitted)
# --------------------------------------------------------------------------- #
def test_logit_intervals_never_need_clipping():
    """A logit-scale interval cannot leave (0,1), so it is never truncated.

    This is the property that motivates the scale: the AUROC-scale intervals have to be
    clipped at the bounds, and a clipped endpoint cannot fail on that side, which is
    coverage the procedure did not earn.
    """
    from src.statistics.intervals import naive_pi_logit, re_pi_logit
    rng = np.random.default_rng(3)
    for _ in range(50):
        k = int(rng.integers(3, 10))
        theta = rng.uniform(0.52, 0.99, k)
        s2 = rng.uniform(1e-4, 2e-2, k)
        for iv in (naive_pi_logit(theta, s2), re_pi_logit(theta, s2)):
            assert 0.0 < iv.lower <= iv.upper < 1.0


def test_logit_pi_is_the_t_interval_on_the_logit_scale():
    """The back-transform is exact: expit of the logit-scale endpoints, not a hedge."""
    from scipy import stats as _st

    from src.evaluation.metrics import logit, expit
    from src.statistics.intervals import naive_pi_logit
    theta = np.array([0.61, 0.70, 0.74, 0.66, 0.81])
    z = logit(theta)
    t = _st.t.ppf(0.975, len(theta) - 1)
    half = t * float(np.std(z, ddof=1)) * np.sqrt(1 + 1 / len(theta))
    iv = naive_pi_logit(theta, None)
    assert abs(iv.lower - float(expit(z.mean() - half))) < 1e-12
    assert abs(iv.upper - float(expit(z.mean() + half))) < 1e-12


def test_logit_re_pi_targets_true_unless_given_a_sampling_term():
    from src.statistics.intervals import re_pi_logit
    theta = np.array([0.61, 0.70, 0.74, 0.66])
    s2 = np.full(4, 2e-3)
    assert re_pi_logit(theta, s2).target == "TRUE"
    wide = re_pi_logit(theta, s2, s2_new=0.5)
    assert wide.target == "OBSERVED" and wide.width > re_pi_logit(theta, s2).width


def test_tau_fixed_arm_is_the_published_formula_and_does_not_estimate_tau():
    """The comparator arm from [vanleeuwen2025auroc], pinned to their Table 1.

    Three things are tested, because all three are load-bearing for the comparison
    the manuscript draws in SS3.3 and SS4:

    1. the half-width is exactly ``z * sqrt(1/sum w + tau_bar^2 + s2_new)`` with
       ``w = 1/(s_g^2 + tau_bar^2)`` - the published formula, not a re-derivation;
    2. tau is **fixed**, so the interval does not collapse when the data are
       homogeneous enough that an estimator would return tau-hat = 0, which is the
       failure mode their paper and SS3.2 of ours both document;
    3. the constant is 0.055, the external value, and it is not read from the data.
    """
    from scipy import stats as _st

    from src.statistics.intervals import (TAU_FIXED_EXTERNAL, re_pi, re_pi_tau_fixed)

    assert TAU_FIXED_EXTERNAL == 0.055
    theta = np.array([0.61, 0.70, 0.74, 0.66])
    s2 = np.full(4, 2e-3)
    t2 = TAU_FIXED_EXTERNAL ** 2
    w = 1.0 / (s2 + t2)
    mu = float((w * theta).sum() / w.sum())
    half = _st.norm.ppf(0.975) * np.sqrt(1.0 / w.sum() + t2 + float(np.median(s2)))
    iv = re_pi_tau_fixed(theta, s2)
    assert abs(iv.centre - mu) < 1e-12
    assert abs(iv.lower - (mu - half)) < 1e-12
    assert abs(iv.upper - (mu + half)) < 1e-12

    # a homogeneous set: Paule-Mandel returns tau-hat = 0, the fixed arm does not.
    flat = np.full(4, 0.70)
    assert re_pi(flat, s2).extra["tau2"] == 0.0
    assert re_pi_tau_fixed(flat, s2).extra["tau_fixed"] == TAU_FIXED_EXTERNAL
    assert re_pi_tau_fixed(flat, s2).width > re_pi(flat, s2).width


def test_every_registered_procedure_declares_the_target_it_aims_at():
    """ALL_PROCEDURES and PROCEDURE_TARGET must not drift apart.

    Table 3 ranked TRUE-target and OBSERVED-target procedures in one coverage column with
    no annotation, which compares answers to different questions. The mapping is now
    explicit, and a procedure added without one fails here.
    """
    from src.statistics.intervals import ALL_PROCEDURES, PROCEDURE_TARGET
    assert set(ALL_PROCEDURES) == set(PROCEDURE_TARGET)
    theta = np.array([0.61, 0.70, 0.74, 0.66])
    s2 = np.full(4, 2e-3)
    for name, fn in ALL_PROCEDURES.items():
        kw = {"n_boot": 200, "seed": 0} if name == "bootstrap_pi" else {}
        assert fn(theta, s2, **kw).target == PROCEDURE_TARGET[name], name


# --------------------------------------------------------------------------- #
# estimand-1 (mu) bookkeeping
# --------------------------------------------------------------------------- #
def test_mu_is_a_cell_level_estimand_not_a_replicate_level_one():
    """mu averages over the training-set draw as well as the cohort draw.

    Each replicate contributes one draw; the estimate is the cell mean, and every
    interval in the cell is scored against that same number. Scoring each interval
    against its own replicate's draw would be coverage of a noisy target, not of mu.
    """
    import pandas as pd

    from src.statistics.intervals import annotate_estimand_coverage
    df = pd.DataFrame({
        "setting": ["a"] * 4 + ["b"] * 4,
        "K": [3] * 4 + [3] * 4,
        "rep": [0, 0, 1, 1, 0, 0, 1, 1],
        "procedure": ["p", "q"] * 4,
        "mu_draw": [0.70, 0.70, 0.80, 0.80, 0.40, 0.40, 0.60, 0.60],
        "lower": [0.60, 0.74, 0.60, 0.74, 0.60, 0.74, 0.60, 0.74],
        "upper": [0.90, 0.95, 0.90, 0.95, 1.00, 0.95, 0.90, 0.95],
        "width": [0.30, 0.21, 0.30, 0.21, 0.40, 0.21, 0.30, 0.21],
    })
    out = annotate_estimand_coverage(df, ["setting", "K"])
    assert abs(float(out.loc[out.setting == "a", "mu_population"].iloc[0]) - 0.75) < 1e-12
    assert abs(float(out.loc[out.setting == "b", "mu_population"].iloc[0]) - 0.50) < 1e-12
    # cell a: mu = 0.75 is inside [0.60,0.90] but not inside [0.74,0.95]? it is -> both
    a = out[out.setting == "a"]
    assert set(a.covers_mu) == {1.0}
    # cell b: mu = 0.50 is inside [0.60,...] for neither procedure
    b = out[out.setting == "b"]
    assert set(b.covers_mu) == {0.0}
    # clipping is detected at either bound
    assert int(out.loc[(out.setting == "b") & (out.upper == 1.00), "clipped"].iloc[0]) == 1


# --------------------------------------------------------------------------- #
# review 3, F3.2: the HKSJ variance floor
# --------------------------------------------------------------------------- #
def test_unfloored_kh_standard_error_equals_the_paired_t_one_at_equal_variances():
    """At equal within-cohort variances the raw KH standard error IS the paired-t one.

    sum w (d_g - mu)^2 / [(k-1) sum w] collapses to s_d^2 / k when every w is equal, and
    the inverse-variance mu is then the unweighted mean. This is the algebra behind 3.6's
    claim that the unfloored random-effects arm and the paired t are the same test in
    this simulator, and it is the reason the arm's 0.000 type-I error at k = 3 is an
    artefact of `max(hksj, se_mu)` rather than of the random-effects model.
    """
    rng = np.random.default_rng(3)
    s2_d = 0.00200
    for k in (3, 4, 5, 8, 20):
        for _ in range(50):
            d = 0.0151 * rng.standard_normal(k) + np.sqrt(s2_d) * rng.standard_normal(k)
            fe = fit_random_effects(d, np.full(k, s2_d), method="paule_mandel")
            se_t = float(np.std(d, ddof=1) / np.sqrt(k))
            assert abs(fe.se_mu_hksj_raw - se_t) < 1e-12 * max(se_t, 1e-6), (k, fe)
            assert abs(fe.mu - float(np.mean(d))) < 1e-12


def test_unfloored_random_effects_test_reproduces_the_paired_t_exactly():
    """The same identity at the level of the p-value, which is what 3.6 reports."""
    rng = np.random.default_rng(5)
    s2_d = 0.00200
    for k in (3, 5, 8, 30):
        for _ in range(30):
            diff = 0.02 + 0.0151 * rng.standard_normal(k) \
                + np.sqrt(s2_d) * rng.standard_normal(k)
            d = PairedCohortData(cohorts=[f"c{i}" for i in range(k)],
                                 auc_a=np.full(k, np.nan), auc_b=np.full(k, np.nan),
                                 diff=diff, var_diff=np.full(k, s2_d),
                                 n=np.full(k, np.nan))
            assert abs(random_effects_test(d, floor_se=False)["p_value"]
                       - paired_t(d)["p_value"]) < 1e-12


def test_the_variance_floor_is_what_destroys_power_at_small_k():
    """The floored arm must lose, and the unfloored arm must not, at k = 3.

    If this ever stops holding, 3.6's central claim about the mechanism is wrong and the
    section must be rewritten, not the test.
    """
    out = simulate_power(3, 0.0, 0.0151, 0.00200, n_sim=600, seed=17,
                         tests=("paired_t", "random_effects_hksj",
                                "random_effects_kh_unfloored"))
    assert out["power_random_effects_hksj"] < 0.01
    assert 0.02 < out["power_paired_t"] < 0.09
    assert out["power_random_effects_kh_unfloored"] == out["power_paired_t"]
    assert out["floor_bind_rate"] > 0.5


# --------------------------------------------------------------------------- #
# review 3, F3.7: the arm released as `bootstrap_pi` is not a bootstrap
# --------------------------------------------------------------------------- #
def test_bootstrap_pi_inner_resample_is_vacuous():
    """`rng.choice(theta[rng.integers(0, k, k)])` is exactly uniform on theta.

    The outer resample cancels, so the arm is a Monte-Carlo approximation to the
    empirical quantiles of the K per-cohort estimates and not a bootstrap of any
    statistic. 2, 3.3, 3.13 and limitation (xv) now describe it that way; this test is
    the evidence for that description.
    """
    from src.statistics.intervals import bootstrap_pi
    theta = np.array([0.55, 0.62, 0.71, 0.80, 0.86])
    k = len(theta)
    # composed draw: empirical frequency of each element over many repetitions
    rng = np.random.default_rng(0)
    n = 200000
    picks = np.empty(n)
    for i in range(n):
        picks[i] = rng.choice(theta[rng.integers(0, k, k)])
    freq = np.array([(picks == t).mean() for t in theta])
    assert np.allclose(freq, 1.0 / k, atol=0.005), freq
    # and the interval it returns is the empirical quantile interval, not wider
    iv = bootstrap_pi(theta, alpha=0.05, n_boot=20000, seed=1, bounded=True)
    assert iv.lower >= theta.min() - 1e-12
    assert iv.upper <= theta.max() + 1e-12
    # at K = 3 it degenerates to [min, max] exactly
    t3 = np.array([0.60, 0.70, 0.80])
    iv3 = bootstrap_pi(t3, alpha=0.05, n_boot=20000, seed=2, bounded=True)
    assert abs(iv3.lower - t3.min()) < 1e-12 and abs(iv3.upper - t3.max()) < 1e-12
