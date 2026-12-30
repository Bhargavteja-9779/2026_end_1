"""Interval procedures for next-cohort performance.

Two distinct prediction targets are kept separate throughout, because conflating them
is one of the errors this study documents:

  * **Target TRUE**  - the *true* performance theta_new of the pipeline on a new
    cohort. Only observable in simulation. Its uncertainty is tau^2 plus the
    uncertainty in the pooled mean.
  * **Target OBSERVED** - the *measured* performance theta_hat_new that a new cohort
    of finite size would report. Its uncertainty additionally includes that cohort's
    own sampling variance s_new^2. This is what a reader of a future validation paper
    actually sees.

A procedure calibrated for one target is systematically miscalibrated for the other:
tau^2-based intervals are too narrow for OBSERVED, and the naive SD-based interval is
too wide for TRUE because the observed SD already contains sampling noise.

Procedures
----------
``naive_ci``        mean +/- t_{k-1} * SD/sqrt(k)            (confidence interval for the mean)
``naive_pi``        mean +/- t_{k-1} * SD * sqrt(1 + 1/k)    (textbook t prediction interval)
``re_pi``           mu +/- t_{k-2} * sqrt(tau^2 + se_mu^2)   (Higgins-Thompson-Spiegelhalter)
``re_pi_hksj``      as re_pi but with the HKSJ standard error
``re_pi_tau_fixed`` mu +/- z * sqrt(se_mu^2 + tau_bar^2 + s_new^2) with tau NOT estimated
                    but fixed at the external constant 0.055 - the procedure
                    [vanleeuwen2025auroc] found best-behaved among five, in their
                    Table 1 (row "RE, tau = tau_bar", OBSERVED column)
``bootstrap_pi``    nonparametric bootstrap over cohorts
``naive_pi_logit``  the t prediction interval computed on the logit scale and
                    back-transformed (the construction the clinical-prediction
                    literature prescribes)
``re_pi_logit``     random-effects prediction interval on the logit scale, with the
                    within-cohort variances carried over by the delta method
``ncpi``            proposed: noise-separated tau^2 (Paule-Mandel), HKSJ standard
                    error, optional deployment (train-size) correction, and an
                    explicit sampling-variance term when the target is OBSERVED.

Why a logit scale at all
------------------------
[riley2016external] constructs the prediction interval for a c-statistic on the logit
scale and [snell2018scale] shows it is the scale on which the between-study c-statistic
is closest to normal. The AUROC-scale intervals above have to be clipped at 0 and 1; a
logit-scale interval cannot leave [0,1] by construction. Both logit procedures are
evaluated on the same designs as the others so that the prescription is tested rather
than assumed.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy import stats

from .decomposition import fit_random_effects
from ..evaluation.metrics import logit, expit, delong_variance_logit

__all__ = ["Interval", "naive_ci", "naive_pi", "re_pi", "re_pi_hksj",
           "re_pi_tau_fixed", "bootstrap_pi", "naive_pi_logit", "re_pi_logit", "ncpi",
           "TAU_FIXED_EXTERNAL", "ALL_PROCEDURES", "evaluate_coverage"]

#: Between-study SD of the AUC, fixed rather than estimated.
#:
#: 0.055 is the mean of the log-normal distribution of tau that [vanleeuwen2025auroc]
#: estimated across 469 cardiovascular clinical prediction models with 1603 external
#: validations, and is the value they plug into their best-behaved frequentist procedure
#: ("RE, tau = tau_bar"). It is imported here as an **external constant**: it is never
#: fitted to, tuned on, or checked against the corpora in this study, which is the whole
#: point of testing it - the question is whether a heterogeneity borrowed from clinical
#: prediction models transfers to multi-cohort omics. Changing it to improve a coverage
#: number would make the arm meaningless.
TAU_FIXED_EXTERNAL = 0.055


@dataclass
class Interval:
    lower: float
    upper: float
    centre: float
    procedure: str
    target: str
    k: int
    width: float = 0.0
    extra: dict = None

    def __post_init__(self):
        self.width = float(self.upper - self.lower)
        if self.extra is None:
            self.extra = {}

    def covers(self, value: float) -> bool:
        return bool(self.lower <= value <= self.upper)

    def to_dict(self) -> dict:
        d = asdict(self)
        d.pop("extra")
        return d


def _clip(lo: float, hi: float, bounded: bool) -> tuple[float, float]:
    """AUROC lives in [0,1]; clipping is reported but does not change coverage logic."""
    if bounded:
        return float(max(0.0, lo)), float(min(1.0, hi))
    return float(lo), float(hi)


# --------------------------------------------------------------------------- #
# current practice
# --------------------------------------------------------------------------- #
def naive_ci(theta, s2=None, alpha: float = 0.05, bounded: bool = True, **kw) -> Interval:
    theta = np.asarray(theta, dtype=float)
    k = len(theta)
    m, sd = float(np.mean(theta)), float(np.std(theta, ddof=1))
    t = stats.t.ppf(1 - alpha / 2, k - 1)
    lo, hi = _clip(m - t * sd / np.sqrt(k), m + t * sd / np.sqrt(k), bounded)
    return Interval(lo, hi, m, "naive_ci", "OBSERVED", k)


def naive_pi(theta, s2=None, alpha: float = 0.05, bounded: bool = True, **kw) -> Interval:
    theta = np.asarray(theta, dtype=float)
    k = len(theta)
    m, sd = float(np.mean(theta)), float(np.std(theta, ddof=1))
    t = stats.t.ppf(1 - alpha / 2, k - 1)
    half = t * sd * np.sqrt(1 + 1 / k)
    lo, hi = _clip(m - half, m + half, bounded)
    return Interval(lo, hi, m, "naive_pi", "OBSERVED", k)


# --------------------------------------------------------------------------- #
# random-effects prediction intervals
# --------------------------------------------------------------------------- #
def re_pi(theta, s2, alpha: float = 0.05, method: str = "paule_mandel",
          bounded: bool = True, s2_new: float = 0.0, **kw) -> Interval:
    fe = fit_random_effects(theta, s2, method=method)
    df = max(fe.k - 2, 1)
    t = stats.t.ppf(1 - alpha / 2, df)
    half = t * np.sqrt(fe.tau2 + fe.se_mu ** 2 + max(s2_new, 0.0))
    lo, hi = _clip(fe.mu - half, fe.mu + half, bounded)
    return Interval(lo, hi, fe.mu, "re_pi", "OBSERVED" if s2_new > 0 else "TRUE", fe.k,
                    extra={"tau2": fe.tau2, "i2": fe.i2})


def re_pi_hksj(theta, s2, alpha: float = 0.05, method: str = "paule_mandel",
               bounded: bool = True, s2_new: float = 0.0, **kw) -> Interval:
    fe = fit_random_effects(theta, s2, method=method)
    df = max(fe.k - 2, 1)
    t = stats.t.ppf(1 - alpha / 2, df)
    half = t * np.sqrt(fe.tau2 + fe.se_mu_hksj ** 2 + max(s2_new, 0.0))
    lo, hi = _clip(fe.mu - half, fe.mu + half, bounded)
    return Interval(lo, hi, fe.mu, "re_pi_hksj", "OBSERVED" if s2_new > 0 else "TRUE", fe.k,
                    extra={"tau2": fe.tau2, "se_hksj": fe.se_mu_hksj})


def re_pi_tau_fixed(theta, s2, alpha: float = 0.05, tau_fixed: float = TAU_FIXED_EXTERNAL,
                    bounded: bool = True, s2_new: float | None = None, **kw) -> Interval:
    """Random-effects prediction interval with tau **fixed**, not estimated.

    This is the procedure of [vanleeuwen2025auroc], Table 1, row "RE tau = tau_bar",
    right-hand column (the interval for the *observed* AUC in the next study):

        AUC_{1:n} +/- z * sqrt( s^2_{1:n} + tau_bar^2 + s^2_{n+1} )

    with the pooled mean and its standard error formed under inverse-variance weights
    ``w_g = 1 / (s_g^2 + tau_bar^2)``, a normal (not t) quantile, and tau_bar fixed at
    :data:`TAU_FIXED_EXTERNAL`. It is their answer to the problem that tau cannot be
    estimated from a handful of studies - the same problem this study measures - and in
    their leave-one-study-out evaluation it had near-nominal coverage at every number of
    studies, unlike the tau-estimating random-effects interval.

    Two deliberate differences from their setting, both stated in the manuscript:

    * They plug in ``s_{n+1}``, the standard error reported by the held-out validation
      study, which they can read off a published paper. Prospectively that number does
      not exist, so ``s2_new`` defaults here to the median of the observed within-cohort
      variances - the same plug-in every other OBSERVED-target procedure in this module
      uses, so the arms differ in their heterogeneity term and nothing else.
    * Their models are fixed and only the meta-analysis is refitted; here the model is
      refitted for every held-out cohort, which adds estimand 3 to the problem.
    """
    theta = np.asarray(theta, dtype=float)
    s2_arr = np.asarray(s2, dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2_arr) & (s2_arr >= 0)
    theta, s2_arr = theta[ok], np.maximum(s2_arr[ok], 0.0)
    k = len(theta)
    t2 = float(tau_fixed) ** 2
    w = 1.0 / (s2_arr + t2)
    mu = float(np.sum(w * theta) / np.sum(w))
    se2 = float(1.0 / np.sum(w))
    s2n = float(np.median(s2_arr)) if s2_new is None else float(s2_new)
    z = stats.norm.ppf(1 - alpha / 2)
    half = z * np.sqrt(se2 + t2 + max(s2n, 0.0))
    lo, hi = _clip(mu - half, mu + half, bounded)
    return Interval(lo, hi, mu, "re_pi_tau_fixed", "OBSERVED", k,
                    extra={"tau_fixed": float(tau_fixed), "se2": se2, "s2_new": s2n})


def bootstrap_pi(theta, s2=None, alpha: float = 0.05, n_boot: int = 4000,
                 seed: int = 0, bounded: bool = True, **kw) -> Interval:
    """Monte-Carlo approximation to the empirical quantiles of the K cohort estimates.

    **This arm is not a bootstrap of a statistic, and review 3 (F3.2/F3.7) is right that
    the submitted description of it was wrong.** The code draws a resampled index set
    ``idx`` and then draws one element of ``theta[idx]``. Each element of ``theta[idx]``
    is marginally uniform on ``{theta_1, ..., theta_K}``, so the composed draw is
    *exactly* uniform on the K observed estimates: the outer resample cancels and the
    inner resample is provably vacuous. The procedure therefore returns a Monte-Carlo
    approximation to the ``alpha/2`` and ``1 - alpha/2`` empirical quantiles of the K
    per-cohort estimates - at K = 3 that is ``[min theta, max theta]``.

    The implementation is left unchanged, so every number computed from it is unchanged,
    because the estimator was never the problem; the description was. ``test_statistics.
    test_bootstrap_pi_inner_resample_is_vacuous`` proves the equivalence. What must NOT
    be claimed is that its anticonservatism is a property of bootstrapping over cohorts
    in general: a bootstrap-t, or a bootstrap of a predictive quantity, does not share
    it. The manuscript now describes the arm as "empirical quantiles of the K per-cohort
    estimates" and draws no general conclusion about the bootstrap. Adding a genuine
    bootstrap predictive interval as a further comparator is left open (4, limitation).

    The name ``bootstrap_pi`` is retained in the result files and figures so that
    previously released outputs remain addressable.
    """
    theta = np.asarray(theta, dtype=float)
    k = len(theta)
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, k, k)
        draws[b] = rng.choice(theta[idx])          # == rng.choice(theta); see docstring
    lo, hi = np.quantile(draws, [alpha / 2, 1 - alpha / 2])
    lo, hi = _clip(lo, hi, bounded)
    return Interval(lo, hi, float(np.mean(theta)), "bootstrap_pi", "OBSERVED", k)


# --------------------------------------------------------------------------- #
# logit-scale procedures (what the clinical-prediction literature prescribes)
# --------------------------------------------------------------------------- #
def naive_pi_logit(theta, s2=None, alpha: float = 0.05, bounded: bool = True,
                   **kw) -> Interval:
    """t prediction interval formed on the logit scale, back-transformed by expit.

    This is the AUROC-scale ``naive_pi`` with one change: the per-cohort estimates are
    mapped to the logit scale first, the interval is formed there, and the endpoints are
    mapped back. It therefore needs no clipping - the back-transform cannot leave (0,1) -
    and it is the construction [riley2016external] prescribes for a c-statistic.

    ``bounded`` is accepted for a uniform call signature and has no effect: the
    endpoints are inside (0,1) by construction.
    """
    theta = np.asarray(theta, dtype=float)
    k = len(theta)
    z = logit(theta)
    m, sd = float(np.mean(z)), float(np.std(z, ddof=1))
    t = stats.t.ppf(1 - alpha / 2, k - 1)
    half = t * sd * np.sqrt(1 + 1 / k)
    lo, hi = float(expit(m - half)), float(expit(m + half))
    return Interval(lo, hi, float(expit(m)), "naive_pi_logit", "OBSERVED", k,
                    extra={"scale": "logit", "logit_mean": m, "logit_sd": sd})


def re_pi_logit(theta, s2, alpha: float = 0.05, method: str = "paule_mandel",
                bounded: bool = True, s2_new: float = 0.0, **kw) -> Interval:
    """Random-effects prediction interval on the logit scale, back-transformed.

    The within-cohort variances are carried onto the logit scale by the delta method
    (``delong_variance_logit``), the Higgins-Thompson-Spiegelhalter interval is formed
    there, and the endpoints are mapped back with ``expit``. Like ``re_pi`` it targets
    TRUE unless a new cohort's sampling variance is supplied.
    """
    theta = np.asarray(theta, dtype=float)
    s2_arr = np.asarray(s2, dtype=float)
    z = logit(theta)
    v = np.array([delong_variance_logit(a, v_) for a, v_ in zip(theta, s2_arr)],
                 dtype=float)
    fe = fit_random_effects(z, v, method=method)
    df = max(fe.k - 2, 1)
    t = stats.t.ppf(1 - alpha / 2, df)
    half = t * np.sqrt(fe.tau2 + fe.se_mu ** 2 + max(s2_new, 0.0))
    lo, hi = float(expit(fe.mu - half)), float(expit(fe.mu + half))
    return Interval(lo, hi, float(expit(fe.mu)), "re_pi_logit",
                    "OBSERVED" if s2_new > 0 else "TRUE", fe.k,
                    extra={"scale": "logit", "tau2_logit": fe.tau2, "i2": fe.i2})


# --------------------------------------------------------------------------- #
# proposed procedure
# --------------------------------------------------------------------------- #
def ncpi(theta, s2, alpha: float = 0.05, s2_new: float | None = None,
         deployment_delta: float = 0.0, method: str = "paule_mandel",
         bounded: bool = True, target: str = "OBSERVED", **kw) -> Interval:
    """Next-Cohort Prediction Interval (proposed).

    Components, each of which is ablated in the manuscript:

    1. **Noise separation.** tau^2 is estimated with the within-cohort variances
       supplied (Paule-Mandel by default), so the heterogeneity term excludes
       sampling noise instead of absorbing it.
    2. **Small-k mean uncertainty.** The HKSJ standard error replaces the
       inverse-variance standard error, which is known to be anticonservative when
       the number of cohorts is small.
    3. **Sampling term for the realised target.** When predicting what a new cohort
       of finite size will *report*, the new cohort's own sampling variance is added;
       by default it is estimated as the median of the observed within-cohort
       variances, which is the information available before the new cohort is seen.
    4. **Deployment correction.** LOCO fits use k-1 cohorts while a deployed model is
       fitted on all k, so the centre is shifted by ``deployment_delta``, estimated
       from the cohort learning curve.
    5. **t reference distribution** with k-2 degrees of freedom.
    """
    theta = np.asarray(theta, dtype=float)
    s2_arr = np.asarray(s2, dtype=float)
    fe = fit_random_effects(theta, s2_arr, method=method)
    if target == "OBSERVED":
        s2n = float(np.median(s2_arr)) if s2_new is None else float(s2_new)
    else:
        s2n = 0.0
    df = max(fe.k - 2, 1)
    t = stats.t.ppf(1 - alpha / 2, df)
    centre = fe.mu + float(deployment_delta)
    half = t * np.sqrt(max(fe.tau2, 0.0) + fe.se_mu_hksj ** 2 + max(s2n, 0.0))
    lo, hi = _clip(centre - half, centre + half, bounded)
    return Interval(lo, hi, centre, "ncpi", target, fe.k,
                    extra={"tau2": fe.tau2, "se_hksj": fe.se_mu_hksj,
                           "s2_new": s2n, "delta": float(deployment_delta)})


ALL_PROCEDURES = {
    "naive_ci": naive_ci,
    "naive_pi": naive_pi,
    "re_pi": re_pi,
    "re_pi_hksj": re_pi_hksj,
    "bootstrap_pi": bootstrap_pi,
    "naive_pi_logit": naive_pi_logit,
    "re_pi_logit": re_pi_logit,
    "ncpi": ncpi,
    # Appended last on purpose: every experiment iterates this mapping, and several
    # draw a bootstrap seed inside the loop, so appending leaves the existing arms'
    # numbers bit-identical instead of re-ordering anyone's random draws.
    "re_pi_tau_fixed": re_pi_tau_fixed,
}

#: Which estimand each procedure's nominal construction targets, independent of the data
#: it is given. ``OBSERVED`` procedures include a term for the new cohort's own sampling
#: variance (explicitly, or implicitly through the observed cross-cohort SD); ``TRUE``
#: procedures do not, so on a design whose target is a *measured* next-cohort AUROC they
#: are expected to under-cover. Reporting a single coverage column without this
#: distinction ranks procedures that answer different questions, which is the error this
#: paper is about.
PROCEDURE_TARGET = {
    "naive_ci": "OBSERVED",
    "naive_pi": "OBSERVED",
    "re_pi": "TRUE",
    "re_pi_hksj": "TRUE",
    "bootstrap_pi": "OBSERVED",
    "naive_pi_logit": "OBSERVED",
    "re_pi_logit": "TRUE",
    "ncpi": "OBSERVED",
    "re_pi_tau_fixed": "OBSERVED",
}


# --------------------------------------------------------------------------- #
# coverage evaluation
# --------------------------------------------------------------------------- #
def evaluate_coverage(intervals: list[Interval], targets: list[float]) -> dict:
    """Empirical coverage and mean width for a set of intervals and their targets."""
    cov = [iv.covers(t) for iv, t in zip(intervals, targets) if np.isfinite(t)]
    wid = [iv.width for iv, t in zip(intervals, targets) if np.isfinite(t)]
    n = len(cov)
    c = float(np.mean(cov)) if n else float("nan")
    # Wilson interval for the coverage proportion
    if n:
        z = 1.959963985
        d = 1 + z ** 2 / n
        cen = (c + z ** 2 / (2 * n)) / d
        half = z * np.sqrt(c * (1 - c) / n + z ** 2 / (4 * n ** 2)) / d
        lo, hi = max(0.0, cen - half), min(1.0, cen + half)
    else:
        lo = hi = float("nan")
    return {"n": n, "coverage": c, "coverage_lo": float(lo), "coverage_hi": float(hi),
            "mean_width": float(np.mean(wid)) if n else float("nan"),
            "median_width": float(np.median(wid)) if n else float("nan")}


def cluster_coverage(covered, clusters, alpha: float = 0.05,
                     n_boot: int = 10000, seed: int = 0) -> dict:
    """Coverage with a cluster bootstrap confidence interval.

    A Wilson interval assumes the coverage indicators are independent Bernoulli draws.
    In the nested cohort hold-out design they are not: the same held-out cohort is
    evaluated once per (model family, seed), and whether an interval contains that
    cohort's AUROC is driven far more by the cohort than by which family produced the
    score. Treating those repeats as independent would overstate precision by roughly
    the number of repeats per cohort.

    The resampling unit is therefore the **cluster** (the held-out cohort): clusters are
    drawn with replacement, every evaluation belonging to a drawn cluster is taken with
    it, and the percentile interval of the pooled coverage is returned. ``n_clusters``
    is reported alongside ``n`` so a reader can see how much independent information
    there actually is.

    **The cohort is not the only defensible unit, and it is the more generous one**
    (review 3, F3.8). In the nested design the interval for cohort *j* is built from a
    LOCO pass over all the cohorts of its task except *j*, so two cohorts of the same
    task share *K*-2 of their inner estimates as well as the disease, the assay and the
    heterogeneity. Resampling cohorts independently therefore still overstates precision;
    the upper bound on independent information is the number of **tasks**. E3 reports a
    second interval with the task as the cluster, via this same function, and the
    manuscript gives both. With only four qualifying tasks, a 4-cluster percentile
    bootstrap is coarse and is reported as descriptive, not as a calibrated interval.
    """
    covered = np.asarray(covered, dtype=float)
    clusters = np.asarray(clusters)
    n = covered.size
    if n == 0:
        return {"n": 0, "n_clusters": 0, "coverage": float("nan"),
                "coverage_lo": float("nan"), "coverage_hi": float("nan")}

    uniq = np.unique(clusters)
    idx = {c: np.flatnonzero(clusters == c) for c in uniq}
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        pick = rng.choice(len(uniq), len(uniq), replace=True)
        rows = np.concatenate([idx[uniq[i]] for i in pick])
        draws[b] = covered[rows].mean()
    lo, hi = np.quantile(draws, [alpha / 2, 1 - alpha / 2])
    return {"n": int(n), "n_clusters": int(len(uniq)),
            "coverage": float(covered.mean()),
            "coverage_lo": float(lo), "coverage_hi": float(hi)}


def annotate_estimand_coverage(df, group_cols, mu_col: str = "mu_draw",
                               lower: str = "lower", upper: str = "upper",
                               width: str = "width", wide_at: float = 0.5,
                               tol: float = 1e-9):
    """Add mu-coverage and degeneracy columns to a simulation result frame.

    ``mu`` - the mean performance over the population of cohorts, which is what a
    confidence interval for the mean targets - is a property of a (setting, K) cell, not
    of a replicate: the K fold estimates an interval is built from come from K different
    training sets of the same size, so the estimand averages over that draw too. Each
    replicate contributes one draw of it in ``mu_col``; the cell mean is the estimate.

    Also records the two degeneracy diagnostics a reader needs in order to know whether a
    reported coverage was earned: whether the interval was truncated at a bound of the
    AUROC scale (an interval ending at 0 or 1 cannot fail on that side) and whether its
    width exceeds ``wide_at``.

    Returns the frame with ``mu_population``, ``covers_mu``, ``clipped`` and ``wide``.
    """
    import pandas as pd  # local: keeps the statistics package importable without pandas

    d = df.copy()
    cell = d.drop_duplicates(list(group_cols) + ["rep"]) if "rep" in d.columns else d
    mu = cell.groupby(list(group_cols))[mu_col].mean().rename("mu_population")
    d = d.merge(mu, left_on=list(group_cols), right_index=True, how="left")
    ok = d["mu_population"].notna()
    d["covers_mu"] = np.where(
        ok, ((d[lower] <= d["mu_population"]) & (d["mu_population"] <= d[upper]))
        .astype(float), np.nan)
    d["clipped"] = ((d[lower] <= tol) | (d[upper] >= 1.0 - tol)).astype(int)
    d["wide"] = (d[width] > wide_at).astype(int)
    return d


def ncpi_variant(theta, s2, alpha: float = 0.05, noise_separated: bool = True,
                 hksj: bool = True, include_s2_new: bool = True,
                 deployment_delta: float = 0.0, method: str = "paule_mandel",
                 bounded: bool = True, s2_new: float | None = None) -> Interval:
    """Ablatable form of the proposed interval.

    Each switch removes exactly one component, so the contribution of each can be
    measured independently (Phase 14 ablation):

    * ``noise_separated=False`` - use the raw cross-cohort variance as the
      heterogeneity term, i.e. do not subtract sampling noise (this is what the
      naive summary does).
    * ``hksj=False``            - use the inverse-variance standard error for the mean.
    * ``include_s2_new=False``  - drop the new cohort's sampling-variance term.
    * ``deployment_delta=0``    - no train-size correction.
    """
    theta = np.asarray(theta, dtype=float)
    s2_arr = np.asarray(s2, dtype=float)
    fe = fit_random_effects(theta, s2_arr, method=method)
    k = fe.k

    if noise_separated:
        het = max(fe.tau2, 0.0)
    else:
        het = float(np.var(theta, ddof=1))          # noise left inside the heterogeneity term

    se = fe.se_mu_hksj if hksj else fe.se_mu
    s2n = 0.0
    if include_s2_new:
        s2n = float(np.median(s2_arr)) if s2_new is None else float(s2_new)

    df = max(k - 2, 1)
    t = stats.t.ppf(1 - alpha / 2, df)
    centre = fe.mu + float(deployment_delta)
    half = t * np.sqrt(het + se ** 2 + s2n)
    lo, hi = _clip(centre - half, centre + half, bounded)
    tag = (f"ncpi[noise={int(noise_separated)},hksj={int(hksj)},"
           f"s2new={int(include_s2_new)},delta={int(abs(deployment_delta) > 0)}]")
    return Interval(lo, hi, centre, tag, "OBSERVED" if include_s2_new else "TRUE", k,
                    extra={"het": het, "se": se, "s2_new": s2n})
