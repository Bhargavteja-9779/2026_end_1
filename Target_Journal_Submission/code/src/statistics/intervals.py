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
``bootstrap_pi``    nonparametric bootstrap over cohorts
``ncpi``            proposed: noise-separated tau^2 (Paule-Mandel), HKSJ standard
                    error, optional deployment (train-size) correction, and an
                    explicit sampling-variance term when the target is OBSERVED.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy import stats

from .decomposition import fit_random_effects

__all__ = ["Interval", "naive_ci", "naive_pi", "re_pi", "re_pi_hksj",
           "bootstrap_pi", "ncpi", "ALL_PROCEDURES", "evaluate_coverage"]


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


def bootstrap_pi(theta, s2=None, alpha: float = 0.05, n_boot: int = 4000,
                 seed: int = 0, bounded: bool = True, **kw) -> Interval:
    """Resample cohorts with replacement and take percentiles of the resampled draws."""
    theta = np.asarray(theta, dtype=float)
    k = len(theta)
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, k, k)
        draws[b] = rng.choice(theta[idx])          # a new cohort drawn from the resampled set
    lo, hi = np.quantile(draws, [alpha / 2, 1 - alpha / 2])
    lo, hi = _clip(lo, hi, bounded)
    return Interval(lo, hi, float(np.mean(theta)), "bootstrap_pi", "OBSERVED", k)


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
    "ncpi": ncpi,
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
