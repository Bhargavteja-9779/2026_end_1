"""Separating between-cohort heterogeneity from within-cohort sampling noise.

Measurement model for the leave-one-cohort-out (LOCO) performance of a fixed pipeline:

    theta_hat_g = theta_g + e_g ,   e_g ~ (0, s_g^2)      [within-cohort sampling error]
    theta_g     = mu + u_g      ,   u_g ~ (0, tau^2)      [between-cohort heterogeneity]

so Var(theta_hat_g) = tau^2 + s_g^2. The s_g^2 are supplied by DeLong's variance
(see evaluation.metrics), which is what makes the two components separately
identifiable from a single LOCO pass.

The practical consequence, and the reason this module exists: the spread of LOCO
performance across cohorts that applied papers quote as evidence of biological or
technical heterogeneity is an estimate of tau^2 + mean(s_g^2), not of tau^2.

Estimators implemented: DerSimonian-Laird, Paule-Mandel, and REML, plus the I^2 and
H^2 descriptors and the Hartung-Knapp-Sidik-Jonkman variance for the mean.

References (verified, see bibliography): DerSimonian & Laird (1986); Paule & Mandel
(1982); Higgins & Thompson (2002); Hartung & Knapp (2001); Sidik & Jonkman (2002);
Higgins, Thompson & Spiegelhalter (2009); Veroniki et al. (2016).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy import optimize, stats

#: Floor applied to within-cohort variances so degenerate predictors stay defined.
VAR_FLOOR = 1e-12

__all__ = ["RandomEffects", "fit_random_effects", "tau2_dersimonian_laird",
           "tau2_paule_mandel", "tau2_reml", "i_squared", "q_statistic"]


@dataclass
class RandomEffects:
    """Fitted random-effects summary of per-cohort performance estimates."""
    k: int
    mu: float                     # pooled mean (inverse-variance weighted)
    se_mu: float                  # standard error of mu (random-effects)
    se_mu_hksj: float             # HKSJ standard error, ad hoc corrected: max(raw, se_mu)
    se_mu_hksj_raw: float         # the *unfloored* Knapp-Hartung standard error
    tau2: float                   # between-cohort variance component
    tau: float
    method: str
    q: float                      # Cochran's Q
    q_pvalue: float
    i2: float                     # proportion of total variance from heterogeneity
    h2: float
    mean_within_var: float        # mean of s_g^2
    total_observed_var: float     # sample variance of the theta_hat_g (naive "spread")
    #: mean_within_var / total_observed_var - the share of the *observed* sample
    #: variance attributable to sampling noise. This is NOT the statistic 3.2 defines
    #: ("noise share" there is mean_s2 / (tau2_hat + mean_s2), the field
    #: `noise_fraction_of_implied` written by `variance_components_table`). The two
    #: differ whenever tau2_hat is truncated or the PM equation is not solved exactly,
    #: and this one is not bounded by 1. Renamed from `noise_share` so the two cannot be
    #: quoted interchangeably (review 3, F3.6).
    noise_share_of_observed: float
    unweighted_mean: float
    unweighted_sd: float

    def to_dict(self) -> dict:
        return asdict(self)


# --------------------------------------------------------------------------- #
# tau^2 estimators
# --------------------------------------------------------------------------- #
def q_statistic(theta: np.ndarray, s2: np.ndarray) -> tuple[float, float]:
    """Cochran's Q under fixed-effect weights, and its chi-square p-value."""
    w = 1.0 / s2
    mu_fe = np.sum(w * theta) / np.sum(w)
    q = float(np.sum(w * (theta - mu_fe) ** 2))
    df = len(theta) - 1
    return q, float(stats.chi2.sf(q, df)) if df > 0 else float("nan")


def tau2_dersimonian_laird(theta: np.ndarray, s2: np.ndarray) -> float:
    w = 1.0 / s2
    q, _ = q_statistic(theta, s2)
    df = len(theta) - 1
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    if c <= 0 or df <= 0:
        return 0.0
    return float(max(0.0, (q - df) / c))


def tau2_paule_mandel(theta: np.ndarray, s2: np.ndarray,
                      lo: float = 0.0, hi: float = 1.0) -> float:
    """Paule-Mandel: solve sum w_i(tau^2) (theta_i - mu(tau^2))^2 = k - 1."""
    k = len(theta)
    if k < 2:
        return 0.0

    def gap(t2: float) -> float:
        w = 1.0 / (s2 + t2)
        mu = np.sum(w * theta) / np.sum(w)
        return float(np.sum(w * (theta - mu) ** 2) - (k - 1))

    if gap(lo) <= 0:
        return 0.0
    hi_ = hi
    for _ in range(60):
        if gap(hi_) < 0:
            break
        hi_ *= 2.0
        if hi_ > 1e6:
            return float(hi_)
    try:
        return float(optimize.brentq(gap, lo, hi_, xtol=1e-12, maxiter=500))
    except ValueError:
        return float(max(0.0, tau2_dersimonian_laird(theta, s2)))


def tau2_reml(theta: np.ndarray, s2: np.ndarray) -> float:
    """REML estimate of tau^2 by direct maximisation of the restricted likelihood."""
    k = len(theta)
    if k < 2:
        return 0.0

    def neg_rll(log_t2: float) -> float:
        t2 = float(np.exp(log_t2))
        w = 1.0 / (s2 + t2)
        mu = np.sum(w * theta) / np.sum(w)
        return float(0.5 * (np.sum(np.log(s2 + t2)) + np.sum(w * (theta - mu) ** 2)
                            + np.log(np.sum(w))))

    best, best_val = 0.0, neg_rll(np.log(1e-12))
    res = optimize.minimize_scalar(neg_rll, bounds=(np.log(1e-12), np.log(10.0)),
                                   method="bounded", options={"xatol": 1e-10})
    if res.success and res.fun < best_val:
        best = float(np.exp(res.x))
    return float(max(0.0, best))


def i_squared(q: float, k: int) -> tuple[float, float]:
    df = k - 1
    if df <= 0 or q <= 0:
        return 0.0, 1.0
    h2 = q / df
    return float(max(0.0, (q - df) / q)), float(max(1.0, h2))


# --------------------------------------------------------------------------- #
# full fit
# --------------------------------------------------------------------------- #
def fit_random_effects(theta, s2, method: str = "paule_mandel") -> RandomEffects:
    """Fit the two-level model to per-cohort estimates and their within-cohort variances.

    Parameters
    ----------
    theta : per-cohort performance estimates (e.g. LOCO AUROC), length k
    s2    : per-cohort sampling variances of those estimates (e.g. DeLong), length k
    """
    theta = np.asarray(theta, dtype=float)
    s2 = np.asarray(s2, dtype=float)
    ok = np.isfinite(theta) & np.isfinite(s2) & (s2 >= 0)
    theta, s2 = theta[ok], s2[ok]
    # A degenerate predictor (e.g. the constant prevalence baseline) has an exactly
    # zero DeLong variance. Such cohorts are kept, with the variance floored, so the
    # weighted model stays defined instead of silently dropping the cohort.
    s2 = np.maximum(s2, VAR_FLOOR)
    k = len(theta)
    if k < 2:
        raise ValueError(
            f"need at least two cohorts with finite estimates, got {k}")

    if method == "dersimonian_laird":
        t2 = tau2_dersimonian_laird(theta, s2)
    elif method == "paule_mandel":
        t2 = tau2_paule_mandel(theta, s2)
    elif method == "reml":
        t2 = tau2_reml(theta, s2)
    else:
        raise ValueError(f"unknown tau2 method {method!r}")

    w = 1.0 / (s2 + t2)
    mu = float(np.sum(w * theta) / np.sum(w))
    se_mu = float(np.sqrt(1.0 / np.sum(w)))
    # Hartung-Knapp-Sidik-Jonkman: rescale by the weighted residual spread.
    #
    # `hksj` is the raw Knapp-Hartung standard error. `max(hksj, se_mu)` is the *ad hoc
    # corrected* (modified) form of [rover2015hksj], which never returns a shorter
    # interval than the ordinary inverse-variance one. That floor is not cosmetic and is
    # reported as a finding in 3.6:
    #
    #   * Under Paule-Mandel with tau2_hat > 0 the PM equation sum w (theta-mu)^2 = k-1
    #     is solved exactly, so hksj^2 = 1/sum w = se_mu^2 and the floor is a tie - this
    #     is the 3.5 identity, and it is why component B is inert for the interval.
    #   * When tau2_hat truncates to 0 the PM equation is *not* solved, sum w(theta-mu)^2
    #     < k-1, so hksj < se_mu and the floor binds. It then replaces the observed
    #     residual spread with the assumed sampling variance, which at small k inflates
    #     the standard error without bound (observed ratios up to ~100x at k=3) in
    #     exactly those draws where the residual spread is small - i.e. where a test on
    #     the residual spread would reject. That, not the random-effects model, is what
    #     produces the 0.000 type-I error of 3.6.
    #
    # Both values are returned so a test can be run with and without the floor.
    hksj = float(np.sqrt(np.sum(w * (theta - mu) ** 2) / max(k - 1, 1) / np.sum(w)))
    q, qp = q_statistic(theta, s2)
    i2, h2 = i_squared(q, k)
    obs_var = float(np.var(theta, ddof=1))
    mean_s2 = float(np.mean(s2))
    return RandomEffects(
        k=k, mu=mu, se_mu=se_mu, se_mu_hksj=max(hksj, se_mu), se_mu_hksj_raw=hksj,
        tau2=float(t2), tau=float(np.sqrt(t2)), method=method,
        q=q, q_pvalue=qp, i2=i2, h2=h2,
        mean_within_var=mean_s2, total_observed_var=obs_var,
        noise_share_of_observed=float(mean_s2 / obs_var) if obs_var > 0 else float("nan"),
        unweighted_mean=float(np.mean(theta)), unweighted_sd=float(np.std(theta, ddof=1)),
    )


def variance_components_table(theta, s2, method: str = "paule_mandel") -> dict:
    """Decomposition of the observed cross-cohort spread into its two sources."""
    fe = fit_random_effects(theta, s2, method=method)
    implied_total = fe.tau2 + fe.mean_within_var
    theta_arr = np.asarray(theta, dtype=float)
    theta_arr = theta_arr[np.isfinite(theta_arr)]
    return {
        "k": fe.k,
        # the plain average of the fold estimates: precisely the number that multi-cohort
        # papers report as "the" LOCO performance, kept alongside the random-effects mean
        # so the two can be compared rather than conflated
        "unweighted_mean": float(theta_arr.mean()) if theta_arr.size else float("nan"),
        "observed_variance": fe.total_observed_var,
        "observed_sd": float(np.sqrt(fe.total_observed_var)),
        "tau2": fe.tau2,
        "tau": fe.tau,
        "mean_within_variance": fe.mean_within_var,
        "mean_within_sd": float(np.sqrt(fe.mean_within_var)),
        "implied_total_variance": implied_total,
        "noise_fraction_of_implied": float(fe.mean_within_var / implied_total) if implied_total > 0 else float("nan"),
        "i2": fe.i2,
        "q": fe.q,
        "q_pvalue": fe.q_pvalue,
        "method": method,
    }
