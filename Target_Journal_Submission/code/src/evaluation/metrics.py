"""Performance metrics and their sampling variances.

The central quantity in this study is AUROC together with an estimate of its
*within-cohort sampling variance*, which is what allows between-cohort
heterogeneity to be separated from finite-sample noise.

Implements:
  * ``auroc``                  - Mann-Whitney U based AUROC.
  * ``delong_variance``        - DeLong et al. (1988) variance of a single AUROC,
                                 computed with the fast midrank algorithm of
                                 Sun & Xu (2014).
  * ``delong_covariance``      - DeLong covariance between two correlated AUROCs
                                 measured on the *same* samples (needed for paired
                                 within-cohort method comparison).
  * ``bootstrap_variance``     - nonparametric bootstrap variance, used as an
                                 independent check on the DeLong values.
  * auxiliary metrics (AUPRC, balanced accuracy, Brier, ECE) for completeness.

References (verified, see manuscript bibliography):
  DeLong ER, DeLong DM, Clarke-Pearson DL (1988) Biometrics 44:837-845.
  Sun X, Xu W (2014) IEEE Signal Processing Letters 21:1389-1393.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

__all__ = [
    "auroc", "delong_variance", "delong_covariance", "bootstrap_variance",
    "auprc", "balanced_accuracy", "brier_score", "expected_calibration_error",
    "logit", "expit", "delong_variance_logit",
]


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _check(y: np.ndarray, s: np.ndarray):
    y = np.asarray(y).ravel()
    s = np.asarray(s, dtype=float).ravel()
    if y.shape != s.shape:
        raise ValueError(f"y and scores must have equal length, got {y.shape} vs {s.shape}")
    u = np.unique(y)
    if not np.all(np.isin(u, [0, 1])):
        raise ValueError(f"y must be binary 0/1, got values {u}")
    if u.size < 2:
        raise ValueError("y contains a single class; AUROC is undefined")
    if not np.all(np.isfinite(s)):
        raise ValueError("scores contain non-finite values")
    return y.astype(int), s


def _midrank(x: np.ndarray) -> np.ndarray:
    """Mid-ranks (ties get the average rank). Vectorised, O(n log n)."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    n = len(x)
    r = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i
        while j < n - 1 and xs[j + 1] == xs[i]:
            j += 1
        r[i:j + 1] = 0.5 * (i + j) + 1.0
        i = j + 1
    out = np.empty(n, dtype=float)
    out[order] = r
    return out


# --------------------------------------------------------------------------- #
# AUROC and its variance
# --------------------------------------------------------------------------- #
def auroc(y, scores) -> float:
    """AUROC via the Mann-Whitney U statistic (ties handled by mid-ranks)."""
    y, s = _check(y, scores)
    pos, neg = s[y == 1], s[y == 0]
    m, n = len(pos), len(neg)
    r = _midrank(s)
    return float((r[y == 1].sum() - m * (m + 1) / 2.0) / (m * n))


def _structural_components(pos: np.ndarray, neg: np.ndarray):
    """V10 / V01 structural components used by DeLong's variance."""
    m, n = len(pos), len(neg)
    r_all = _midrank(np.concatenate([pos, neg]))
    r_pos = _midrank(pos)
    r_neg = _midrank(neg)
    # Sun & Xu (2014) formulation
    v10 = (r_all[:m] - r_pos) / n                      # one per positive
    v01 = 1.0 - (r_all[m:] - r_neg) / m                # one per negative
    return v10, v01


def delong_variance(y, scores) -> float:
    """DeLong variance of a single AUROC estimate.

    Returns the variance of the AUROC statistic itself (not of its logit).
    """
    y, s = _check(y, scores)
    pos, neg = s[y == 1], s[y == 0]
    m, n = len(pos), len(neg)
    if m < 2 or n < 2:
        return float("nan")
    v10, v01 = _structural_components(pos, neg)
    return float(np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n)


def delong_covariance(y, scores_a, scores_b) -> float:
    """DeLong covariance between two AUROCs computed on the same samples.

    Needed because two pipelines evaluated on one cohort share that cohort's
    samples, so their errors are positively correlated; ignoring this inflates
    the variance of their difference.
    """
    y, sa = _check(y, scores_a)
    _, sb = _check(y, scores_b)
    pos_a, neg_a = sa[y == 1], sa[y == 0]
    pos_b, neg_b = sb[y == 1], sb[y == 0]
    m, n = len(pos_a), len(neg_a)
    if m < 2 or n < 2:
        return float("nan")
    a10, a01 = _structural_components(pos_a, neg_a)
    b10, b01 = _structural_components(pos_b, neg_b)
    cov10 = np.cov(a10, b10, ddof=1)[0, 1]
    cov01 = np.cov(a01, b01, ddof=1)[0, 1]
    return float(cov10 / m + cov01 / n)


def bootstrap_variance(y, scores, n_boot: int = 2000, seed: int = 0) -> float:
    """Stratified nonparametric bootstrap variance of AUROC (independent check)."""
    y, s = _check(y, scores)
    rng = np.random.default_rng(seed)
    ipos = np.flatnonzero(y == 1)
    ineg = np.flatnonzero(y == 0)
    vals = np.empty(n_boot)
    for b in range(n_boot):
        bi = np.concatenate([rng.choice(ipos, len(ipos), replace=True),
                             rng.choice(ineg, len(ineg), replace=True)])
        vals[b] = auroc(y[bi], s[bi])
    return float(np.var(vals, ddof=1))


# --------------------------------------------------------------------------- #
# logit-scale helpers (AUROC is bounded in [0,1]; the logit scale is used for
# the variance-stabilised sensitivity analysis)
# --------------------------------------------------------------------------- #
def logit(p, eps: float = 1e-6):
    p = np.clip(np.asarray(p, dtype=float), eps, 1 - eps)
    return np.log(p / (1 - p))


def expit(x):
    return 1.0 / (1.0 + np.exp(-np.asarray(x, dtype=float)))


def delong_variance_logit(auc: float, var_auc: float, eps: float = 1e-6) -> float:
    """Delta-method transfer of an AUROC variance onto the logit scale."""
    a = float(np.clip(auc, eps, 1 - eps))
    return float(var_auc / (a * (1 - a)) ** 2)


# --------------------------------------------------------------------------- #
# secondary metrics
# --------------------------------------------------------------------------- #
def auprc(y, scores) -> float:
    """Average precision (step-wise PR-AUC, equals sklearn average_precision_score)."""
    y, s = _check(y, scores)
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    tp = np.cumsum(y)
    precision = tp / np.arange(1, len(y) + 1)
    return float((precision * y).sum() / y.sum())


def balanced_accuracy(y, scores, threshold: float = 0.5) -> float:
    y, s = _check(y, scores)
    pred = (s >= threshold).astype(int)
    tpr = (pred[y == 1] == 1).mean()
    tnr = (pred[y == 0] == 0).mean()
    return float(0.5 * (tpr + tnr))


def brier_score(y, probs) -> float:
    y, p = _check(y, probs)
    return float(np.mean((p - y) ** 2))


def expected_calibration_error(y, probs, n_bins: int = 10) -> float:
    y, p = _check(y, probs)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    idx = np.clip(np.digitize(p, edges[1:-1], right=True), 0, n_bins - 1)
    ece = 0.0
    for b in range(n_bins):
        m = idx == b
        if m.sum() == 0:
            continue
        ece += (m.sum() / len(y)) * abs(p[m].mean() - y[m].mean())
    return float(ece)


# --------------------------------------------------------------------------- #
# convenience
# --------------------------------------------------------------------------- #
def auroc_with_variance(y, scores, method: str = "delong", seed: int = 0):
    """Return (auroc, variance) using the requested variance estimator."""
    a = auroc(y, scores)
    if method == "delong":
        v = delong_variance(y, scores)
    elif method == "bootstrap":
        v = bootstrap_variance(y, scores, seed=seed)
    else:
        raise ValueError(f"unknown variance method {method!r}")
    return a, v


def hanley_mcneil_variance(auc: float, n_pos: int, n_neg: int) -> float:
    """Hanley & McNeil (1982) closed-form variance approximation.

    Only used as a cross-check in the sensitivity analysis; it assumes an
    exponential score distribution and is known to be approximate.
    """
    a = float(auc)
    q1 = a / (2 - a)
    q2 = 2 * a ** 2 / (1 + a)
    return float((a * (1 - a) + (n_pos - 1) * (q1 - a ** 2) + (n_neg - 1) * (q2 - a ** 2)) / (n_pos * n_neg))
