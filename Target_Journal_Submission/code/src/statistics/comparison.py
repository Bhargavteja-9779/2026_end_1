"""Comparing two pipelines across cohorts.

When two pipelines are evaluated on the *same* held-out cohort their AUROCs are
computed from the same samples and are therefore positively correlated. The variance
of their difference is

    Var(d_g) = Var_A + Var_B - 2 Cov_AB        [DeLong covariance, same samples]

Treating the two AUROCs as independent inflates this variance; ignoring sampling
variance altogether (the common paired t-test over cohort means) deflates it in a
different way, by attributing all of the observed spread to heterogeneity.

Procedures implemented:
  * ``paired_t``            - paired t-test over per-cohort differences (current practice)
  * ``wilcoxon``            - Wilcoxon signed-rank over per-cohort differences
  * ``permutation_signs``   - exact/Monte-Carlo sign-flip permutation test
  * ``random_effects_test`` - random-effects meta-analysis of the differences using the
                              DeLong within-cohort variances, with the HKSJ adjustment
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, asdict

import numpy as np
from scipy import stats

from ..evaluation.metrics import auroc, delong_variance, delong_covariance
from .decomposition import fit_random_effects

__all__ = ["PairedCohortData", "build_paired_data", "paired_t", "wilcoxon",
           "permutation_signs", "random_effects_test", "compare_all"]


@dataclass
class PairedCohortData:
    cohorts: list[str]
    auc_a: np.ndarray
    auc_b: np.ndarray
    diff: np.ndarray
    var_diff: np.ndarray       # within-cohort variance of the difference (DeLong)
    n: np.ndarray

    @property
    def k(self) -> int:
        return len(self.cohorts)


def build_paired_data(preds_a: dict, preds_b: dict) -> PairedCohortData:
    """Build per-cohort paired differences with correlation-aware within variances.

    ``preds_*`` map cohort name -> {"y": [...], "score": [...]} as stored by the LOCO
    engine. Only cohorts present in both, with both classes present, are used.
    """
    names, aa, bb, dd, vv, nn = [], [], [], [], [], []
    for name in sorted(set(preds_a) & set(preds_b)):
        y = np.asarray(preds_a[name]["y"], dtype=int)
        yb = np.asarray(preds_b[name]["y"], dtype=int)
        if len(y) != len(yb) or not np.array_equal(y, yb) or len(np.unique(y)) < 2:
            continue
        sa = np.asarray(preds_a[name]["score"], dtype=float)
        sb = np.asarray(preds_b[name]["score"], dtype=float)
        a, b = auroc(y, sa), auroc(y, sb)
        va, vb = delong_variance(y, sa), delong_variance(y, sb)
        cov = delong_covariance(y, sa, sb)
        vd = va + vb - 2 * cov
        if not np.isfinite(vd) or vd <= 0:
            vd = max(va + vb, 1e-8)        # fall back to the independence bound
        names.append(name); aa.append(a); bb.append(b); dd.append(a - b)
        vv.append(vd); nn.append(len(y))
    return PairedCohortData(names, np.array(aa), np.array(bb), np.array(dd),
                            np.array(vv), np.array(nn))


# --------------------------------------------------------------------------- #
# tests
# --------------------------------------------------------------------------- #
def paired_t(d: PairedCohortData) -> dict:
    if d.k < 2:
        return {"test": "paired_t", "k": d.k, "statistic": np.nan, "p_value": np.nan,
                "estimate": float(np.mean(d.diff)) if d.k else np.nan,
                "ci_lo": np.nan, "ci_hi": np.nan, "effect_size": np.nan}
    res = stats.ttest_1samp(d.diff, 0.0)
    sd = float(np.std(d.diff, ddof=1))
    tcrit = stats.t.ppf(0.975, d.k - 1)
    m = float(np.mean(d.diff))
    return {"test": "paired_t", "k": d.k, "statistic": float(res.statistic),
            "p_value": float(res.pvalue), "estimate": m,
            "ci_lo": m - tcrit * sd / np.sqrt(d.k), "ci_hi": m + tcrit * sd / np.sqrt(d.k),
            "effect_size": float(m / sd) if sd > 0 else np.nan}


def wilcoxon(d: PairedCohortData) -> dict:
    if d.k < 5:   # exact test exists but has no power below ~6 pairs; reported honestly
        return {"test": "wilcoxon", "k": d.k, "statistic": np.nan, "p_value": np.nan,
                "estimate": float(np.median(d.diff)) if d.k else np.nan,
                "ci_lo": np.nan, "ci_hi": np.nan,
                "note": "k too small for a meaningful signed-rank test"}
    res = stats.wilcoxon(d.diff, zero_method="wilcox", alternative="two-sided")
    return {"test": "wilcoxon", "k": d.k, "statistic": float(res.statistic),
            "p_value": float(res.pvalue), "estimate": float(np.median(d.diff)),
            "ci_lo": np.nan, "ci_hi": np.nan}


def permutation_signs(d: PairedCohortData, n_perm: int = 20000, seed: int = 0) -> dict:
    """Sign-flip permutation test; exhaustive when 2^k is small enough."""
    if d.k < 2:
        return {"test": "permutation_signs", "k": d.k, "p_value": np.nan,
                "estimate": np.nan, "exhaustive": False}
    obs = float(np.mean(d.diff))
    if d.k <= 20:
        signs = np.array(list(itertools.product([-1, 1], repeat=d.k)))
        stats_ = (signs * d.diff).mean(axis=1)
        exhaustive = True
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1, 1], size=(n_perm, d.k))
        stats_ = (signs * d.diff).mean(axis=1)
        exhaustive = False
    p = float((np.abs(stats_) >= abs(obs) - 1e-15).mean())
    return {"test": "permutation_signs", "k": d.k, "p_value": p, "estimate": obs,
            "exhaustive": exhaustive, "n_perm": int(len(stats_))}


def random_effects_test(d: PairedCohortData, method: str = "paule_mandel",
                        floor_se: bool = True) -> dict:
    """Random-effects meta-analysis of per-cohort differences with HKSJ inference.

    ``floor_se=True`` (the default, and what the submitted version reported) uses the
    *ad hoc corrected* HKSJ standard error ``max(raw_KH, se_mu)`` of [rover2015hksj].
    ``floor_se=False`` uses the raw Knapp-Hartung standard error.

    The distinction is the subject of review 3 F3.2 and is reported in 3.6. Where the
    within-cohort variances are equal across cohorts, the raw KH standard error is
    algebraically identical to the ordinary paired-t standard error
    (``sum w (d_g - mu)^2 / [(k-1) sum w] = s_d^2 / k`` at equal ``w``, and the pooled
    ``mu`` is then the unweighted mean), and both tests refer to ``t_{k-1}``. So in a
    simulation with a common ``s2_d`` the unfloored arm *is* the paired t-test, and the
    whole difference between the two arms is the floor.
    """
    name = "random_effects_hksj" if floor_se else "random_effects_kh_unfloored"
    if d.k < 2:
        return {"test": name, "k": d.k, "p_value": np.nan,
                "estimate": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "tau2": np.nan}
    fe = fit_random_effects(d.diff, d.var_diff, method=method)
    se = fe.se_mu_hksj if floor_se else fe.se_mu_hksj_raw
    df = max(fe.k - 1, 1)
    t = float(fe.mu / se) if se > 0 else np.nan
    p = float(2 * stats.t.sf(abs(t), df)) if np.isfinite(t) else np.nan
    tcrit = stats.t.ppf(0.975, df)
    return {"test": name, "k": fe.k, "statistic": t, "p_value": p,
            "estimate": fe.mu, "ci_lo": fe.mu - tcrit * se,
            "ci_hi": fe.mu + tcrit * se, "tau2": fe.tau2, "i2": fe.i2,
            "se": se,
            # both standard errors, so a caller can see whether the floor bound on this
            # draw without refitting (used by `power.simulate_power` to report how often
            # it binds - the mechanism behind 3.6's 0.000 type-I error)
            "se_floored": fe.se_mu_hksj, "se_raw": fe.se_mu_hksj_raw,
            "prediction_lo": fe.mu - tcrit * np.sqrt(fe.tau2 + se ** 2),
            "prediction_hi": fe.mu + tcrit * np.sqrt(fe.tau2 + se ** 2)}


def compare_all(d: PairedCohortData, seed: int = 0) -> list[dict]:
    return [paired_t(d), wilcoxon(d), permutation_signs(d, seed=seed),
            random_effects_test(d), random_effects_test(d, floor_se=False)]


def benjamini_hochberg(pvals: list[float], alpha: float = 0.05):
    """BH step-up adjusted p-values (used for multiplicity across tasks/pairs)."""
    p = np.asarray(pvals, dtype=float)
    ok = np.isfinite(p)
    adj = np.full_like(p, np.nan)
    if ok.sum() == 0:
        return adj, np.zeros_like(p, dtype=bool)
    q = p[ok]
    order = np.argsort(q)
    m = len(q)
    ranked = q[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(ranked, 0, 1)
    adj[ok] = out
    return adj, adj <= alpha
