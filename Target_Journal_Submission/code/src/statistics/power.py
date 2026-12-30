"""Power and design calculations for cross-cohort method comparison.

Given a true mean difference ``mu_d`` in AUROC between two pipelines, a between-cohort
standard deviation ``tau_d`` of that difference, and a typical within-cohort sampling
variance ``s2_d`` for the difference, these routines report how often a study with
``k`` cohorts would actually detect the difference.

Power is obtained by Monte Carlo from the same data-generating model the inference
procedures assume, so the numbers are internally consistent with the estimators being
assessed rather than taken from a closed form that assumes known variances.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

from .comparison import PairedCohortData, paired_t, random_effects_test, permutation_signs

__all__ = ["simulate_power", "cohorts_required", "minimum_detectable_effect",
           "analytic_power_normal"]


def _synthetic(k: int, mu_d: float, tau_d: float, s2_d: float, rng) -> PairedCohortData:
    theta = mu_d + tau_d * rng.standard_normal(k)              # true per-cohort differences
    obs = theta + np.sqrt(s2_d) * rng.standard_normal(k)       # measured with sampling noise
    return PairedCohortData(cohorts=[f"c{i}" for i in range(k)],
                            auc_a=np.full(k, np.nan), auc_b=np.full(k, np.nan),
                            diff=obs, var_diff=np.full(k, s2_d),
                            n=np.full(k, np.nan))


def simulate_power(k: int, mu_d: float, tau_d: float, s2_d: float,
                   n_sim: int = 2000, alpha: float = 0.05, seed: int = 0,
                   tests: tuple[str, ...] = ("paired_t", "random_effects_hksj")) -> dict:
    """Monte Carlo rejection rate of each test at the given design point.

    With ``mu_d = 0`` the returned values are type-I error rates rather than power.
    """
    rng = np.random.default_rng(seed)
    hits = {t: 0 for t in tests}
    valid = {t: 0 for t in tests}
    floor_hits = 0            # draws on which max(raw_KH, se_mu) exceeded raw_KH
    for _ in range(n_sim):
        d = _synthetic(k, mu_d, tau_d, s2_d, rng)
        if "paired_t" in tests:
            r = paired_t(d)
            if np.isfinite(r["p_value"]):
                valid["paired_t"] += 1
                hits["paired_t"] += int(r["p_value"] < alpha)
        if "random_effects_hksj" in tests:
            r = random_effects_test(d)
            if np.isfinite(r["p_value"]):
                valid["random_effects_hksj"] += 1
                hits["random_effects_hksj"] += int(r["p_value"] < alpha)
                floor_hits += int(r["se_floored"] > r["se_raw"] * (1 + 1e-12))
        if "random_effects_kh_unfloored" in tests:
            # Same random-effects model, same t_{k-1} reference, raw Knapp-Hartung
            # standard error instead of max(raw, se_mu). Review 3 F3.2: with the equal
            # within-cohort variances this simulator uses, the raw KH standard error is
            # algebraically the paired-t standard error, so this arm isolates the floor.
            r = random_effects_test(d, floor_se=False)
            if np.isfinite(r["p_value"]):
                valid["random_effects_kh_unfloored"] += 1
                hits["random_effects_kh_unfloored"] += int(r["p_value"] < alpha)
        if "permutation_signs" in tests:
            r = permutation_signs(d, seed=int(rng.integers(1 << 30)))
            if np.isfinite(r["p_value"]):
                valid["permutation_signs"] += 1
                hits["permutation_signs"] += int(r["p_value"] < alpha)
    out = {"k": k, "mu_d": mu_d, "tau_d": tau_d, "s2_d": s2_d, "alpha": alpha,
           "n_sim": n_sim,
           # How often the ad hoc HKSJ variance floor bound. Under Paule-Mandel the
           # floor binds exactly when tau2_hat truncates to zero, and 3.6 reports this
           # rate as the mechanism behind the floored arm's 0.000 type-I error at k=3.
           "floor_bind_rate": (float(floor_hits / valid["random_effects_hksj"])
                               if valid.get("random_effects_hksj") else float("nan"))}
    for t in tests:
        out[f"power_{t}"] = float(hits[t] / valid[t]) if valid[t] else float("nan")
        out[f"n_valid_{t}"] = valid[t]
    return out


def analytic_power_normal(k: int, mu_d: float, tau_d: float, s2_d: float,
                          alpha: float = 0.05) -> float:
    """Normal-approximation power for the mean difference (context only).

    Assumes the total per-cohort variance tau_d^2 + s2_d is known, which is optimistic
    at small k; the Monte Carlo figures are the ones reported.
    """
    se = np.sqrt((tau_d ** 2 + s2_d) / k)
    if se <= 0:
        return 1.0
    z = stats.norm.ppf(1 - alpha / 2)
    return float(stats.norm.sf(z - abs(mu_d) / se) + stats.norm.cdf(-z - abs(mu_d) / se))


def cohorts_required(mu_d: float, tau_d: float, s2_d: float, power: float = 0.8,
                     alpha: float = 0.05, k_max: int = 400, n_sim: int = 1500,
                     seed: int = 0, test: str = "random_effects_hksj") -> dict:
    """Smallest number of cohorts reaching the requested power (Monte Carlo search)."""
    lo, hi = 3, k_max
    found = None
    # coarse geometric scan, then refine
    ks = sorted(set([3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 400]))
    ks = [k for k in ks if lo <= k <= hi]
    for k in ks:
        p = simulate_power(k, mu_d, tau_d, s2_d, n_sim=n_sim, alpha=alpha,
                           seed=seed, tests=(test,))[f"power_{test}"]
        if np.isfinite(p) and p >= power:
            found = k
            break
    if found is None:
        return {"mu_d": mu_d, "tau_d": tau_d, "s2_d": s2_d, "target_power": power,
                "k_required": None, "note": f"not reached by k={k_max}"}
    # refine downwards one unit at a time
    k = found
    p_at = float("nan")
    while k > 3:
        p = simulate_power(k - 1, mu_d, tau_d, s2_d, n_sim=n_sim, alpha=alpha,
                           seed=seed, tests=(test,))[f"power_{test}"]
        if np.isfinite(p) and p >= power:
            k -= 1
            p_at = p
        else:
            break
    return {"mu_d": mu_d, "tau_d": tau_d, "s2_d": s2_d, "target_power": power,
            "k_required": int(k), "test": test, "power_at_k": p_at,
            "mc_se_power": float(np.sqrt(p_at * (1 - p_at) / n_sim))
            if np.isfinite(p_at) else float("nan"), "n_sim": n_sim}


def minimum_detectable_effect(k: int, tau_d: float, s2_d: float, power: float = 0.8,
                              alpha: float = 0.05, n_sim: int = 1500, seed: int = 0,
                              test: str = "random_effects_hksj",
                              grid: np.ndarray | None = None) -> dict:
    """Smallest |mu_d| detectable with the requested power at k cohorts."""
    if grid is None:
        grid = np.arange(0.005, 0.305, 0.005)
    # Monte-Carlo tolerance (review 3, F3.10). This is a *first-crossing* estimate on a
    # discrete grid, so two sources of error are reported rather than left implicit:
    # `mc_se_power` is the binomial standard error of the realised power at the crossing
    # (~0.013 at power 0.8 with n_sim = 1000), and `grid_step` is the resolution of the
    # search. First crossing is biased *downwards* in mu, because the first grid point
    # whose Monte-Carlo power exceeds the target may do so by chance; the MDEs are
    # therefore optimistic and the underpowering claim is conservative.
    step = float(grid[1] - grid[0]) if len(grid) > 1 else float("nan")
    for mu in grid:
        p = simulate_power(k, float(mu), tau_d, s2_d, n_sim=n_sim, alpha=alpha,
                           seed=seed, tests=(test,))[f"power_{test}"]
        if np.isfinite(p) and p >= power:
            return {"k": k, "tau_d": tau_d, "s2_d": s2_d, "target_power": power,
                    "mde": float(mu), "test": test, "power_at_mde": float(p),
                    "mc_se_power": float(np.sqrt(p * (1 - p) / n_sim)),
                    "grid_step": step, "n_sim": n_sim}
    return {"k": k, "tau_d": tau_d, "s2_d": s2_d, "target_power": power,
            "mde": None, "grid_step": step, "n_sim": n_sim,
            "note": f"not reached by mu_d={grid[-1]:.3f}"}
