"""Hierarchical cohort simulator with known ground truth.

Real multi-cohort benchmarks cannot reveal whether an interval procedure is
*correct*, because the true next-cohort performance is never observed. The simulator
supplies that ground truth while keeping the structure of the real problem: cohorts
differ both in their covariate distribution (a batch/technical shift) and in their
signal (heterogeneous coefficients), and each cohort is observed at a realistic,
unequal sample size.

Generative model for cohort g:

    beta_g  = beta + tau_beta * z_g ,   z_g ~ N(0, I_p)       [signal heterogeneity]
    mu_g    = shift * w_g           ,   w_g ~ N(0, I_p)       [covariate / batch shift]
    x       ~ N(mu_g, I_p)
    y       ~ Bernoulli(sigmoid(x . beta_g - c_g))

The intercept c_g is set so that the cohort's case prevalence matches a requested
value, which lets prevalence heterogeneity - a prominent feature of the real cohorts -
be reproduced and switched off.

``true_auroc`` evaluates a fitted pipeline against a very large fresh sample from a
cohort's own distribution, giving the true theta_g to the precision of that sample.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import optimize

from ..data.microbiomehd import Cohort
from ..evaluation.metrics import auroc


@dataclass
class SimConfig:
    p: int = 50                       # number of features
    n_informative: int = 8
    beta_scale: float = 0.6
    tau_beta: float = 0.20            # between-cohort signal heterogeneity
    shift: float = 0.30               # between-cohort covariate shift
    prevalence: float = 0.5
    prevalence_sd: float = 0.0        # between-cohort prevalence heterogeneity
    effect_dist: str = "normal"       # distribution of the between-cohort effects
    seed: int = 0


class CohortSimulator:
    """Draws cohorts from one fixed 'population of cohorts'."""

    def __init__(self, cfg: SimConfig):
        self.cfg = cfg
        rng = np.random.default_rng(cfg.seed)
        self.beta = np.zeros(cfg.p)
        self.beta[:cfg.n_informative] = cfg.beta_scale
        self._rng = rng

    # -- internals ---------------------------------------------------------- #
    def _draw_effects(self, rng, size):
        """Standardised between-cohort effects, with unit variance in every case.

        The default is normal, which is also what a random-effects prediction interval
        assumes. Evaluating interval procedures only under that draw makes the comparison
        partly self-fulfilling, so two misspecified alternatives are available. Both are
        scaled to unit variance, so a change in coverage is attributable to the SHAPE of
        the between-cohort distribution and not to its spread:

          * ``t3``      - Student t with 3 degrees of freedom, scaled by sqrt(1/3) so that
                          its variance is 1. Heavy-tailed: occasional cohorts land far from
                          the centre, which is what an outlying cohort looks like.
          * ``mixture`` - a contaminated two-point draw: with probability 0.8 a small
                          effect, with probability 0.2 a large one of random sign, scaled
                          to unit variance. Bimodal rather than heavy-tailed, representing
                          two sub-populations of cohorts (e.g. two assay platforms).
        """
        kind = self.cfg.effect_dist
        if kind == "normal":
            return rng.standard_normal(size)
        if kind == "t3":
            nu = 3.0
            return rng.standard_t(nu, size) * np.sqrt((nu - 2.0) / nu)
        if kind == "mixture":
            # components at +-a (w.p. 0.8) and +-b (w.p. 0.2); variance = .8a^2 + .2b^2 = 1
            b_over_a = 3.0
            a = np.sqrt(1.0 / (0.8 + 0.2 * b_over_a ** 2))
            mag = np.where(rng.random(size) < 0.8, a, a * b_over_a)
            return mag * rng.choice([-1.0, 1.0], size=size)
        raise ValueError(f"unknown effect_dist {kind!r}")

    def _cohort_params(self, rng):
        cfg = self.cfg
        beta_g = self.beta + cfg.tau_beta * self._draw_effects(rng, cfg.p)
        mu_g = cfg.shift * self._draw_effects(rng, cfg.p)
        prev = cfg.prevalence
        if cfg.prevalence_sd > 0:
            prev = float(np.clip(rng.normal(cfg.prevalence, cfg.prevalence_sd), 0.1, 0.9))
        return beta_g, mu_g, prev

    @staticmethod
    def _intercept_for_prevalence(lin: np.ndarray, prev: float) -> float:
        """Offset c such that mean(sigmoid(lin - c)) == prev."""
        def f(c):
            return float(np.mean(1.0 / (1.0 + np.exp(-(lin - c)))) - prev)
        lo, hi = -20.0, 20.0
        if f(lo) * f(hi) > 0:
            return 0.0
        return float(optimize.brentq(f, lo, hi, xtol=1e-8))

    def _draw(self, n: int, beta_g, mu_g, prev, rng):
        X = rng.standard_normal((n, self.cfg.p)) + mu_g
        lin = X @ beta_g
        c = self._intercept_for_prevalence(lin, prev)
        pr = 1.0 / (1.0 + np.exp(-(lin - c)))
        y = (rng.random(n) < pr).astype(int)
        return X, y, c

    # -- public API --------------------------------------------------------- #
    def draw_cohort(self, n: int, name: str, task: str = "sim", rng=None):
        """Draw one cohort and return (Cohort, latent parameters)."""
        rng = rng or self._rng
        beta_g, mu_g, prev = self._cohort_params(rng)
        X, y, c = self._draw(n, beta_g, mu_g, prev, rng)
        if len(np.unique(y)) < 2:                      # guarantee two classes
            y[rng.integers(0, n)] = 1 - y[0]
        co = Cohort(name=name, task=task, X=X, y=y,
                    features=[f"f{i}" for i in range(self.cfg.p)],
                    sample_ids=[f"{name}_s{i}" for i in range(n)],
                    depth=np.full(n, 1.0), meta={"source": "simulation", "prevalence_target": prev})
        return co, {"beta_g": beta_g, "mu_g": mu_g, "prevalence": prev, "intercept": c}

    def draw_task(self, sizes: list[int], task: str = "sim", rng=None):
        rng = rng or self._rng
        cohorts, latents = [], []
        for i, n in enumerate(sizes):
            co, lat = self.draw_cohort(n, f"sim{i}", task=task, rng=rng)
            cohorts.append(co); latents.append(lat)
        return cohorts, latents

    def true_auroc(self, fitted_pipeline, latent: dict, n_eval: int = 20000,
                   rng=None, predict_fn=None) -> float:
        """True AUROC of a fitted pipeline on a cohort's own distribution."""
        rng = rng or self._rng
        X, y, _ = self._draw(n_eval, latent["beta_g"], latent["mu_g"],
                             latent["prevalence"], rng)
        if len(np.unique(y)) < 2:
            return float("nan")
        s = predict_fn(fitted_pipeline, X)
        return float(auroc(y, s))


def sizes_from_real(cohort_summary_csv: str, task: str | None = None,
                    rng=None, k: int | None = None) -> list[int]:
    """Sample realistic cohort sizes from the observed benchmark size distribution."""
    import pandas as pd
    df = pd.read_csv(cohort_summary_csv)
    if task:
        df = df[df["task"] == task]
    sizes = df["n"].astype(int).tolist()
    if k is None:
        return sizes
    rng = rng or np.random.default_rng(0)
    return [int(x) for x in rng.choice(sizes, k, replace=True)]
