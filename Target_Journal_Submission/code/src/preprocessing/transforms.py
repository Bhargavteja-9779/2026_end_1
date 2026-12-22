"""Preprocessing for compositional microbiome features.

Every transform here is implemented as a *fit/transform* pair so that it can be
fitted on training cohorts only and applied unchanged to the held-out cohort. This
matters: fitting a filter, a centred log-ratio reference, or a standardiser on the
pooled data would leak information from the held-out cohort into training and is one
of the preprocessing-leakage modes audited in the manuscript.
"""
from __future__ import annotations

import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin


class PrevalenceFilter(BaseEstimator, TransformerMixin):
    """Keep features present above ``min_abundance`` in at least ``min_prevalence``
    of *training* samples. Fitted on training data only."""

    def __init__(self, min_prevalence: float = 0.05, min_abundance: float = 1e-4):
        self.min_prevalence = min_prevalence
        self.min_abundance = min_abundance

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)
        prev = (X > self.min_abundance).mean(axis=0)
        self.support_ = prev >= self.min_prevalence
        if not self.support_.any():                 # degenerate guard
            self.support_ = prev >= 0.0
        return self

    def transform(self, X):
        return np.asarray(X, dtype=float)[:, self.support_]


class LogTransform(BaseEstimator, TransformerMixin):
    """log10(x + pseudocount). The standard transform in microbiome ML pipelines."""

    def __init__(self, pseudocount: float = 1e-5):
        self.pseudocount = pseudocount

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        return np.log10(np.asarray(X, dtype=float) + self.pseudocount)


class CLRTransform(BaseEstimator, TransformerMixin):
    """Centred log-ratio transform, applied per sample (row-wise geometric mean).

    Row-wise CLR needs no fitted state, so it cannot leak; it is included as an
    alternative compositional representation for the sensitivity analysis.
    """

    def __init__(self, pseudocount: float = 1e-5):
        self.pseudocount = pseudocount

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        Z = np.log(np.asarray(X, dtype=float) + self.pseudocount)
        return Z - Z.mean(axis=1, keepdims=True)


class RankTransform(BaseEstimator, TransformerMixin):
    """Within-sample rank (quantile) transform, a batch-robust representation."""

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        X = np.asarray(X, dtype=float)
        order = np.argsort(np.argsort(X, axis=1), axis=1)
        return order / max(X.shape[1] - 1, 1)


def build_transform(name: str, pseudocount: float = 1e-5):
    if name == "log":
        return LogTransform(pseudocount)
    if name == "clr":
        return CLRTransform(pseudocount)
    if name == "rank":
        return RankTransform()
    if name == "none":
        return _Identity()
    raise ValueError(f"unknown transform {name!r}")


class _Identity(BaseEstimator, TransformerMixin):
    def fit(self, X, y=None):
        return self

    def transform(self, X):
        return np.asarray(X, dtype=float)
