"""Classifier zoo (Phase 11 baselines).

These classifiers are the *subject matter* of the study rather than competitors: the
object under evaluation is the cross-cohort inference procedure applied to their
leave-one-cohort-out performance. They are therefore all given identical preprocessing
and identical splits, and none is deliberately handicapped.

The grids below are **not** of identical size - 5, 5, 6, 4, 4, 3, 3 and 0 points - and
``evaluation.loco.MAX_INNER_FOLDS`` caps inner selection at four training cohorts, so the
manuscript says "grids of three to six configurations per family, selected by an inner LOCO
loop over at most four training cohorts" rather than "identical tuning budgets", which is
what it used to say and is false (review 3, F3.11). The inference procedures are scored on
the same fold estimates whichever grid produced them, so this does not advantage any
procedure; it was simply not true as written.

The families cover what the microbiome machine-learning literature actually uses:
a prevalence-only baseline, penalised linear models (as in SIAMCAT-style lasso
pipelines), random forests and gradient boosting (the two workhorses of metagenomic
classification), an RBF-kernel SVM, and k-nearest neighbours.

Note on scikit-learn: version 1.10 replaced ``LogisticRegression(C=..., penalty=...)``
with ``alpha`` (inverse of C) and ``l1_ratio``; the pinned version in
requirements.txt matches the API used here.
"""
from __future__ import annotations

import numpy as np
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from ..preprocessing.transforms import PrevalenceFilter, VarianceTopK, build_transform

#: hyperparameter grids searched by nested leave-one-cohort-out CV
GRIDS: dict[str, dict[str, list]] = {
    "logreg_l2":   {"clf__alpha": [0.01, 0.1, 1.0, 10.0, 100.0]},
    "logreg_l1":   {"clf__alpha": [0.01, 0.1, 1.0, 10.0, 100.0]},
    "elasticnet":  {"clf__alpha": [0.1, 1.0, 10.0], "clf__l1_ratio": [0.3, 0.7]},
    "random_forest": {"clf__max_features": ["sqrt", 0.1], "clf__min_samples_leaf": [1, 5]},
    "gradient_boost": {"clf__learning_rate": [0.05, 0.1], "clf__max_leaf_nodes": [7, 31]},
    "svm_rbf":     {"clf__C": [0.1, 1.0, 10.0], "clf__gamma": ["scale"]},
    "knn":         {"clf__n_neighbors": [5, 15, 31]},
    "prevalence":  {},
}

MODEL_LABELS = {
    "logreg_l2": "L2 logistic regression",
    "logreg_l1": "L1 logistic regression (lasso)",
    "elasticnet": "Elastic-net logistic regression",
    "random_forest": "Random forest",
    "gradient_boost": "Gradient boosting",
    "svm_rbf": "SVM (RBF)",
    "knn": "k-nearest neighbours",
    "prevalence": "Prevalence-only baseline",
}


def _classifier(name: str, seed: int):
    if name == "logreg_l2":
        return LogisticRegression(alpha=1.0, l1_ratio=0.0, max_iter=5000, random_state=seed)
    if name == "logreg_l1":
        return LogisticRegression(alpha=1.0, l1_ratio=1.0, solver="saga",
                                  max_iter=2000, tol=1e-3, random_state=seed)
    if name == "elasticnet":
        return LogisticRegression(alpha=1.0, l1_ratio=0.5, solver="saga",
                                  max_iter=2000, tol=1e-3, random_state=seed)
    if name == "random_forest":
        return RandomForestClassifier(n_estimators=300, n_jobs=1, random_state=seed)
    if name == "gradient_boost":
        from sklearn.ensemble import HistGradientBoostingClassifier
        # Early stopping on an internal validation split: without it the learner runs
        # all max_iter boosting rounds on every fit, which dominates the whole study's
        # run time on the high-dimensional shotgun task while adding no accuracy.
        return HistGradientBoostingClassifier(
            max_iter=200, early_stopping=True, n_iter_no_change=10,
            validation_fraction=0.15, random_state=seed)
    if name == "svm_rbf":
        # No Platt scaling: AUROC needs only a ranking, decision_function supplies it,
        # and probability=True (deprecated in scikit-learn 1.9) would add an internal
        # 5-fold calibration CV inside every fit.
        return SVC(C=1.0, random_state=seed)
    if name == "knn":
        return KNeighborsClassifier(n_neighbors=15)
    if name == "prevalence":
        return DummyClassifier(strategy="prior")
    raise ValueError(f"unknown model {name!r}")


def build_pipeline(name: str, transform: str = "log", seed: int = 0,
                   min_prevalence: float = 0.05, top_k_variance: int | None = None) -> Pipeline:
    """Full pipeline: prevalence filter -> compositional transform -> scaler -> clf.

    Every step with fitted state sits inside the pipeline, so cloning and fitting it
    on training cohorts only is sufficient to prevent preprocessing leakage.
    """
    steps = [
        ("filter", PrevalenceFilter(min_prevalence=min_prevalence)),
        ("topk", VarianceTopK(top_k_variance)),
        ("transform", build_transform(transform)),
        ("scale", StandardScaler()),
        ("clf", _classifier(name, seed)),
    ]
    return Pipeline(steps)


def predict_scores(fitted: Pipeline, X: np.ndarray) -> np.ndarray:
    """Continuous scores for AUROC: predicted probability of the positive class."""
    if hasattr(fitted, "predict_proba"):
        p = fitted.predict_proba(X)
        return p[:, 1] if p.ndim == 2 and p.shape[1] == 2 else p.ravel()
    return fitted.decision_function(X)


ALL_MODELS = list(MODEL_LABELS.keys())

#: Model families whose fitted result depends on the random seed, so that every seed in
#: the configuration is run for them and results are reported as mean +/- SD over seeds.
#:
#: Membership is decided by measurement, not by inspection of the algorithms. Measured
#: on crc_16s over seeds {0, 1, 2, 11}, as the largest per-fold AUROC spread across
#: seeds and the SD of the mean LOCO AUROC across seeds:
#:
#:     random_forest    0.0886 / 0.0132     gradient_boost  0.0611 / 0.0124
#:     elasticnet       0.0010 / 0.0001     logreg_l1       0.0007 / 0.0000
#:     logreg_l2, svm_rbf, knn, prevalence  0.0000 / 0.0000  (bitwise identical)
#:
#: Random forest and histogram gradient boosting are materially stochastic: a change of
#: seed alone moves a fold's AUROC by up to 0.06-0.09, which is larger than the median
#: difference between model families in this corpus. The two saga-solver models move by
#: at most 0.001 because the solver visits coordinates in a randomised order and the
#: convergence tolerance is 1e-3; that is far below anything this study interprets, but
#: they are included here anyway so that no threshold has to be argued for.
#:
#: The remaining four families are bitwise reproducible across seeds and are run once;
#: ``tests/test_reproducibility.py`` asserts both halves of this claim.
STOCHASTIC_MODELS = {"random_forest", "gradient_boost", "elasticnet", "logreg_l1"}


def seeds_for(model: str, seeds: list[int]) -> list[int]:
    """Seeds to run for a model: all of them if stochastic, otherwise just the first."""
    return list(seeds) if model in STOCHASTIC_MODELS else [seeds[0]]
