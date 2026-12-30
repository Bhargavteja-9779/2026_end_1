"""Canonical views over result tables that more than one gate needs.

Two scripts recompute numbers from ``results/e7_robustness.csv``: the claim audit, which
checks the main text, and the package-document check, which checks the supplement. They
must agree on what "the variance-estimator comparison" means, and duplicating the pivot in
both is how the two drifted apart in the first place - the main text carried a triple that
no single consistent subset of E7 reproduces while the supplement carried the right one.
The subsetting rule lives here once, and both import it.
"""
from __future__ import annotations

__all__ = ["e7_variance_estimator_table"]

#: The keys that identify one E7 configuration apart from the estimator being varied.
_VE_KEYS = ["task", "model", "seed", "transform", "min_prevalence",
            "variance_estimator"]


def e7_variance_estimator_table(d):
    """One row per configuration, one column per within-cohort variance estimator.

    Everything except the estimator is held fixed: the AUROC scale, the primary tau^2
    estimator, no subsampling, no nested selection, the union feature space. E7 writes the
    default configuration once per arm family, so the rows are de-duplicated before the
    pivot; without that the default is counted four times on one side of a two-sided
    comparison. Configurations missing any estimator are dropped, so the comparison is
    paired.

    Returns a frame indexed by configuration with columns ``delong``, ``bootstrap`` and
    ``hanley_mcneil``, holding tau-hat.
    """
    b = d[(d["scale"] == "auroc") & (d["method"] == "paule_mandel")
          & (d["subsample"] == 0) & (d["nested"] == 0)
          & (d["feature_space"] == "union")]
    return (b[_VE_KEYS + ["tau"]].drop_duplicates()
            .set_index(_VE_KEYS)["tau"]
            .unstack("variance_estimator").dropna())
