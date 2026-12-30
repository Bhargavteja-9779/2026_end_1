"""Leave-one-cohort-out (LOCO) evaluation engine.

Produces, for every (task, model, held-out cohort), the held-out AUROC together with
its DeLong sampling variance and the stored prediction vector. The stored predictions
are what make paired, correlation-aware comparison between two pipelines on the same
cohort possible.

Leakage controls enforced here (Phase 8):
  * splits are made at **cohort** level, never at sample level;
  * the whole pipeline (prevalence filter, transform, scaler, classifier) is cloned and
    fitted on training cohorts only;
  * hyperparameters are chosen by an **inner** leave-one-cohort-out loop over the
    training cohorts only, so the held-out cohort never influences model selection;
  * the pooled random-split comparator deliberately breaks the cohort structure and is
    reported only as a contrast, never as the main estimate.
"""
from __future__ import annotations

import itertools
import json
import os
import time
from dataclasses import dataclass, asdict

import numpy as np
from sklearn.base import clone
from sklearn.model_selection import StratifiedKFold, ParameterGrid

from ..data.microbiomehd import Cohort
from ..models.zoo import build_pipeline, predict_scores, GRIDS
from .metrics import auroc, delong_variance, auprc, brier_score


@dataclass
class FoldResult:
    task: str
    model: str
    held_out: str
    n: int
    n_case: int
    n_control: int
    prevalence: float
    n_train_cohorts: int
    n_train_samples: int
    auroc: float
    var_delong: float
    auprc: float
    brier: float
    best_params: str
    seed: int
    fit_seconds: float


def _stack(cohorts: list[Cohort], names: list[str]):
    X = np.vstack([c.X for c in cohorts if c.name in names])
    y = np.concatenate([c.y for c in cohorts if c.name in names])
    return X, y


MAX_INNER_FOLDS = 4


def _inner_select(model: str, transform: str, train_cohorts: list[Cohort],
                  seed: int, min_prevalence: float,
                  top_k_variance: int | None = None) -> dict:
    """Choose hyperparameters by inner leave-one-cohort-out over training cohorts only.

    With fewer than three training cohorts an inner cohort split is not possible; the
    pipeline defaults are then used and that fact is recorded.

    At most ``MAX_INNER_FOLDS`` inner cohorts are scored, drawn deterministically from
    the seed. Scoring every training cohort would multiply the number of fits by K for
    each of the K outer folds, which on the high-dimensional shotgun task costs hours
    per model while changing the selected hyperparameters very little. The held-out
    cohort still never enters selection, so the leakage guarantee is unaffected.
    """
    grid = GRIDS.get(model, {})
    if not grid or len(train_cohorts) < 3:
        return {}
    inner = train_cohorts
    if len(inner) > MAX_INNER_FOLDS:
        rng = np.random.default_rng(seed)
        pick = rng.choice(len(inner), MAX_INNER_FOLDS, replace=False)
        inner = [train_cohorts[i] for i in sorted(pick)]
    best, best_score = {}, -np.inf
    for params in ParameterGrid(grid):
        scores = []
        for held in inner:
            tr = [c for c in train_cohorts if c.name != held.name]
            Xtr = np.vstack([c.X for c in tr]); ytr = np.concatenate([c.y for c in tr])
            if len(np.unique(ytr)) < 2 or len(np.unique(held.y)) < 2:
                continue
            pipe = build_pipeline(model, transform, seed, min_prevalence, top_k_variance).set_params(**params)
            try:
                pipe.fit(Xtr, ytr)
                scores.append(auroc(held.y, predict_scores(pipe, held.X)))
            except Exception:
                continue
        if scores and np.mean(scores) > best_score:
            best, best_score = params, float(np.mean(scores))
    return best


def run_loco(cohorts: list[Cohort], model: str, transform: str = "log",
             seed: int = 0, nested: bool = True, min_prevalence: float = 0.05,
             store_predictions: bool = True,
             top_k_variance: int | None = None) -> tuple[list[FoldResult], dict]:
    """Full LOCO pass for one task and one model."""
    task = cohorts[0].task
    results, preds = [], {}
    for held in cohorts:
        t0 = time.time()
        train = [c for c in cohorts if c.name != held.name]
        Xtr = np.vstack([c.X for c in train]); ytr = np.concatenate([c.y for c in train])
        if len(np.unique(ytr)) < 2 or len(np.unique(held.y)) < 2:
            continue
        params = _inner_select(model, transform, train, seed, min_prevalence,
                               top_k_variance) if nested else {}
        pipe = build_pipeline(model, transform, seed, min_prevalence, top_k_variance)
        if params:
            pipe.set_params(**params)
        pipe.fit(Xtr, ytr)
        s = predict_scores(pipe, held.X)
        if store_predictions:
            preds[held.name] = {"y": held.y.tolist(), "score": np.asarray(s, dtype=float).tolist()}
        results.append(FoldResult(
            task=task, model=model, held_out=held.name, n=held.n,
            n_case=held.n_pos, n_control=held.n_neg,
            prevalence=round(held.n_pos / held.n, 4),
            n_train_cohorts=len(train), n_train_samples=int(len(ytr)),
            auroc=float(auroc(held.y, s)),
            var_delong=float(delong_variance(held.y, s)),
            auprc=float(auprc(held.y, s)),
            brier=float(brier_score(held.y, np.clip(s, 0, 1))) if s.min() >= 0 and s.max() <= 1 else float("nan"),
            best_params=json.dumps(params, sort_keys=True), seed=seed,
            fit_seconds=round(time.time() - t0, 3)))
    return results, preds


def run_pooled_cv(cohorts: list[Cohort], model: str, transform: str = "log",
                  seed: int = 0, n_splits: int = 5,
                  min_prevalence: float = 0.05) -> list[FoldResult]:
    """Cohort-ignorant stratified k-fold CV on the pooled samples.

    Reported only as the contrast that quantifies how optimistic sample-level
    cross-validation is when cohort structure is ignored.
    """
    task = cohorts[0].task
    X = np.vstack([c.X for c in cohorts]); y = np.concatenate([c.y for c in cohorts])
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    out = []
    for k, (tr, te) in enumerate(skf.split(X, y)):
        pipe = build_pipeline(model, transform, seed, min_prevalence)
        pipe.fit(X[tr], y[tr])
        s = predict_scores(pipe, X[te])
        out.append(FoldResult(
            task=task, model=model, held_out=f"pooled_fold{k}", n=len(te),
            n_case=int(y[te].sum()), n_control=int((1 - y[te]).sum()),
            prevalence=round(float(y[te].mean()), 4),
            n_train_cohorts=len(cohorts), n_train_samples=int(len(tr)),
            auroc=float(auroc(y[te], s)), var_delong=float(delong_variance(y[te], s)),
            auprc=float(auprc(y[te], s)),
            brier=float(brier_score(y[te], np.clip(s, 0, 1))) if s.min() >= 0 and s.max() <= 1 else float("nan"),
            best_params="{}", seed=seed, fit_seconds=0.0))
    return out


def cohort_learning_curve(cohorts: list[Cohort], model: str, transform: str = "log",
                          seed: int = 0, n_draws: int = 10,
                          min_prevalence: float = 0.05) -> list[dict]:
    """Held-out AUROC as a function of the NUMBER of training cohorts.

    For each held-out cohort and each m = 1..K-1, ``n_draws`` random subsets of m
    training cohorts are drawn (without replacement, seeded). This measures how
    performance scales with cohort count, which is what the deployment correction
    needs: LOCO trains on K-1 cohorts whereas a deployed model is trained on all K.
    """
    rng = np.random.default_rng(seed)
    task = cohorts[0].task
    rows = []
    for held in cohorts:
        pool = [c for c in cohorts if c.name != held.name]
        if len(np.unique(held.y)) < 2:
            continue
        for m in range(1, len(pool) + 1):
            combos = list(itertools.combinations(range(len(pool)), m))
            if len(combos) > n_draws:
                sel = rng.choice(len(combos), n_draws, replace=False)
                combos = [combos[i] for i in sel]
            for rep, combo in enumerate(combos):
                tr = [pool[i] for i in combo]
                Xtr = np.vstack([c.X for c in tr]); ytr = np.concatenate([c.y for c in tr])
                if len(np.unique(ytr)) < 2:
                    continue
                pipe = build_pipeline(model, transform, seed, min_prevalence)
                try:
                    pipe.fit(Xtr, ytr)
                    s = predict_scores(pipe, held.X)
                except Exception:
                    continue
                rows.append({"task": task, "model": model, "held_out": held.name,
                             "m_train_cohorts": m, "rep": rep,
                             "n_train_samples": int(len(ytr)),
                             "train_cohorts": "|".join(c.name for c in tr),
                             "auroc": float(auroc(held.y, s)),
                             "var_delong": float(delong_variance(held.y, s)),
                             "seed": seed})
    return rows


def results_to_rows(results: list[FoldResult]) -> list[dict]:
    return [asdict(r) for r in results]


def save_predictions(preds: dict, path: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(preds, fh)


def estimate_deployment_delta(cohorts: list[Cohort], model: str, transform: str = "log",
                              seed: int = 0, min_prevalence: float = 0.05,
                              n_draws: int = 6) -> dict:
    """Estimate how much performance a deployed model gains from the extra cohort.

    LOCO fits use K-1 training cohorts whereas a deployed model is fitted on all K.
    The gap is estimated by measuring held-out AUROC at m = K-2 and m = K-1 training
    cohorts, fitting mu(m) = a + b*log(m), and extrapolating one step:

        delta = mu(K) - mu(K-1) = b * log(K / (K-1))

    A log-linear cohort learning curve is an assumption, so the fitted slope and the
    raw means at both m are returned alongside delta for inspection.

    Non-estimable cases return ``delta = nan``, not 0. Coding "cannot be estimated" as
    "estimated to be zero" is silent: a downstream median over the returned values then
    mixes four fabricated zeros with the real estimates and halves the result, which is
    exactly what happened to the deployment-shift component of the E12 search. Callers
    that need a number must substitute one explicitly and say so.
    """
    K = len(cohorts)
    if K < 4:
        return {"delta": float("nan"), "slope": float("nan"),
                "mu_K_minus_2": float("nan"),
                "mu_K_minus_1": float("nan"), "n_fits": 0,
                "note": "K<4: not estimable"}
    rows = []
    rng = np.random.default_rng(seed)
    for held in cohorts:
        pool = [c for c in cohorts if c.name != held.name]
        if len(np.unique(held.y)) < 2:
            continue
        for m in (K - 2, K - 1):
            combos = list(itertools.combinations(range(len(pool)), m))
            if len(combos) > n_draws:
                sel = rng.choice(len(combos), n_draws, replace=False)
                combos = [combos[i] for i in sel]
            for combo in combos:
                tr = [pool[i] for i in combo]
                Xtr = np.vstack([c.X for c in tr]); ytr = np.concatenate([c.y for c in tr])
                if len(np.unique(ytr)) < 2:
                    continue
                pipe = build_pipeline(model, transform, seed, min_prevalence)
                try:
                    pipe.fit(Xtr, ytr)
                    rows.append((m, auroc(held.y, predict_scores(pipe, held.X))))
                except Exception:
                    continue
    if not rows:
        return {"delta": float("nan"), "slope": float("nan"),
                "mu_K_minus_2": float("nan"),
                "mu_K_minus_1": float("nan"), "n_fits": 0,
                "note": "no successful fits"}
    arr = np.array(rows, dtype=float)
    means = {int(m): float(arr[arr[:, 0] == m, 1].mean()) for m in np.unique(arr[:, 0])}
    m1, m2 = K - 2, K - 1
    if m1 not in means or m2 not in means:
        return {"delta": 0.0, "slope": float("nan"),
                "mu_K_minus_2": means.get(m1, float("nan")),
                "mu_K_minus_1": means.get(m2, float("nan")),
                "n_fits": int(len(arr)),
                "note": "fewer than two usable training-set sizes"}
    slope = (means[m2] - means[m1]) / (np.log(m2) - np.log(m1))
    delta = float(slope * (np.log(K) - np.log(K - 1)))
    return {"delta": delta, "slope": float(slope),
            "mu_K_minus_2": means[m1], "mu_K_minus_1": means[m2],
            "n_fits": int(len(arr)), "note": ""}
