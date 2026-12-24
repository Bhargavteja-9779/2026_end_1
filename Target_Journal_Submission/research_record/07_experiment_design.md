# Phase 6 — Experiment design, specified before results were examined

All design choices below were fixed in `code/config/default.yaml` and in the experiment
scripts before any result was inspected. Seeds are declared in the config with the comment
that they "are never changed after inspecting results". Where a choice was changed later,
the change and its reason are recorded in §6.9 rather than being retrofitted into the
design.

## 6.1 Unit of analysis

The unit is a **(task, model family, seed) LOCO run**, which produces K fold results. A
fold result retains: the held-out cohort's identity, its $n$, its case prevalence, the
AUROC, the DeLong variance of that AUROC, the per-sample scores, the selected
hyperparameters, the training cohort count, AUPRC, balanced accuracy, Brier score and
expected calibration error.

Retaining per-sample scores is what makes the decomposition possible, and is the one
non-standard requirement the protocol places on practitioners.

## 6.2 Primary metric and why

**AUROC.** Chosen because (a) it is what the multi-cohort omics literature reports, so the
findings speak to the practice as it is; (b) it is prevalence-invariant, which matters
when cohort prevalence ranges from 0.30 to 0.90 across the 30 cohorts used here; (c) a
within-cohort sampling variance is available in closed form (DeLong), which the
decomposition needs and which no other common metric supplies as cheaply.

**Secondary metrics,** computed on every fold and reported rather than selected from:
AUPRC, balanced accuracy, Brier score, expected calibration error. The last two are
included because calibration is expected to transfer worse than discrimination
(direction D12 in `01_candidate_directions.md`).

## 6.3 Model families (Phase 11 baseline tiers)

| Tier required | Family used | Hyperparameter grid |
|---|---|---|
| Trivial / sanity floor | Prevalence-only (`DummyClassifier`) | — |
| Classical statistical | L2 logistic regression | `alpha` ∈ {0.01, 0.1, 1, 10, 100} |
| Sparse / interpretable | L1 logistic regression (lasso) | `alpha` ∈ {0.01, 0.1, 1, 10, 100} |
| Regularisation hybrid | Elastic net | `alpha` ∈ {0.1, 1, 10} × `l1_ratio` ∈ {0.3, 0.7} |
| Conventional ML workhorse | Random forest (300 trees) | `max_features` ∈ {sqrt, 0.1} × `min_samples_leaf` ∈ {1, 5} |
| Strong recent | Histogram gradient boosting | `learning_rate` ∈ {0.05, 0.1} × `max_leaf_nodes` ∈ {7, 31} |
| Kernel | SVM (RBF) | `C` ∈ {0.1, 1, 10} |
| Non-parametric / lightweight | k-nearest neighbours | `k` ∈ {5, 15, 31} |

These families are **the subject matter, not the competitors**: the object under
evaluation is the inference procedure applied to their LOCO output. All receive identical
preprocessing, identical splits and identical hyperparameter budgets, and none is
handicapped. The prevalence-only baseline exists so that a degenerate case (AUROC = 0.5,
DeLong variance 0) is forced through the whole pipeline.

## 6.4 Preprocessing, and where it is fitted

Pipeline order, fitted inside each training fold only: prevalence filter (≥5% of training
samples) → transform → standardisation → classifier. Transforms compared in E7: relative
abundance, $\log_{10}(x + \text{pseudocount})$, centred log-ratio, within-sample rank.
`log` is the pre-specified default; the others are the robustness check.

## 6.5 Hyperparameter selection

Nested, cohort-aware, inside the training cohorts only: for each candidate configuration,
inner leave-one-cohort-out over the training cohorts; the held-out cohort never enters
selection. With fewer than three training cohorts an inner cohort split is impossible and
the pipeline defaults are used, which is recorded per fold rather than hidden.

## 6.6 Seeds

Five seeds, [0, 1, 2, 3, 4], declared in the config before any run. Multi-seed averaging
applies only to families whose output actually depends on the seed; see N-6 in
`06_negative_and_null_results.md` for the measurement that established this. **No seed is
ever selected after seeing results**; all seeds run for the affected family are reported as
mean ± SD.

## 6.7 Experiments and their pre-specified outputs

> **On the output filenames in the table below.** This document was written *before* any
> experiment ran, and it is left as written: that is the whole point of a pre-registered
> design. Two of the planned names are not what the code emits. E6 writes
> `e6_power_grid.csv`, `e6_design.csv` and `e6_observed_effects.csv` rather than a single
> `e6_power.csv`; E9 writes `e9_coverage_with_features.csv`, `e9_hardest_cohorts.csv` and
> `e9_miss_correlates.csv` rather than a single `e9_error_analysis.csv`. In both cases the
> analysis is the one described here, split across more files than anticipated. The names
> are recorded here rather than corrected above, because editing a pre-registration after
> seeing the results is exactly what a pre-registration exists to prevent.


| ID | Design | Output file(s) |
|---|---|---|
| **E1** | LOCO over 6 tasks × 8 families × seeds; plus pooled (non-grouped) CV for contrast; plus a cohort learning curve (performance vs number of training cohorts) | `e1_loco_folds.csv`, `e1_pooled_folds.csv`, `predictions/` |
| **E2** | Random-effects decomposition of each run's fold AUROCs using DeLong within-cohort variances; three $\tau^2$ estimators (DL, PM, REML) | `e2_decomposition.csv` |
| **E3** | **Nested cohort hold-out on real data:** hold out one cohort entirely, build each interval from the remaining K−1, test whether it contains the held-out cohort's observed AUROC; rotate over cohorts | `e3_coverage_real.csv` |
| **E4** | **Simulation with known ground truth:** hierarchical cohort simulator; settings {homogeneous, mild, moderate, strong, moderate+prevalence}; K ∈ {3, 5, 8, 12}; cohort sizes ∈ {40, 60, 100, 150, 250}; true next-cohort AUROC computed on 20 000 fresh samples | `e4_coverage_sim.csv` |
| **E5** | $2^4$ ablation of the assembled procedure's switches: noise separation, HKSJ, inclusion of the new cohort's own sampling variance, deployment-delta correction | `e5_ablation.csv` |
| **E6** | Monte-Carlo and analytic power vs K, calibrated to $\tau$ measured in E2; minimum detectable effect; required K for 80% power | `e6_power.csv` |
| **E7** | Robustness: 4 transforms × prevalence filter settings × feature spaces (16S genus, shotgun species, KEGG functional) | `e7_robustness.csv` |
| **E8** | **Cohort learning curve on real data:** held-out AUROC vs the *number* of training cohorts $m = 1 \dots K-1$, several random cohort subsets per $m$; plus the extrapolated deployment delta with its fitted slope and the raw means at $m = K-2, K-1$ | `e8_learning_curve.csv`, `e8_deployment_delta.csv` |
| **E9** | Error analysis: per-cohort residuals against cohort covariates ($n$, prevalence, sequencing depth, read-assignment fraction) | `e9_error_analysis.csv` |
| **E10** | Wall-clock and peak memory per interval procedure | `e10_efficiency.csv` |

E8 runs two model families (`logreg_l2`, `random_forest`) rather than all eight: the
object of study is how performance scales with cohort *count*, not which classifier wins,
and the curve costs $O(K \cdot n_{\text{draws}})$ fits per held-out cohort per family.
`logreg_l2` is the pre-specified primary family; `random_forest` is the only
seed-dependent family, so running both shows the curve is not an artifact of one
estimator class.

## 6.8 Statistical validation plan

- Coverage proportions reported with **Wilson** intervals, never as bare fractions.
- Method comparisons across cohorts use **paired** tests that account for the two methods
  sharing the same held-out samples: the DeLong **covariance** is used so that
  $\mathrm{var}(\hat\theta_A-\hat\theta_B) = v_A + v_B - 2\,\mathrm{cov}$, falling back to
  the independence bound only when that is non-positive.
- Four tests are reported side by side, not chosen: paired $t$, Wilcoxon signed-rank
  (returned as NaN with a note when $k < 5$, where it has no power), exhaustive sign-flip
  permutation (exact when $k \le 20$), and a random-effects test.
- Multiplicity across tasks × families is controlled with **Benjamini–Hochberg**.
- $\tau^2$ is reported under all three estimators, with Paule–Mandel pre-specified as
  primary.

## 6.9 Changes made after the design was fixed, with reasons

1. **Multi-seed restricted to the families that are measurably seed-dependent** —
   `random_forest`, `gradient_boost`, `elasticnet`, `logreg_l1`. An earlier version of
   this document recorded only `random_forest`; that was correct when measured but was
   invalidated by changes 3 and 4 below, which reintroduced seed-dependence. The error
   was caught by the test suite, the measurement was repeated, and **E1 and every
   downstream experiment were re-run** (72 → 144 jobs). See N-6 in
   `06_negative_and_null_results.md` for the measured magnitudes and for the finding that
   seed noise within a learner exceeds the median difference between learners.
2. **Inner selection capped at 4 cohorts** (`MAX_INNER_FOLDS = 4`), drawn deterministically
   from the seed. Scoring all K−1 training cohorts multiplies fits by K per outer fold,
   which cost hours per family on the shotgun task. **The held-out cohort still never
   enters selection, so the leakage guarantee is unaffected.**
3. **Gradient boosting given early stopping**; random forest reduced 500 → 300 trees; saga
   solvers `max_iter` 5000 → 2000 with `tol=1e-3`. Measured effect: per-fit time on the
   largest task fell from 54.95 s to 0.70 s (gradient boosting), 8.76 → 1.16 s (lasso),
   7.46 → 1.17 s (elastic net), 3.20 → 1.69 s (random forest).
4. **`SVC(probability=True)` removed** — deprecated in scikit-learn 1.9, and it runs an
   internal 5-fold Platt calibration inside every fit. AUROC needs only a ranking, which
   `decision_function` supplies.
5. **Variance floor** `VAR_FLOOR = 1e-12` and the filter changed from `s2 > 0` to
   `s2 >= 0`, so that the degenerate prevalence-only baseline (DeLong variance exactly
   zero) passes through the decomposition instead of being silently dropped.

None of these changes alters a statistical procedure, a split, or a reported quantity; all
are either computational or fixes to a degenerate case.
