# Phase 5 — Contribution statement and research questions

## 5.1 One-sentence contribution

Leave-one-cohort-out cross-validation has become the recommended evaluation protocol in
multi-cohort omics, but its output is summarised with statistics borrowed from i.i.d.
cross-validation; this work determines what those summaries actually estimate, decomposes
the observed cross-cohort performance spread into between-cohort heterogeneity and
within-cohort sampling noise on 30 real cohorts, measures the calibration of candidate
next-cohort intervals at the cohort counts that actually occur, quantifies how many
cohorts a cross-cohort method comparison needs, and quantifies the train-size pessimism of
the protocol relative to the model that is actually deployed.

## 5.2 Contribution, itemised

**C1 (conceptual).** A statement of which estimand each commonly reported LOCO summary
targets — the mean over a cohort population, the next cohort's performance, or the
deployed model's next-cohort performance — and of the consequences of substituting one for
another. *Falsifiable component:* the claim that a confidence interval for the mean does
not cover the next cohort's performance at its nominal rate.

**C2 (empirical).** A heterogeneity-vs-noise decomposition of cross-cohort performance
spread, computed from by-products the protocol already produces (per-fold per-sample
scores → DeLong within-cohort variance), reported for every task × model family.

**C3 (empirical).** The measured calibration of candidate next-cohort interval procedures
at K = 3–12, both on real cohorts (nested cohort hold-out) and in a hierarchical simulator
with known ground truth.

**C4 (practical).** A cohort-count power analysis: the number of cohorts required to
detect a given cross-cohort performance difference, and the minimum detectable difference
at a reader's own K, calibrated to the $\tau$ values measured in C2.

**C5 (empirical).** The magnitude and direction of LOCO's train-size bias relative to the
deployed (all-K-cohort) model, with an estimator of the correction.

> **Scope caveat, added in revision.** On real data C5 rests on **two of the eight model
> families** (L2 logistic regression and random forest) across the six tasks - the twelve
> rows of `results/e8_deployment_delta.csv` - not on twelve of the 42 task-family
> combinations. The learning-curve estimate needs O(K^2) extra fits per combination, which
> is why it was restricted; the restriction is a limitation of C5 and is now stated in the
> manuscript's Limitations (xii) as well as here. Four of the twelve are the two
> three-cohort tasks, where the one-step extrapolation does not exist; they are recorded as
> not estimable (NaN), not as zero.

**C6 (artifact, secondary).** A next-cohort interval procedure for LOCO output assembled
from published components, with a component ablation that reports which parts matter and
which do not.

## 5.3 Research questions, each bound to one experiment

| RQ | Question | Experiment | Pre-specified outcome measure | Decides |
|---|---|---|---|---|
| **RQ1** | What does the LOCO mean estimate, and does a confidence interval for it behave as a next-cohort statement? | E3 (real, nested cohort hold-out) + E4 (simulation, known truth) | Empirical coverage of the held-out / next cohort's performance, by procedure, with Wilson intervals | C1 |
| **RQ2** | How much of the observed cross-cohort spread is between-cohort heterogeneity and how much is within-cohort sampling noise? | E2 (decomposition on all tasks × models) | $\tau^2$, $I^2$, $Q$ and $p$, and the noise share $\bar{s}^2/(\tau^2+\bar{s}^2)$ | C2 |
| **RQ3** | Are next-cohort intervals informative at the cohort counts that actually occur? | E3 + E4 | Interval width and coverage as a function of K; fraction of intervals that span most of the metric's range | C1, C3 |
| **RQ4** | How many cohorts does a cross-cohort method comparison need? | E6 (Monte-Carlo and analytic power), calibrated by E2's $\tau$ | Power at nominal $\alpha$ vs K; minimum detectable effect at each K; required K for 80% power | C4 |
| **RQ5** | By how much does LOCO understate the performance of the model that is actually deployed? | E1 (cohort learning curve) + E4 (simulation with known truth) | $\hat\Delta$ = extrapolated gain from K−1 to K training cohorts; in simulation, LOCO mean minus true next-cohort AUROC | C5 |

Supporting experiments, each tied to a stated purpose rather than added for volume:

| Experiment | Purpose | Which claim it defends |
|---|---|---|
| **E1** | The LOCO run itself: 6 tasks × 7 model families × seeds, with per-fold per-sample scores retained, plus pooled-CV contrast and the cohort learning curve | Supplies the inputs for E2, E3, E5, E9, E10 and RQ5 |
| **E5** | Ablation of the assembled procedure's four switches ($2^4$ combinations) | C6; identifies non-components honestly |
| **E7** | Robustness to preprocessing (4 transforms), prevalence filter, and feature space (16S genus vs shotgun species vs KEGG) | That C2/C3 are not artifacts of one pipeline |
| **E9** | Error analysis: which cohorts are the outliers, and what cohort-level covariates (n, prevalence, sequencing depth, read-assignment fraction) explain the residual spread | Keeps C2 from being a black box; required by Phase 18 |
| **E10** | Efficiency: wall-clock and memory of each procedure | That C6 is deployable |

## 5.4 Pre-specified falsification conditions

Recorded **before** results were examined, so that the outcome could not be reinterpreted
afterwards:

- **C1 fails** if a t-based CI for the mean covers the held-out cohort's performance at
  approximately its nominal rate in both E3 and E4.
- **C2 is uninteresting** if the noise share is consistently above ~70%, i.e. if reported
  spreads are mostly sampling noise — then the right advice is simply "use bigger cohorts"
  and no decomposition is needed.
- **C3 fails** if some procedure is both calibrated and informative at K = 3–5, in which
  case the paper becomes a recommendation of that procedure rather than a warning.
- **C4 fails** if 80% power is reached at K ≤ 5 for differences of the size papers claim.
- **C5 fails** if $|\hat\Delta|$ is below ~0.005 AUROC at all K, i.e. negligible.

## 5.5 Outcomes against those conditions (filled in after the experiments ran)

Recorded here for audit; the numbers are in the results files and are reproduced in the
manuscript with their sources.

- **The undercoverage hypothesis was refuted.** The pilot showed naive LOCO t-intervals
  were calibrated or conservative, not anticonservative. The claim was deleted. C1 was
  narrowed to what survives: the CI-for-the-mean is not a next-cohort statement, and this
  shows up as poor coverage *of the next cohort* specifically, not as general
  anticonservatism.
- **C2 held strongly.** On CDI/logistic regression, $\tau = 0.187$, $I^2 = 0.87$,
  $Q = 15.09$ ($p = 0.0005$), noise share ≈ 9%. Heterogeneity dominates sampling noise,
  which is the opposite of the "uninteresting" condition.
- **C3 held.** At K = 3 every honest procedure produced intervals spanning essentially the
  whole of [0,1] after clipping. One procedure (percentile bootstrap over cohorts) looked
  narrow but is anticonservative by construction, since it cannot exceed the observed
  range.
- **C5 held, against expectation.** The train-size bias was expected to be negligible; at
  K = 3 the LOCO mean sat ~0.04–0.05 AUROC below the true next-cohort performance of the
  deployed model, closing by K = 5. That is the same order as the effect sizes
  cross-cohort comparisons claim to detect.
- **C6 was reduced by its own ablation.** HKSJ, one of the four switches, is algebraically
  redundant under a Paule–Mandel $\tau^2$ and is reported as a non-component.
