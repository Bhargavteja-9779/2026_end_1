# Negative, null and reversed results

A standing record of every finding that went against the project's own interest, kept so
that none of them can quietly disappear between here and the manuscript. Each entry states
what was expected, what was found, how it was verified, and what was changed as a result.
Everything here appears in the manuscript; nothing here is confined to this file.

---

## N-1. The central hypothesis was refuted by its own pilot

**Expected.** Naive LOCO intervals (mean ± t·SE over folds) would undercover the next
cohort's performance, because they ignore between-cohort heterogeneity.

**Found.** They do not. Pilot simulation, three heterogeneity settings:

| τ | mean shift | bias of LOCO mean | CI coverage | PI coverage (new cohort) |
|---|---|---|---|---|
| 0.00 | 0.0 | −0.003 | 0.95 | 1.00 |
| 0.25 | 0.4 | −0.003 | 0.93 | 0.98 |
| 0.50 | 0.8 | −0.008 | 0.91 | 0.99 |

Naive intervals were calibrated or *over*-covering across the board.

**Change made.** The undercoverage claim was deleted from the project, not reworded. The
surviving claim is narrower and is the one the evidence supports: a confidence interval
for the *mean* is not a statement about the *next cohort*, and the two diverge as K grows.
The paper's framing moved from "naive intervals are anticonservative" to "the reported
summary answers a different question from the one readers ask of it".

**Why it is in the manuscript.** A reader who suspects naive intervals undercover deserves
to be told that, at least in this simulator, they do not. Suppressing this would leave the
field with a false worry in place of the real one.

---

## N-2. HKSJ is algebraically redundant under Paule–Mandel

**Expected.** The Hartung–Knapp–Sidik–Jonkman small-$k$ correction would widen the
interval usefully at K = 3–9, and would be one of the assembled procedure's working parts.

**Found.** Under a Paule–Mandel $\tau^2$ the HKSJ standard error equals the
inverse-variance standard error *exactly*. PM solves $\sum w_i(\theta_i-\mu)^2 = k-1$ by
construction, so

$$\mathrm{SE}^2_{\mathrm{HKSJ}} = \frac{1}{k-1}\cdot\frac{\sum w_i(\theta_i-\mu)^2}{\sum w_i} = \frac{1}{k-1}\cdot\frac{k-1}{\sum w_i} = \frac{1}{\sum w_i} = \mathrm{SE}^2_{\mathrm{IV}}.$$

**Verified.** Numerically the ratio was 1.0000 in every PM case tested across
$k \in \{3,5,8,12\}$. Under DerSimonian–Laird and REML — which do not solve that equation
— the ratio reached 1.0599 and 1.0646 respectively, confirming the identity is specific to
PM and not an implementation artifact. Locked in by the unit test
`test_hksj_equals_inverse_variance_under_paule_mandel`.

**Change made.** HKSJ is reported as a **non-component** of the proposed procedure rather
than as a contribution. The ablation (E5) reports it as having exactly no effect in the PM
configuration, which is the honest result, and the manuscript explains why rather than
leaving a null row unexplained.

---

## N-3. Honest next-cohort intervals are near-vacuous at realistic K

**Found.** At K = 3 every procedure that is calibrated produces intervals spanning
essentially all of [0,1] after clipping to the metric's range.

**Not suppressed.** This is reported as a primary finding (RQ3) rather than buried, even
though "our recommended interval is uninformative" is not a flattering headline. The
constructive counterpart is RQ4: the paper tells a reader how many cohorts would make the
interval informative.

---

## N-4. The percentile bootstrap over cohorts looks narrow and is wrong

**Found.** On CDI/logistic regression (AUROCs 0.791, 0.494, 0.879) the percentile
bootstrap over cohorts returned [0.494, 0.879] — narrow and reassuring. It cannot extend
beyond the observed range of K cohort estimates, so at small K it is anticonservative by
construction. Observed coverage in the E4 subset run was 0.00–0.50 against a nominal 0.95.

**Reported as a warning**, not omitted, because it is the procedure a practitioner is most
likely to reach for.

---

## N-5. Deployment bias was expected to be negligible and is not

**Expected.** Training on K−1 instead of K cohorts would cost a negligible amount of
performance.

**Found.** In the E4 subset run, at K = 3 the LOCO mean sat well below the deployed
model's true next-cohort AUROC: 0.7372 vs 0.7835 (homogeneous), 0.7220 vs 0.7481 (mild),
0.6327 vs 0.6815 (moderate). The gap closed by K = 5 (0.8076 vs 0.8069).

**Consequence accepted.** This cuts *against* a simple reading of the paper's other
results — it means LOCO is pessimistic at the same time as its intervals are
uninformative — and it is reported in that form rather than being framed only as a
correction the paper offers.

---

## N-6. A performance optimisation silently broke the seed-invariance claim

**First measurement.** Before the speed work, only `random_forest` varied with the seed
(max |difference| 2.33e-02 in LOCO AUROC); every other family reproduced its fold AUROCs
to exactly 0.00e+00. Multi-seed runs were therefore restricted to `random_forest`.

**What went wrong.** Three later changes, all made for speed, reintroduced
seed-dependence and the original measurement was not repeated:
`HistGradientBoostingClassifier(early_stopping=True, validation_fraction=0.15)` draws a
*random* validation split on every fit, and loosening the saga solvers to `tol=1e-3`
stopped them converging to a common point despite saga's randomised coordinate order.
A full E1 run completed on the stale assumption before the test suite was re-run and
failed.

**Re-measured** on `crc_16s` over seeds {0, 1, 2, 11} — largest per-fold AUROC spread
across seeds, and SD of the mean LOCO AUROC across seeds:

| Family | max fold spread | SD of mean |
|---|---|---|
| Random forest | 0.0886 | 0.0132 |
| Gradient boosting | 0.0611 | 0.0124 |
| Elastic net | 0.0010 | 0.0001 |
| L1 logistic regression | 0.0007 | 0.0000 |
| L2 logistic regression, SVM, kNN, prevalence | 0.0000 | 0.0000 |

**Change made.** All four non-zero families were added to `STOCHASTIC_MODELS` and **E1
was re-run from scratch** (72 → 144 jobs), together with every downstream experiment that
consumes it. No threshold had to be argued for, because the two marginal families are run
over all seeds as well. Two tests now guard the claim in both directions: deterministic
families must reproduce bitwise, declared-stochastic families must actually vary, and the
measured magnitudes above are asserted so the regression cannot recur silently.

**A result in its own right.** A change of random seed alone moves a fold's AUROC by up
to 0.089 for random forest and 0.061 for gradient boosting. The median absolute
difference *between model families* in this corpus is 0.048. **Seed noise in a single
learner is therefore larger than the typical difference between learners that
cross-cohort comparisons are used to adjudicate** — an independent route to the same
conclusion as the power analysis (RQ4), and one that costs nothing to check.

---

## N-6b. The proposed procedure does not beat the naive t prediction interval

**Expected.** The assembled next-cohort procedure (NCPI) would improve on the naive
t prediction interval over cohort estimates, which is why it was assembled at all.

**Found.** It does not. On 264 real-data next-cohort evaluations (E3, nominal 95%,
non-trivial model families):

| Procedure | Coverage | Wilson 95% CI | Mean width |
|---|---|---|---|
| Naive CI for the mean | 0.663 | 0.604–0.717 | 0.195 |
| Cohort percentile bootstrap | 0.667 | 0.608–0.721 | 0.201 |
| Random-effects PI | 0.909 | 0.868–0.938 | 0.453 |
| Random-effects PI (HKSJ) | 0.909 | 0.868–0.938 | 0.453 |
| **Naive t prediction interval** | **0.966** | **0.937–0.982** | **0.464** |
| **NCPI (proposed)** | **0.970** | **0.941–0.985** | **0.598** |

NCPI buys **+0.4 percentage points of coverage for +29% width**, and the two Wilson
intervals overlap almost completely. The elaborate procedure is not distinguishable from
the simple one on coverage, and is strictly worse on width.

**Change made.** The paper's recommendation is now the *simple* procedure: report a
t prediction interval over the per-cohort estimates. NCPI is reported as an assembled
procedure that **failed to improve on it**, with the ablation (E5) explaining which
components add width without adding coverage. The contribution is therefore the diagnosis
and the recommendation, not a new estimator — which is what the evidence supports.

**Why this is reported rather than buried.** A paper that proposes a method and then shows
its own method is unnecessary is less flattering and more useful than one that reports a
0.4-point coverage gain as a win.

---

## N-6c. The CI for the mean gets *worse* as cohorts accumulate

**Found.** Coverage of the next cohort by the naive CI for the mean, by the number of
cohorts the interval was built from (E3, real data):

| $k$ used | 3 | 4 | 5 | 8 |
|---|---|---|---|---|
| Naive CI for the mean | 0.864 | 0.691 | 0.621 | **0.586** |
| Cohort percentile bootstrap | 0.545 | 0.564 | 0.697 | 0.758 |
| Naive t prediction interval | 0.977 | 0.982 | 1.000 | 0.929 |

This is the predicted mechanism made visible: the CI narrows toward the mean as $k$ grows
while next-cohort uncertainty stays at $\tau$, so **collecting more cohorts makes the CI a
worse next-cohort statement, not a better one.** The trend is stronger evidence for C1 than
the pooled number, and it is the opposite of the intuition that more data makes a reported
interval safer.

---

## N-7. Literature coverage is incomplete and the limitation is real

Springer/BMC journal pages were unreachable from this environment (301 → 303 to an
identity endpoint) and the JCR itself is paywalled. A systematic review was not performed.
This is stated as a limitation in the gap analysis and the manuscript, and it is the basis
of the "medium" residual novelty risk recorded in `04_novelty_defense.md` — it is not
papered over with a claim of exhaustive search.

---

## N-8. R could not be installed, so one planned dataset was dropped

`apt-cache policy r-base-core` returned `Candidate: none`, so `curatedMetagenomicData` was
unavailable. The planned additional shotgun cohorts from that resource were dropped and
replaced by the Wirbel et al. mOTUs2 profiles, which are distributed as plain TSV. The
dropped plan is recorded rather than silently replaced.
