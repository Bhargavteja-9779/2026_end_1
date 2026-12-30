# Response to Review 1 — Methodology and significance

We thank the reviewer. Thirteen of the fourteen findings are accepted in full and one
(F1.3) is accepted with one sub-request disputed as not computable on real data. Every
number below is recomputed from a file in `results/` by `code/scripts/audit_claims.py`;
none is typed by hand. The gate output is at the end.

## Two conclusions changed. Both are stated before the point-by-point replies.

**1. A sub-conclusion of §3.4 reversed, in the paper's favour, and the reviewer's
diagnosis of F1.4 understated it.** The submitted version reported that "six variants do
land closer to nominal" than the simple $t$ prediction interval, the best reaching 0.939,
and invited a reader who values calibration over width to prefer one of them. **There are
no such variants: of all 19 procedures searched, none is closer to nominal than the simple
$t$ prediction interval.** The review predicted the prevalence baseline inflated the
coverages; it did more than that. The baseline's interval has width 0 at exactly 0.5
against a realised AUROC of exactly 0.5, so it is covered **24 of 24** times by every
procedure *without* a deployment shift and **0 of 24** times by every procedure *with* one:

```
results/e12_component_search.csv, model == "prevalence"
  naive_pi                          n=24  covered=24  mean_width=0.0000
  variant[none]                     n=24  covered=24  mean_width=0.0000
  variant[delta]                    n=24  covered= 0  mean_width=0.0000
  variant[hksj+s2new+delta]         n=24  covered= 0  mean_width=0.0000
  variant[noise+hksj+s2new+delta]   n=24  covered= 0  mean_width=0.0000
```

The contamination therefore ran in **opposite directions for the two halves of the
search**, deflating precisely the six deployment-shift variants, and those six were exactly
the "six variants closer to nominal". The finding was an artefact of the baseline. §3.4 now
says so explicitly, Supplementary §S4 item 4 records it as REVERSED, and the audit helper
`_e12_closer` carries the explanation in its docstring so the number cannot drift back
silently.

**2. A claim in §3.13 did not survive.** The transcriptome corpus was called "more
heterogeneous" than the microbiome corpus on the strength of $\hat\tau$ 0.0605 against
0.0306. The 0.0306 was the stale figure of F1.10 *and* a different quantity. The
like-for-like comparator (E2, Paule–Mandel, AUROC scale, baseline excluded, median over
task–family combinations) is **0.0591**, so the two corpora's $\hat\tau$ are close to
equal and that part of the claim is withdrawn. What replicates, and is now what §3.13
claims, is the *composition* of the spread: median $I^2$ 0.867 against 0.570, noise share
0.216 against 0.485. The old explanation of why the confidence interval under-covers less
badly on the transcriptome corpus was wrong in both halves — the transcriptome confidence
interval is in fact **narrower** at the matched cohort count (0.210 against 0.254) — and is
replaced by an explicit statement that we have no mechanism the data supports.

Two further results run against the paper's own preferences and are reported as such: the
naive confidence interval under-covers $\mu$, the estimand it targets (F1.2), so the
recipe's "or beside" permission is withdrawn; and the logit-scale interval's width
advantage does not replicate on the second corpus (F1.7).

---

## F1.1 [major] The real-data cohort-count trend is confounded with task — **ACCEPTED**

Confirmed. The nested design fixes the cohorts available to an interval at $K-1$ per task
and no two tasks share a $K$, so each column of the §3.3 trend table is one task. The
confound runs the right way to manufacture the result: the $K$=3 column is Crohn's
($\hat\tau = 0.000$, noise share 1.000) and the $K$=8 column is shotgun CRC
($\hat\tau = 0.058$, $I^2 = 0.583$).

Rather than only weaken the claim, we built the de-confounded design the review implied.
**New experiment E15** (`code/experiments/e15_within_task_k.py`) reads the inner LOCO
estimates E3 already computes for each held-out cohort and rebuilds every interval from a
random subset of $K'$ of them, holding task, assay, feature space, model, seed and target
fixed while varying only the cohort count. Twenty subsets per $(row, K')$, seeded
deterministically from a CRC-32 of the row key; no model is refitted, so the deployed model
the interval is judged against is identical at every $K'$.

**The trend survives the de-confounding.** On the nine-cohort shotgun task the naive
confidence interval falls monotonically:

| $K'$ | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| Naive CI for the mean | 0.823 | 0.734 | 0.640 | 0.570 | 0.540 | **0.488** |
| Naive $t$ prediction interval | 0.940 | 0.942 | 0.938 | 0.936 | 0.946 | 0.947 |
| Naive $t$ PI, logit scale | 0.950 | 0.956 | 0.956 | 0.959 | 0.964 | 0.966 |
| Cohort percentile bootstrap | 0.464 | 0.571 | 0.624 | 0.663 | 0.700 | 0.729 |

with the same monotone decline in obesity (0.843 → 0.705 → 0.572) and 16S CRC
(0.861 → 0.687). So the claim is right and the evidence originally offered for it was not.
§3.3 states the confound under the table, removes the phrase "the decisive observation",
and attributes the trend to E15 and the simulation; the Abstract and Key Points do the
same. New **Table 14**; new tests; new result files `results/e15_within_task_k.csv` and
`results/e15_within_task_summary.csv`. **Limitation (xiii)** records what E15 deliberately
excludes: a model trained on three cohorts would also be a worse model, and only E4 carries
that second effect.

## F1.2 [major] The estimand $\mu$ is never validated — **ACCEPTED, and it goes against us**

Confirmed: no result file recorded coverage of $\mu$. E4 and E11 now draw a fresh-cohort
oracle estimate of $\mu$ per replicate — the true next-cohort AUROC of a model trained on
$K-1$ cohorts, which is the training size of every LOCO fold estimate — and
`annotate_estimand_coverage` in `code/src/statistics/intervals.py` scores every interval
against it. The insertion point is after all RNG-consuming code, so no previously published
E4 or E11 number moved.

**The naive confidence interval under-covers $\mu$ as well**, at every $K$:

| $K$ | 3 | 5 | 8 | 12 |
|---|---|---|---|---|
| E4 coverage of $\mu$, naive CI | 0.883 | 0.896 | 0.891 | 0.918 |
| E11 coverage of $\mu$, naive CI | 0.874 | 0.878 | 0.895 | 0.907 |

against a nominal 0.95, reproduced independently by the two simulators. Unlike the
next-cohort shortfall it does **not** grow with $K$ — the interval is consistent for $\mu$
and merely too narrow by a roughly constant factor, the dependence the cross-validation
literature predicts for folds that share training data. We now say so: the sentence this
interval supports is "approximately right about the population of cohorts, badly wrong
about the next one", and **the recipe's "or beside" permission in §4 is withdrawn**,
because reporting the confidence interval alongside the prediction interval offers a reader
a second number that is not reliable for its own estimand either. New **Table 13** reports
all three estimands; Figure 7 gains a $\mu$ row. Twelve new registered claims.

## F1.3 [major] Procedures with different targets ranked on one scale; §4 mis-attributes — **ACCEPTED, with fix (b) disputed as not computable**

Confirmed on all three counts.

- **Target column.** Tables 3, 11 and 12 now carry a Target column drawn from the result
  files' own `target` field, and §3.3 opens with a paragraph stating why it is not
  decoration. `PROCEDURE_TARGET` in `intervals.py` makes the mapping a single source of
  truth, pinned by a test that every registered procedure declares a target.
- **§4 re-attribution.** The paragraph now attributes the random-effects PI's 0.888 and
  0.870 to the omitted $s^2_{\text{new}}$ term (estimand), citing §3.5's own ablation
  (0.867 → 0.984 for $s^2_{\text{new}}$ alone, versus $< 10^{-3}$ for HKSJ), and names the
  old $\hat\tau^2$ explanation as wrong.
- **§3.5 component C.** Recast as a choice of estimand rather than a tuning win, in the
  words the review suggested.

**Disputed, narrowly:** fix (b), "report both coverages for every procedure in both
designs", cannot be done in the real-data design. $\theta_{K+1}$, the next cohort's *true*
performance, is unobservable there — the realised AUROC of a finite cohort is all that
exists — which is precisely why the simulation arm exists. We have therefore done fix (a):
Table 13 reports coverage of all three estimands for all eight procedures in simulation,
where the truth exists, and the real-data tables carry the Target annotation so no reader
can read them as one leaderboard. We believe this satisfies the finding; we note the
limitation rather than claim a coverage we cannot measure.

## F1.4 [major] The component search includes a degenerate baseline that E3 excludes — **ACCEPTED**

Confirmed, and worse than described; see the reversal above. `e12_component_search.py` now
filters `model != "prevalence"` before summarising, exactly as `e3_coverage_real.py:115`
always did. E12 re-ran in full (426.9 s, seeds unchanged).

| | submitted (576 rows) | corrected (552 rows) | E3, Table 3 |
|---|---|---|---|
| `naive_pi` coverage | 0.9705 | **0.9692** | **0.9692** |
| `naive_ci` coverage | 0.6267 | **0.6105** | **0.6105** |
| procedures closer to nominal | 6 | **0** | — |
| best variant | 0.939 | 0.976 (25.4% wider) | — |
| `beats_naive_pi` | 0 | 0 | — |

The two designs now agree **exactly** where they previously disagreed with no
reconciliation, which is the strongest available check that the filter is the whole
explanation. A unit test pins the two denominators together so they cannot separate again.
The same contamination was present in `e13_tb_decomposition.csv`; excluding the baseline
there moves only the median $I^2$ (0.8555 → 0.8672) and leaves $\hat\tau$ 0.0605, noise
share 0.2155, mean AUROC 0.788 and the PI/CI ratio 2.4813 unchanged. E13 re-ran in full
(1221.4 s).

## F1.5 [major] "The ordering of the six procedures is unchanged" is self-contradicted — **ACCEPTED**

Confirmed. The transcriptome ordering is ncpi > naive_pi > re_pi > naive_ci > bootstrap_pi;
the microbiome ordering is ncpi > naive_pi > re_pi > bootstrap_pi > naive_ci. The bottom
two swap. The sentence is replaced throughout (§3.13, Abstract, Key Points, Figure 14
title) with what actually replicates: **the grouping is unchanged** — prediction intervals
above random-effects intervals above the confidence interval and the bootstrap — **the
confidence interval again under-covers, and the two weakest procedures exchange places.**

## F1.6 [major] The power numbers use the test the section calls uninformative, unnamed — **ACCEPTED**

Confirmed: every MDE row in `results/e6_design.csv` carried `test=random_effects_hksj` and
the manuscript named no test. `e6_power_design.py` now loops over both tests for the MDE and
the required cohort count (seeds unchanged: `11_000 + k`, `12_000`), and §3.6 prints both
rows with the paired $t$ as primary because it is the one that holds its nominal level.

| cohorts $K$ | 3 | 5 | 8 | 9 | 12 | 20 |
|---|---|---|---|---|---|---|
| paired $t$ (primary) | **0.170** | 0.085 | 0.060 | 0.055 | 0.045 | 0.035 |
| random-effects HKSJ | 0.175 | 0.090 | 0.065 | 0.060 | 0.050 | 0.035 |

They agree to within 0.005 everywhere and the required cohort count is 53 against 54 at
$\Delta = 0.02$ and identical at 0.05 and 0.10, so **no design conclusion changes** — but
the manuscript now says which test each figure comes from.

Two further corrections the finding exposed, both ours and neither in the review:

- **The same defect was in the audit.** `mde()` and `required_k()` in `audit_claims.py`
  took `.iloc[0]`, and `frac_below_mde()` built its $k \to$ MDE map with `set_index("k")`,
  which once the file carried two tests silently kept the last row — so the audit had been
  reporting the random-effects figure under a label that named no test. All three now
  require the test as an argument and raise if the lookup is not unique. The headline
  "86% below the MDE at their own $K$" is 85.6% under the paired $t$ and 86.1% under the
  random-effects test, so it survives either way, but §3.6 now says which.
- **"Correspondingly negligible power" was too strong** and is removed. The measured cost
  at $K=3$ is 0.006 against the paired test's 0.160 at $\Delta = 0.05$ and 0.176 against
  0.458 at $\Delta = 0.10$, converging at $\Delta = 0.15$ (0.652 against 0.726). The honest
  statement is that the random-effects test is not useless at small $K$; it is unusable at
  the effect sizes this literature actually tests, the median observed difference being
  0.031.

## F1.7 [major] The prediction interval the cited literature prescribes is never evaluated — **ACCEPTED, with a mixed result**

Confirmed: the manuscript cited `riley2016external` and `snell2018scale` for the prediction
interval while evaluating only the AUROC-scale form, which neither prescribes. Two arms
were added to `code/src/statistics/intervals.py` and scored by **every** design (E3, E4,
E11, E12, E13, E15):

- `naive_pi_logit` — the $t$ prediction interval formed on the logit scale and
  back-transformed;
- `re_pi_logit` — the HTS interval with the within-cohort DeLong variances carried to the
  logit scale by the delta method.

| | coverage | mean width | truncated |
|---|---|---|---|
| `naive_pi` (microbiome) | 0.969 [0.920–1.000] | 0.462 | 0.225 |
| `naive_pi_logit` (microbiome) | 0.971 [0.938–0.995] | 0.438 | **0.000** |
| `naive_pi` (transcriptome) | 0.906 [0.804–1.000] | 0.451 | — |
| `naive_pi_logit` (transcriptome) | 0.891 | 0.502 | **0.000** |

**The calibration is indistinguishable and the width advantage does not replicate.** The
logit form is 5% narrower on the microbiome corpus and 11% *wider* on the transcriptome
one, where the median AUROC is higher (0.788 against 0.716) and the transform stretches
more. In simulation the two agree to within 0.0084 at every $K$ for all three estimands.
What does replicate, by construction, is that it is **never truncated** — 0.000 against
0.225 on real data and 0.000 against 0.343 at $K=3$ in simulation — which is the basis of
the new recommendation below four cohorts. We therefore keep the AUROC-scale interval as
the default (one line from quantities already in front of the reader) and recommend the
logit form where degeneracy matters, and we say in §3.3 and Supplementary §S2.3 that the
scale does not decide calibration. Ten new numbers in §S2.3 are gated by
`check_package_docs.py`, since the supplement being ungated is part of what produced F1.10.

## F1.8 [moderate] Clipping rate never reported, and clipped intervals cover by construction — **ACCEPTED**

Confirmed, and the result is strong enough to change the recipe. `e3_coverage_real.py` now
records `clipped`, `wide` (> 0.5) and `miss_direction` per row, and the summary carries
per-cohort-count rates. New **Table 15**.

| at $K=3$ | truncated | wider than 0.5 | coverage |
|---|---|---|---|
| Next-cohort PI (assembled) | **1.000** | **1.000** | 1.000 |
| Random-effects PI | **1.000** | — | — |
| Naive $t$ prediction interval | 0.272 | 0.467 | — |
| Naive CI for the mean | 0.000 | — | — |

The assembled procedure's apparently perfect 1.000 at three cohorts is produced *entirely*
by intervals that are the whole of $[0,1]$. §3.3 states the consequence: **below about four
cohorts the recommended interval is not worth computing on the AUROC scale** — report the
per-cohort estimates, $K$ and the decomposition, or use the logit-scale form, which cannot
degenerate. The confidence interval is never truncated, because it is never wide enough to
be. The same rates are reported in simulation (naive $t$ PI 0.343 at $K=3$, assembled
1.000, logit-scale 0.000).

## F1.9 [moderate] The deployment shift was calibrated with non-estimable cases as zero — **ACCEPTED**

Confirmed. `estimate_deployment_delta` returned `0.0` for $K < 4$ and for failed fits, so
E12 took the median over twelve rows including four structural zeros and tested component D
at 0.0030 instead of the 0.0118 §3.8 reports — a factor of four low. The function now
returns `float("nan")` with the reason recorded, the three callers that need a number guard
with `if not np.isfinite(delta)`, and E12 takes the median over the **estimable** rows only,
logging `E12: deployment shift from 8 estimable of 12 E8 rows, delta=0.01175`. E8 re-ran in
full (414.9 s) and reproduced every estimable delta exactly; the four non-estimable rows are
now blank with their note preserved.

We also added the sensitivity sweep the finding invites
(`results/e12_delta_sensitivity.csv`, grid fixed before the run):

| $\delta$ | 0 | 0.0030 | 0.0118 (measured) | 0.0245 |
|---|---|---|---|---|
| coverage | 0.9764 | 0.9764 | 0.9783 | 0.9783 |
| mean width | 0.5887 | 0.5878 | 0.5846 | 0.5795 |

**Component D contributes nothing at any shift the study measures** — the submitted
conclusion, now reached for the right reason. (Cosmetic defect found and fixed in passing:
`is_delta_used` compared the grid value to the measured 0.011752 exactly and so flagged no
row; the tolerance is now 5e-4.)

## F1.10 [moderate] Main text and supplement disagree on the same comparison — **ACCEPTED**

Confirmed, and the main text was the wrong one. The canonical E7 subset (paired,
de-duplicated, one knob varied) gives **n = 60** configurations and medians **0.0572**
(DeLong), **0.0581** (bootstrap), **0.0583** (Hanley–McNeil), with a largest paired
difference of 0.0133. The submitted §3.7 triple 0.0306 / 0.0314 / 0.0317 reproduces **no**
consistent subset of E7 — the raw-table medians are 0.0488 / 0.0546 / 0.0548 — so it was
stale from a superseded run, not a different pooling. It had also propagated to §3.13,
where the transcriptome $\hat\tau$ was compared "against 0.0306"; that is the second
conclusion change above. Both locations are corrected and `src/statistics/views.py` now
holds one canonical `e7_variance_estimator_table`, imported by both `audit_claims.py` and
`check_package_docs.py`, so the two cannot drift.

**Why the audit did not catch it, and what now closes the gap.** The three numbers had **no
registered claim at all**. `CLAIMS` is a hand-maintained allowlist, so a printed number
with no entry is not verified — it is unexamined — and the script reported 111/111 while
three figures were wrong by a factor of two. Per-number coverage cannot be decided
automatically, but per-section coverage can, so `audit_claims.py` now **fails `--strict` if
any numbered Results subsection has no registered claim**, and prints which. Running it
immediately exposed §3.11 and §3.12 as entirely unaudited; both now have claims (HIV family
means 0.345–0.446, worst fold 0.222, 4 of 69 above 0.5, seven families; simulated
deployment bias 0.0245). A test,
`test_the_claim_audit_fails_when_a_results_subsection_has_no_claim`, patches out the §3.11
claims and asserts the gate exits 1. The claim count is now 198.

## F1.11 [moderate] "PI" means three procedures within §3.2, and the width penalty is the rejected one's — **ACCEPTED**

Confirmed. `pi_over_ci_width` in `e2_decomposition.csv` was the random-effects ratio
(1.1233–3.4705, median 2.2827), the §3.2 table's "median PI width" column was the naive $t$
PI (e.g. cdi 0.9406, printed as 0.940), and `tables.py` Table 2 used `ncpi_width` — a third
interval. E2 now emits three explicitly named columns (`re_pi_over_ci_width`,
`naive_pi_over_ci_width`, `ncpi_over_ci_width`), every width column and caption in §3.2 and
Table 2 names its procedure, and the headline ratio is the **recommended** interval's:
**1.28–3.16, median 2.33**, with the random-effects ratio (1.12–3.47, median 2.28) reported
beside it. The cdi value is corrected 0.940 → 0.941.

## F1.12 [moderate] Methods omits the feature that makes the design an estimand-3 test — **ACCEPTED, and its prediction is confirmed**

Confirmed. §2 "Judging the procedures" now states the two-level nested structure — the
interval's centre is built from the inner LOCO estimates while the model it is judged
against is trained on all $K-1$ remaining cohorts — and that the centre is therefore low by
the deployment gain of §3.8. That predicts the misses should be asymmetric **upward**,
which was never checked. It is now (`results/e3_miss_direction.csv`):

| | misses above | misses below | share above |
|---|---|---|---|
| Naive CI for the mean | 130 | 85 | 60.5% |
| Cohort percentile bootstrap | 137 | 59 | 69.9% |
| Random-effects PI | 46 | 16 | 74.2% |
| Naive $t$ prediction interval | 6 | 11 | 35.3% |

The prediction holds for the three under-covering procedures. §3.3 reports it with the
consequence the reviewer would want stated: **these real-data coverages are if anything
optimistic** about an interval used to forecast a deployed model.

## F1.13 [moderate] RQ5 rests on two of eight model families — **ACCEPTED**

Confirmed: `e8_deployment_delta.csv` is six tasks × {`logreg_l2`, `random_forest`}. §3.8
now says the twelve are "two representative families (L2 logistic regression and random
forest) across the six tasks, not twelve of the 42", **Limitation (xii)** records that RQ5
rests on a quarter of the families, §3.7 explains the twelve as two families, and
`research_record/05_contribution_and_questions.md` C5 gains the same caveat.

## F1.14 [minor] Three unexplained denominators for the same fold set — **ACCEPTED**

Confirmed: 720 total fold rows, 690 non-prevalence, 69 = the HIV task's non-trivial share.
§3.1 defines all three once on first use and the later sections point back to it.

---

## Things we found while acting on the review, reported for completeness

- **Package-document drift.** Updating the claim and test counts exposed that
  `FINAL_AUDIT.md`, `SUBMISSION_CHECKLIST.md` and `REVIEW/rejection_risk_report.md` were
  stale on four quantities. All are corrected and re-gated.
- **The supplement was outside every gate.** It is now partly inside two:
  `check_package_docs.py` checks ten §S2.3 numbers in addition to §S2.1's, and
  `check_consistency.py` checks the supplement's citation keys against `references.json`
  in both directions.
- **`FILE_MANIFEST.md` is stale and we did not patch the number.** The revision added two
  source files, five result files and three tables in two formats each, so its totals
  understate the package. We did not correct them, because the walk that produced them is
  not reproducible: no committed script regenerates the manifest, and a direct walk
  excluding `.git`, `__pycache__` and the raw data gives 501 files / 90.1 MB against the
  stated 358 / 44.8 MB — a gap of 143 files the stated exclusions do not explain. Worse,
  `check_package_docs.py` compares `FINAL_AUDIT.md` to the manifest's *own* number rather
  than to the filesystem, so the pair is self-consistent and unverified: the same class of
  defect as F1.10. **Left open** with the gap documented in the manifest itself rather than
  closed with a guessed number.
- **Length is now the largest desk-rejection risk in the package, and it got worse.** The
  body grew from 5666 words at submission to 8457 with the new arms, and we compressed it
  to **7892** by moving provenance prose to Supplementary §S2.3 and §S4 and cutting
  explanatory repetition — no number and no finding removed. Under the most restrictive
  plausible limit (5000, from aggregators only and never confirmed) that is 2892 over,
  well past the stated 1000-word immediate-return threshold; under a 7000-word limit it is
  892 over, inside it. We have **not** cut results to hit an unverified limit. The open
  decision is recorded in `SUBMISSION_CHECKLIST.md` with what the editable margin actually
  is: moving §3.3's $\mu$-coverage, truncation and miss-direction sub-analyses wholesale
  into the supplement recovers about 700 words and the Limitations list about 400 more,
  which still does not reach 5000. A 5000-word limit would mean choosing which results
  leave the main text, which is an author decision, not a trimming one.

## Experiments re-run

All with existing seeds; no seed, split or threshold was changed. Log:
`code/logs/review01_rerun.log`.

| stage | time | outcome |
|---|---|---|
| E2 | 0.8 s | named ratio columns added; existing values unchanged |
| E8 | 414.9 s | all estimable deltas reproduced exactly; non-estimable now NaN |
| E3 | 491.2 s | 4608 rows (8 procedures × 576); new inner-estimate and miss-direction files |
| E15 | 202.8 s | new experiment |
| E12 | 426.9 s | **conclusion reversed**, see above |
| E13 | 1221.4 s | median $I^2$ 0.8555 → 0.8672; all else unchanged |
| E4 | 695.2 s | $\mu$ arm added; no previously published value moved |
| E11 | 287.9 s | $\mu$ arm added; no previously published value moved |
| E6 | — | both tests now computed |
| E9, E10 | 0.3 s, 96.5 s | per-cohort coverage now over 8 procedures (US-CRC-2 0.435 → 0.478) |

14 figures and 15 tables regenerated; `manuscript_submission.md` and
`supplementary_submission.md` regenerated from source.

## Gates

```
$ python3 code/scripts/audit_claims.py --strict
wrote manuscript/claim_evidence_audit.md: 198/198 claims verified      [exit 0]

$ python3 code/scripts/check_consistency.py --strict
wrote manuscript/consistency_audit.md: 0 problem(s)                    [exit 0]

$ python3 code/scripts/check_package_docs.py --strict
checked 41 stated numbers across 4 documents: 0 problem(s)             [exit 0]

$ python3 -m pytest code/tests/ -q
73 passed in 30.06s                                                    [exit 0]
```

Claims 111 → 198; gated package numbers 31 → 41; tests 61 → 73.
