# Response to Review 3 — Statistics, data splits, leakage and baseline fairness

Reviewer #3 audited the code rather than its description, and the two findings that matter
most were both right in a way that changed a conclusion. **All thirteen findings are
accepted.** Nothing is disputed, though three of the reviewer's supporting figures were
slightly off when recomputed and the measured values are used instead, with the arithmetic
shown.

Acting on this review moved four headline numbers, and **they did not all move in the
paper's favour**:

| | submitted | now | direction |
|---|---|---|---|
| cohorts for 80% power at $\Delta$ = 0.02 | 53 | **44** | **against us** — the design requirement is *less* extreme |
| MDE at $K$=3 (paired $t$) | 0.170 | **0.155** | **against us** |
| observed differences below the MDE at their own $K$ | 86% | **93.9%** | for us |
| comparisons significant after BH | 27 of 312 | **0 of 270** | for us |
| §3.9's strongest miss correlate | $r=-0.309$, $p<10^{-4}$ | $r=-0.316$; **nothing survives BH** | **against us** |

The 53 → 44 change has one cause and it is worth stating plainly, because it is not the
variance floor. §3.6's design parameters $\tau_d$ and $s^2_d$ are medians over the observed
model-family pairs, and the submitted version computed them over a set that included 42
comparisons against the prevalence-only baseline — the baseline §3.1 says is "excluded from
every performance summary, decomposition and coverage figure in this paper" (F3.5c).
Comparisons against a constant predictor are both more variable between cohorts and noisier
within them, so they inflated $\tau_d$ from 0.0151 to 0.0178 and $s^2_d$ from 0.00200 to
0.00232. Removing them lowers every minimum detectable difference and every required cohort
count. **The paper's power story is therefore weaker in its design half and stronger in its
observed half, and both halves are reported.** Removing the variance floor (F3.2) changed no
design number at all: the unfloored arm is *identical* to the paired $t$, which is the
finding.

Every number below is recomputed from a file in `results/` by
`code/scripts/audit_claims.py`. Gate output is at the end.

**Body word count: 9248 before, 10422 after** (the gated count in
`check_package_docs.py`: `## 1 Introduction` to `**Data availability.**`, letter sequences
only). Three compression passes removed about 310 words of the ~1480 the fixes added, and
the detailed algebra went to the supplement rather than the body. §9 says what we did not do
about the rest.

---

## F3.1 — §3.7's robustness numbers — **ACCEPTED**

Confirmed exactly, including the worst part of it: §S2.2 states of the 20% prevalence filter
"An earlier version of this table reported the 20% filter as $\hat\tau = 0.000$ and
concluded that heterogeneity was 'no longer detectable'. **That was wrong.**" — and §3.7
still printed 0.000 and still told that story. Recomputed on the audit's own subsetting rule
(12 task–model configurations per arm, de-duplicated):

| arm | §3.7 printed | recomputed | §S2.2/§S2.5 |
|---|---|---|---|
| rank transform | 0.058 | **0.0448** | 0.045 |
| log (default) | 0.029 | 0.0290 | 0.029 |
| CLR | 0.034 | **0.0220** | 0.022 |
| prevalence filter off | 0.087 | **0.0649** | 0.065 |
| prevalence filter 20% | **0.000** | **0.0666** | 0.067 |
| union feature space | 0.0141 | **0.0290** | 0.029 |
| subsample $n$=50, noise share | 0.987 | **0.9754** | 0.975 |

**Changed.** §3.7 now prints 0.045 / 0.029 / 0.022, states the prevalence filter as
non-monotone (0.065 off, 0.029 at 5%, 0.067 at 20%) with no mechanism claimed beyond §S2.2's
sketch, gives the harmonisation gap as 0.0290 → 0.0340 and the subsample noise share as
0.975. The retracted "0.000 at 20%" reading and the "no longer detectable" conclusion are
**deleted**. All six are registered claims; the subsetting rule now lives once, in
`src/statistics/views.e7_data_arm`, imported by both the claim audit and the
package-document check.

**The structural ask — can the audit flag Results prose numbers that match no claim?**
Yes, and it now does. `audit_claims.py` gained a **per-number** gate: every decimal printed
in the prose (not the tables) of a numbered Results subsection must either be the rounding
of some registered claim's written value — in any of three scalings, so "60.5" matches a
registered 0.6047 — or appear in an explicit `_PROSE_EXEMPT` list with a stated reason, or
be one of a short, documented set of design constants (nominal level, $\alpha$, AUROC chance
level, the $\mu_d$ grid points). It is still an allowlist; what changed is the **default**.
A number nobody decided about now fails `--strict`, where before it was silently unexamined.
Running it exposed 90 prose numbers with no claim behind them; 59 are now registered claims
and 31 are on the exemption list with a reason each (table cells, rounded restatements of
registered values, superseded numbers kept only inside the sentence that retracts them).
**Two limitations are stated in the code rather than hidden:** the scan matches decimals
only — integers in prose cannot be distinguished from cross-references and $K$ values
without a parser, so "27 of 312" is registered by hand and nothing enforces that — and the
exemption list is itself an allowlist, so the gate prevents a *new* wrong number from
slipping in but does not retrospectively audit the exempt ones.

Section-level claim coverage was already gated after review 1; the gap this time was that
§3.7 *had* claims, so the section gate passed while five numbers inside one of its
paragraphs were wrong.

---

## F3.2 — the §3.6 verdict is produced by a variance floor — **ACCEPTED, conclusion changed**

**The reviewer is right and the algebra is exact, not approximate.** Verified
independently before acting on it.

`power._synthetic` gives every cohort the same within-cohort variance `s2_d`, so all
$w_g = 1/(s_g^2+\hat\tau^2)$ are equal and

$$\mathrm{SE}^2_{\mathrm{KH}} = \frac{\sum_g w(\hat d_g-\mu)^2}{(k-1)\sum_g w}
= \frac{\sum_g(\hat d_g-\mu)^2}{k(k-1)} = \frac{s_d^2}{k},$$

independently of $\hat\tau^2$, while $\mu = \bar d$; and `paired_t` and
`random_effects_test` both refer the ratio to $t_{k-1}$. So the unfloored
random-effects test **is** the paired $t$-test in this design. The whole difference between
the two arms is `se_mu_hksj=max(hksj, se_mu)` at `decomposition.py:182`.

**Re-ran** `simulate_power` over the full 320-point grid with a third arm,
`random_effects_kh_unfloored`, at the existing seeds:

| $K$ | 3 | 4 | 5 | 8 | 10 | 20 | 30 | 50 |
|---|---|---|---|---|---|---|---|---|
| paired $t$ (type-I) | 0.0480 | 0.0495 | 0.0475 | 0.0465 | 0.0490 | 0.0420 | 0.0515 | 0.0510 |
| random effects, **floored** | 0.0000 | 0.0020 | 0.0025 | 0.0125 | 0.0200 | 0.0270 | 0.0375 | 0.0445 |
| random effects, **unfloored** | 0.0480 | 0.0495 | 0.0475 | 0.0465 | 0.0490 | 0.0420 | 0.0515 | 0.0510 |
| floor binds (fraction of null draws) | 0.702 | 0.646 | 0.653 | 0.613 | 0.594 | 0.529 | 0.545 | 0.519 |

**The unfloored arm equals the paired $t$ at all 320 grid points**, type-I error and power
alike — registered as a claim, so it is rechecked on every run.

**One correction to the review's arithmetic.** The review put the truncation share at
"roughly 58% of null draws" at $K$=3. At the recalibrated $\tau_d$ = 0.0151 the Paule–Mandel
estimate truncates to zero on 60.0% of null draws, but the floor *binds* on **70.2%** — the
extra 10 points are draws where the solver returns a positive root that does not satisfy the
PM equation to machine precision, so $\mathrm{SE}_{\mathrm{KH}}$ is still below
$\mathrm{SE}_{\mathrm{IV}}$. The manuscript reports the measured bind rate, not the
truncation rate, because the bind rate is the operative quantity. `simulate_power` now
reports `floor_bind_rate` on every design point.

**Changed.** §3.6's conclusion is replaced: not "the random-effects test is unusable at
small $K$" but **"the ad hoc floor on the HKSJ standard error, not the random-effects
model, destroys power at small $K$"**. The arms in Table 6 and §3.6 are renamed "random
effects, HKSJ **with the variance floor**" and "random effects, **unfloored**
Knapp–Hartung". The algebra is in a new Supplementary §S2.6 and is checked by two unit
tests (`test_unfloored_kh_standard_error_equals_the_paired_t_one_at_equal_variances`,
`test_unfloored_random_effects_test_reproduces_the_paired_t_exactly`) plus a behavioural one
(`test_the_variance_floor_is_what_destroys_power_at_small_k`), which will fail if §3.6's
central claim about the mechanism ever stops holding. `RandomEffects` now carries
`se_mu_hksj_raw` alongside `se_mu_hksj`, and `random_effects_test` takes `floor_se`.

The reviewer's closing observation — that the arm labelled "random-effects HKSJ test" is not
HKSJ-adjusted at all except through the floor, given §3.5's own identity — is now stated in
§3.6 in those words.

---

## F3.3 — degeneracy reported only at $K$=3 — **ACCEPTED**

Confirmed from row 4 of `e3_coverage_summary.csv`. Truncation of the recommended interval
is **not monotone** and is highest at the largest cohort count.

**Changed.** Table 3 now carries, for all nine procedures, the truncation rate and the
share wider than 0.5, overall and at $K$ = 3/4/5/8 — the columns already existed in the
result file and were simply not printed. §3.3's "Below about four cohorts the recommended
interval is not worth computing" is replaced by the measured statement: truncation 27.2%,
2.6%, 23.2% and **30.9%** at $K$ = 3, 4, 5, 8, and width above 0.5 in **84.1%** of $K$=5
intervals, so the headline 0.969 is earned in part at every cohort count available here.

**On the recommendation itself**, we took the reviewer's second option rather than the
first. `naive_pi_logit` is not made the default: §3.3 and §S2.3 already report that its
width advantage does not replicate across corpora (5% narrower on microbiome, 11% wider on
transcriptome), so making it the default would trade a documented degeneracy for an
undocumented width behaviour. Instead §4 now states that the AUROC scale **requires**
truncation and that the logit form avoids it, and recommends the logit form wherever
degeneracy would otherwise be read as calibration.

**§4's recipe is corrected.** It now prints
$\bar\theta \pm t_{K-1,1-\alpha/2}\,s\sqrt{1+1/K}$, *then truncated to $[0,1]$*, says
explicitly that every interval evaluated in the paper used `bounded=True` and that an
untruncated recipe does not give Table 3's widths, and instructs the reader to report the
truncation rate or use the logit form. The reviewer is right that this was a recipe a reader
could not follow to the paper's own numbers.

---

## F3.4 — §3.9 and §3.10 treat dependent evaluations as independent — **ACCEPTED, result got worse**

Both defects confirmed. `e9_error_analysis.py:47` read `e3_coverage_real.csv` whole, so
**n = 576**, with the 24 baseline rows inside every correlation; and the p-values treated
552 evaluations of 24 cohorts as independent trials while every candidate predictor is a
cohort-level covariate.

**Changed and re-ran E9.** The baseline is filtered (552 rows, 24 cohorts); the cohort-level
correlation is computed beside the fold-level one; p-values come from a 20 000-draw
permutation that moves whole cohorts; and Benjamini–Hochberg is applied across the 54 tests.

| | submitted | fold level, baseline out | cohort level (24) | cluster $p$ | BH |
|---|---|---|---|---|---|
| assembled procedure (`ncpi`) | −0.309, $p<10^{-4}$ | **−0.316** | **−0.501** | **0.013** | **0.559** |
| naive $t$ PI | −0.266, $p<10^{-4}$ | **−0.272** | **−0.455** | **0.021** | **0.559** |

**Nothing in §3.9 survives BH — 0 of 54 tests.** §3.9 now says so in those words. The
direction is as predicted and the effect is the largest of the six pre-label descriptors,
but 24 cohorts cannot resolve it. Limitation (ix), which cited $r=-0.309$ as support, is
requalified.

**One correction to the review's arithmetic.** The review estimated "$r = -0.309$ is
$p \approx 0.14$" at 24 cohorts. That applies the fold-level $r$ at the cohort sample size;
aggregating properly gives a *larger* cohort-level $r$ (−0.501) and a cluster-permutation
$p$ of 0.013. The conclusion is the reviewer's, not ours — it is the BH correction across
the 54 tests, which the reviewer also asked for, that removes the significance.

**§3.10.** The Spearman is recomputed on the 36 task–family combinations the sentence itself
names as the paired unit: **−0.789, $p = 1\times10^{-8}$**. The fold-level −0.778 is retained
as a descriptive statistic with no p-value attached. The $p<10^{-100}$ is gone.

---

## F3.5 — the paired $t$'s level, and the BH family — **ACCEPTED on all three parts**

**(a) Independence.** Accepted without qualification. §3.6 now states that the type-I
calibration is established in a simulator drawing $k$ **independent** cohort differences,
that LOCO folds share training cohorts so the real-data differences are positively dependent
and the naive $t$ standard error is biased downward [bates2024cv] — which §3.3 of the same
paper establishes for the confidence interval — and therefore that the real-data paired $t$
is if anything **anticonservative**, the 0.042–0.052 cannot be carried to the 270 real
comparisons as a validated level, and the MDEs are optimistic. Added as limitation (xvi).

**(b) The BH family.** Accepted. `_aggregate_seeds` averages the per-cohort differences
across the seeds a pair was run with *before* any test, giving **126 distinct (task, pair)
hypotheses**, written to `results/e6_observed_effects_by_hypothesis.csv`, and BH is applied
over those. The per-seed family is also corrected (BH over the 270 genuine pairs rather than
all 312). The within-cohort variance plugged into the random-effects arm is the mean over
seeds of the per-seed DeLong variance; because the seeds score the same held-out samples,
$\mathrm{Var}(\text{mean}) \le \text{mean}(\mathrm{Var})$, so that plug-in is an upper bound
and conservative for that arm — stated in the code. The primary test needs no plug-in.

**(c) The prevalence pairs.** Accepted, and this is where the numbers moved. The 42 baseline
pairs are kept in the file behind an `is_baseline_pair` flag — so the effect of excluding
them stays recomputable rather than asserted from a deleted file — and filtered from every
summary.

| | submitted (312 pairs) | now (270 genuine pairs) |
|---|---|---|
| median absolute difference | 0.031 | **0.023** |
| below the MDE at their own $K$ | 86% | **93.9%** (98.9 / 91.1 / 86.7% at $K$ = 3/5/9) |
| significant after BH | **27** | **0** |
| of those 27, baseline comparisons | — | **19** |
| raw $p<0.05$ | — | 53 of 270; 20 of 126 hypotheses |
| $\tau_d$ / $s^2_d$ | 0.0178 / 0.00232 | **0.0151 / 0.00200** |

The 86% → 93.9% and 27 → 0 changes are in the paper's favour; the $\tau_d$ change is not,
and is why 53 cohorts became 44. Both are in §3.6 and in §S4 row 20.

---

## F3.6 — two different noise-share formulas — **ACCEPTED**

Confirmed: `e13_transcriptome_replication.py:163` wrote `fe.noise_share`, which is
`mean_s2 / observed_variance`, while §3.2 defines the noise share as
$\bar s^2/(\hat\tau^2+\bar s^2)$. The `svm_rbf` row returned **1.0031**, which a bounded
ratio cannot.

**Changed and re-ran E13.** We took both of the reviewer's options: `RandomEffects.
noise_share` is renamed `noise_share_of_observed`, so the two cannot be quoted
interchangeably, *and* E13 writes the §3.2 statistic under `noise_share`, keeping the other
beside it. The transcriptome median becomes **0.205** against the microbiome 0.485. The
conclusion survives and the direction is slightly stronger, as the reviewer predicted.

While re-running E13 we found that its `__main__` called `run(Config())` — a bare default
config naming no models and no seeds — so the file had never been runnable on its own and
worked only through `run_all.py`. Fixed to load the pinned configuration like every other
experiment.

---

## F3.7 — the "cohort percentile bootstrap" is not a bootstrap — **ACCEPTED**

Verified: `idx = rng.integers(0, k, k)` then `rng.choice(theta[idx])` composes to a draw
that is exactly uniform on $\{\theta_1,\dots,\theta_k\}$, so the outer resample cancels and
the inner resample is provably vacuous. At $K$=3 the arm returns
$[\min\hat\theta, \max\hat\theta]$.

**Changed — the description, not the estimator.** The arithmetic was never wrong, only its
name, so the implementation is left bit-identical and **no number moves**. A unit test,
`test_bootstrap_pi_inner_resample_is_vacuous`, proves the marginal equivalence (empirical
frequencies within 0.005 of $1/k$) and the $K$=3 degeneracy. §2, §3.3, §3.13, Key Point 5
and Table 3 now describe the arm as "the empirical quantiles of the $K$ per-cohort
estimates", and §3.3 says explicitly that its anticonservatism is a property of **this
estimator and not of bootstrapping over cohorts** — a bootstrap-$t$, or a bootstrap of the
predictive quantity, does not share it.

We did **not** add a genuine bootstrap predictive interval as a tenth arm. That is a real
omission and it is now declared rather than left implicit: limitation (xv) states that no
genuine bootstrap predictive interval is evaluated in this paper, so **nothing in it is
evidence about bootstrap intervals in general**. Key Point 5's claim is narrowed
accordingly. Adding the arm would mean re-running E3, E4, E10, E11, E12, E13 and E15; it is
the right next experiment and we say so rather than claiming the comparison is complete.

---

## F3.8 — the cluster bootstrap resamples cohorts but not tasks — **ACCEPTED**

Accepted in full: in the nested design the interval for cohort $j$ is built from a LOCO pass
over its task's other cohorts, so two cohorts of one task share $K-2$ of their inner
estimates as well as the disease, assay and heterogeneity.

**Changed.** `cluster_coverage` is now called a second time with the **task** as the
resampling unit, and Table 3 reports both bounds for all nine procedures (cohort level,
task level in parentheses). E3's summary was rebuilt from the stored per-evaluation file
through a new `--summary-only` path, which reproduced every existing cohort-level number
bit-for-bit.

**One thing the reviewer did not predict, and it matters.** The task-level interval is
**narrower**, not wider, for every procedure (naive CI 0.519–0.758 against 0.482–0.734;
naive $t$ PI 0.946–0.996 against 0.920–1.000). With four clusters there are few distinct
resamples and the percentile interval cannot reach the tails, so the narrower bound is a
fact about *resolution*, not about precision. §3.3 and §S1 say exactly that, and that
neither bound should be used to separate two procedures. We report it rather than quoting
the narrower interval as reassurance.

For E13 the reviewer's count was slightly off: **6** of the 9 arms return
`coverage_hi = 1.000` exactly, not 4. §3.13 now states that with six clusters the bootstrap
cannot resolve the upper tail and gives those bounds as descriptive only.

---

## F3.9 — the abstract prints the secondary test's numbers — **ACCEPTED**

Confirmed; and the irony the reviewer points out is exact — §3.6 said "The submitted version
printed only the second row without naming its test" while the abstract went on doing it.

**Changed.** The abstract now names the test and prints the paired-$t$ values at the
recalibrated design parameters: **0.155** AUROC at three cohorts, **0.050** at nine, **44**
cohorts for a 0.02 difference, and it adds the $\tau_d$ sensitivity (238 cohorts at
$\tau_d$ = 0.10). Key Point 4 is updated to 94%, the median difference to 0.023, and both
now report that **none of the 270 comparisons survives Benjamini–Hochberg**.

---

## F3.10 — first-crossing MDEs with no error bar; the $\tau_d$ sweep never reported — **ACCEPTED**

**Changed.** `minimum_detectable_effect` and `cohorts_required` now return
`power_at_mde`/`power_at_k`, `mc_se_power` (the binomial SE of the realised power at the
crossing) and `grid_step`, all written to `e6_design.csv`. §3.6 states that each entry is a
first crossing on a 0.005 grid with Monte-Carlo SE **0.012**, and that first crossing biases
the estimate downward, **so the MDEs are optimistic and the underpowering conclusion is
conservative**. We report the tolerance rather than raising `n_sim` and interpolating,
because interpolating would change the estimator and with it every number in §3.6 for no
gain in honesty; the bias direction is what the argument needs.

The $\tau_d$ sweep is now in §3.6: cohorts required for a 0.02 difference run **44, 51, 88
and 238** at $\tau_d$ = 0.0151, 0.02, 0.05 and 0.10, and the MDE at $K$=3 runs 0.155, 0.160,
0.220 and *not reached by 0.300*. §3.6 adds that $\tau_d$ is itself a median of
zero-truncated estimates the paper elsewhere calls badly determined, so the design numbers
are an order of magnitude at a stated $\tau_d$, not a requirement. Table 6's caption now
carries the whole sweep and all three arms.

---

## F3.11 — "identical tuning budgets" — **ACCEPTED**

Confirmed: the grids are 5, 5, 6, 4, 4, 3, 3 and 0 points, and `MAX_INNER_FOLDS = 4` caps
inner selection at four training cohorts, so on the nine-cohort task selection sees fewer
than half the available inner folds.

**Changed.** §2 now reads "grids of three to six configurations per family (§S0.3), selected
by an inner LOCO loop over at most four training cohorts — not the 'identical tuning
budgets' the submitted version claimed". The grid sizes and the cap are given in
Supplementary §S0.3, and `zoo.py`'s docstring, which made the same false claim, is corrected.
As the reviewer says, neither choice advantages the recommended procedure — the inference
procedures are scored on the same fold estimates whichever grid produced them — but the
claim was false as written.

---

## F3.12 — two preprocessing steps fitted on the held-out cohort — **ACCEPTED**

Confirmed at `tb_transcriptome.py:198-206`, and we agree with the reviewer's own assessment
that neither is leakage in any sense that affects a result: both are label-free,
deployment-realisable, and neither is computable across cohorts without leaking between them
(a scale detected from the training cohorts would misread a held-out cohort deposited on the
other scale; a probe absent throughout a cohort has no within-cohort information to impute
from).

**Changed.** §2 names both steps and says the blanket statement does not cover them;
Supplementary §S0.3 gives the reasoning in full.

---

## F3.13 — two unqualified claims — **ACCEPTED on both**

**(a) The $Q$ tests.** §3.2 now says the 42 $Q$ p-values are **descriptive and uncorrected**,
that this is a double standard against the Benjamini–Hochberg correction §3.6 applies, and
that it is stated rather than fixed because no claim in the paper rests on an individual
$Q$ test. We chose stating over correcting deliberately: applying BH to 42 tests nothing
depends on would imply they carry inferential weight they do not.

**(b) The $\mu$ shortfall.** Confirmed. 0.883/0.896/0.891/0.918 are means over the five
normal settings, and within them the homogeneous and mild cells at $K$=12 are **0.940** and
**0.944** — at nominal within Monte-Carlo error — against **0.888** and **0.890** for
moderate+prevalence and strong. §3.3 now says "on average at every $K$" and that **the
shortfall is concentrated in the heterogeneous settings**, with the Monte-Carlo SE attached.
One correction to the review's figure: the SE of that cell is **0.011**, not 0.013
($\sqrt{0.940 \times 0.060/500}$).

---

## What the review confirmed, and which we left alone

The leakage audit, the HKSJ identity and its scope, the Paule–Mandel solver, the REML
restricted likelihood, the Sun–Xu DeLong components, the $t_{k-2}$ reference, the
$\hat\tau = 0$ handling, the small-$k$ arms, and the exact reproduction of Tables 3, 11 and
14 were all checked by the reviewer and found correct. **Nothing in any of them was
touched.** The cohort-level numbers in Table 3 reproduced bit-for-bit when the summary was
rebuilt, and the power grid reproduced bit-for-bit when the `floor_bind_rate` column was
added, which is the evidence that the re-runs changed only what they were meant to change.

---

## 9. Length

The body went **9248 → 10422** words on the gated count. About 1480 words were added by the
fixes and three compression passes took roughly 310 back out; the F3.2 algebra, the F3.8
resolution argument and the full correction record went to the supplement (new §S2.6,
extended §S1, §S4 rows 19–26) rather than the body.

This is now **outside** the comparator IQR for this journal (median 8774, IQR 6829–9391),
where 9248 was inside it. `SUBMISSION_CHECKLIST.md` and `REVIEW/rejection_risk_report.md`
carry the new count, and the checklist still names where the next ~1350 words would come
from. **No result was cut to hit an unverified limit**, and no finding from this review was
left out of the body to save words: the per-$K$ truncation profile, the three power arms,
the collapsed significance count and the null §3.9 result are all in the main text, because
each of them corrects something the submitted version stated wrongly there. Which results
leave the main text under a 5000- or 7000-word limit remains an author decision, not a
trimming one.

---

## Gate output

```
$ python3 code/scripts/audit_claims.py --strict
wrote manuscript/claim_evidence_audit.md: 297/297 claims verified
(exit 0; 0 Results subsections with no registered claim, 0 Results prose numbers
 matching no registered claim)

$ python3 code/scripts/check_consistency.py --strict
wrote manuscript/consistency_audit.md: 0 problem(s)
(exit 0)

$ python3 code/scripts/check_package_docs.py --strict
checked 41 stated numbers across 4 documents: 0 problem(s)
(exit 0)

$ python3 -m pytest code/tests/ -q
78 passed in 37.67s
(was 74; four added for F3.2 and F3.7)

$ python3 code/scripts/verify_citations.py --strict
wrote manuscript/citation_audit.md: 52 verified, 0 need attention
(exit 0)
```

## Files changed

**Research code**

- `code/src/statistics/decomposition.py` — `se_mu_hksj_raw` added; `noise_share` renamed `noise_share_of_observed`; the floor documented (F3.2, F3.6)
- `code/src/statistics/comparison.py` — `random_effects_test(floor_se=...)`, the unfloored arm, `se_raw`/`se_floored` returned (F3.2)
- `code/src/statistics/power.py` — third test arm, `floor_bind_rate`, `mc_se_power`, `grid_step`, `power_at_mde`/`power_at_k` (F3.2, F3.10)
- `code/src/statistics/intervals.py` — `bootstrap_pi` and `cluster_coverage` docstrings corrected; no arithmetic changed (F3.7, F3.8)
- `code/src/statistics/views.py` — new shared `e7_data_arm` view (F3.1)
- `code/src/models/zoo.py` — "identical hyperparameter budgets" corrected (F3.11)
- `code/src/visualization/tables.py`, `figures.py` — Table 6 caption rewritten; the `bootstrap_pi` label renamed (F3.2, F3.7, F3.10)

**Experiments**

- `code/experiments/e6_power_design.py` — baseline pairs flagged not dropped; seed-aggregated hypothesis table; three arms; `--grid-only` and `--observed-only` paths (F3.2, F3.5)
- `code/experiments/e9_error_analysis.py` — baseline filter, cohort-level correlation, cluster permutation, BH (F3.4)
- `code/experiments/e3_coverage_real.py` — task-level cluster bootstrap; `summarise()` split out with a `--summary-only` path (F3.3, F3.8)
- `code/experiments/e13_transcriptome_replication.py` — writes §3.2's noise share; `__main__` loads the pinned config; logger named (F3.6)

**Gates and tests**

- `code/scripts/audit_claims.py` — per-number Results-prose gate; 59 claims added, 31 exemptions recorded; E6/E9/E3/E13 helpers rewritten (F3.1 and all)
- `code/scripts/check_consistency.py` — the repeated-quantity check now fails on zero hits instead of passing vacuously; two stale patterns replaced
- `code/scripts/check_package_docs.py` — imports the shared E7 view
- `code/tests/test_statistics.py` — four new tests (F3.2 × 3, F3.7 × 1)
- `code/tests/test_reproducibility.py` — E6 design tests generalised to three arms

**Manuscript**

- `manuscript/manuscript_v1.md` — Abstract, Key Points, §2, §3.2, §3.3, §3.6, §3.7, §3.9, §3.10, §3.13, §4 (recipe and limitations (ix), (xv), (xvi))
- `manuscript/supplementary.md` — new §S2.6; §S0.3, §S1, §S2.2, §S2.5 extended; §S4 rows 19–26 added and rows 6, 8, 16 corrected
- `manuscript/manuscript_submission.md`, `supplementary_submission.md` — regenerated
- `manuscript/claim_evidence_audit.md`, `consistency_audit.md`, `citation_audit.md` — regenerated by the gates

**Result files re-written by the re-runs**

- `results/e6_design.csv`, `e6_power_grid.csv`, `e6_observed_effects.csv`, `e6_observed_effects_by_hypothesis.csv` (new)
- `results/e9_miss_correlates.csv`
- `results/e3_coverage_summary.csv`, `e3_miss_direction.csv`
- `results/e13_tb_decomposition.csv` (the other three E13 files re-ran **bit-identical**)
- `tables/` and `figures/` regenerated

**Package documents**

- `PROGRESS.md`, `SUBMISSION_CHECKLIST.md`, `FINAL_AUDIT.md`, `REVIEW/rejection_risk_report.md` — counts and the length risk updated
- `reviews/response_03.md` (this file)

`code/config/default.yaml` is **unchanged**: no seed, split or threshold was touched.

## Experiments re-run

| experiment | why | command | effect |
|---|---|---|---|
| **E6** (full) | F3.2 third arm; F3.5 baseline exclusion, which moved $\tau_d$ and $s^2_d$ | `e6_power_design.py full` | power grid, design table and observed effects all recomputed; new `e6_observed_effects_by_hypothesis.csv` |
| **E6** (grid only) | F3.2 `floor_bind_rate` column | `e6_power_design.py full --grid-only` | every existing value bit-identical, one column added |
| **E6** (observed only) | F3.5 `is_baseline_pair` flag | `e6_power_design.py full --observed-only` | 312 rows retained with the flag; summaries filter |
| **E9** | F3.4 baseline filter, cohort aggregation, cluster permutation, BH | `e9_error_analysis.py full` | correlations and p-values recomputed; significance lost |
| **E3** (summary only) | F3.8 task-level cluster bootstrap; F3.3 per-$K$ rates printed | `e3_coverage_real.py full --summary-only` | every cohort-level number bit-identical; task-level columns added |
| **E13** | F3.6 noise-share estimator | `e13_transcriptome_replication.py full` | median noise share 0.216 → 0.205; coverage unchanged |

No seed, split or threshold was changed. `code/config/default.yaml` is untouched.
