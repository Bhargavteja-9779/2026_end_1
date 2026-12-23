# Review round 3 — Reviewer #3, machine-learning methodologist

**Angle.** The modelling half: the baseline set, hyperparameter handling, metric choice,
seed handling, and whether any design asymmetry inside the pipeline could be producing the
reported effects.

**Overall.** The paper is careful about the statistics it preaches. My concern is whether
the *models* underneath those statistics were handled consistently, because an asymmetry
there propagates into every coverage number.

---

## R3.1 (MAJOR) The coverage experiment uses untuned models; the performance tables use tuned ones

**Finding.** E3 — the experiment behind the headline coverage numbers — calls
`run_loco(..., nested=False)`, i.e. hyperparameters at their library defaults. E1, which
produces the performance and decomposition tables, runs with `nested_selection: true`. So
**§3.3's coverage conclusions are measured on a different model population from §3.1–3.2's
performance conclusions.** If tuning changes the heterogeneity structure, the coverage
result does not transfer to the models anyone would actually deploy, and the paper's
recommendation would rest on untuned models.

The paper already anticipated the objection — E7 had a nested-on/off arm — but on **one
task with one model**. That is too thin for a claim this load-bearing.

**Severity.** Major as stated; the question is real even though the answer turns out to be
reassuring.

**Fix applied.** The E7 nested-selection arm now runs across **all six tasks and both probe
families** (24 configurations). Paired by task–family:

| quantity | median change | max \|change\| |
|---|---|---|
| $\hat\tau$ | 0.0000 | **0.0107** (identical in 7 of 12) |
| noise share | 0.0000 | 0.103 |
| mean AUROC | +0.0004 | 0.048 |

Tuning moves the mean — up to +0.048 AUROC on the shotgun CRC task — **without materially
changing how the spread divides into heterogeneity and noise**. The coverage conclusions
therefore do transfer. Reported in §3.7.

**A statistical trap avoided in the writing.** Comparing *medians* over the pooled arms
suggests a large shift ($\hat\tau$ 0.014 → 0.031). That is an artefact: seven combinations
are tied at zero, so the pooled median lands on a different row under each arm. The paired
comparison is the correct one, the manuscript reports the paired numbers, and §3.7 states
explicitly why the pooled medians are not used. A paper arguing that people misread their
own summary statistics cannot afford to misread its own.

---

## R3.2 (MODERATE) AUROC as the sole primary metric

**Finding.** AUROC is prevalence-insensitive, and these cohorts vary in prevalence from
0.300 to 0.901. A referee will ask whether the conclusions are an AUROC artefact.

**Checked.** AUPRC and Brier are recorded for every fold. Ranking model families by AUPRC
instead of AUROC gives Spearman correlations of +0.43 to +0.96 across the six tasks
(obesity lowest at +0.43, Crohn's highest at +0.96).

**Assessment — no change to the primary metric, with the reason stated.** The low obesity
correlation is not evidence against the paper; it is another instance of its thesis, since
the obesity task is also the one with the largest heterogeneity share. More importantly,
the paper's claims are about *interval procedures applied to a per-cohort estimate*, and
that argument is metric-agnostic: AUROC is used because DeLong supplies its within-cohort
sampling variance and its covariance between two models on the same samples in closed form,
which is what the decomposition needs. The same decomposition for AUPRC has no comparable
variance estimator. §2 now states this as the reason for the choice rather than leaving it
implicit, and prevalence per cohort is reported in Table 1 so a reader can judge.

---

## R3.3 (MODERATE) The inner-selection loop is capped at four cohorts

**Finding.** `MAX_INNER_FOLDS = 4` caps the inner LOCO selection loop. On the nine-cohort
shotgun task that means selection sees at most 4 of the 8 available training cohorts — a
change made for speed, which is the kind of change that quietly alters results.

**Checked.** The cap samples inner cohorts **deterministically** given the seed, and the
held-out cohort never enters selection under any value of the cap, so it introduces no
leakage — only a less thorough search. Its effect is bounded by R3.1's answer: selection on
versus off changes $\hat\tau$ by at most 0.0107, so a *less thorough* selection cannot be
driving the decomposition either. The cap and its reason are recorded in §6.9 of the design
record rather than left as an undocumented constant.

---

## R3.4 (MODERATE) No deep-learning baseline

**Finding.** Eight families, none of them a neural network.

**Assessment — stated, not fixed.** On tabular microbiome data at $n = 20$–644 with
244–7727 features, gradient boosting and regularised linear models are the appropriate
strong baselines, and adding an under-trained MLP would weaken rather than strengthen the
comparison — which the paper's own rules forbid. More to the point, the paper's claims do
not depend on which family wins: §3.6 shows that most between-family differences are not
even detectable at these cohort counts, so adding a ninth family would add a row, not an
argument. Recorded in §4 as a scope statement.

---

## R3.5 (MINOR, caught earlier and fixed) Seed-invariance was silently false

**Finding.** Noted for the record because it was a real defect in this pipeline. Speed
patches made three further families seed-dependent — gradient boosting's early-stopping
split draws a random validation fraction, and a looser `saga` tolerance stops before a
common optimum — while the code still declared only `random_forest` stochastic.

**How it was caught.** By the test suite, not by inspection, after a full 72-job E1 had
already completed on the stale assumption.

**Fix.** `STOCHASTIC_MODELS` re-measured and corrected to four families; E1 re-run at 144
jobs with every downstream stage; the tests now assert seed behaviour in **both**
directions (materially stochastic families must move more than 0.02, marginal ones less
than 0.01) so neither error can recur silently.

**Why it belongs in the paper.** The measured seed spread — up to 0.089 AUROC for random
forest — exceeds the median between-family difference of 0.048, which is now an independent
argument for §3.6's underpowering conclusion that costs nothing to verify.

---

## Verdict for this round

One major design asymmetry tested properly for the first time and resolved (R3.1), plus a
median-versus-paired reporting trap caught in the paper's own analysis. Three further
choices examined and retained with their reasons now stated in the manuscript rather than
only in the code.
