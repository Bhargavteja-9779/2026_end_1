# What does leave-one-cohort-out cross-validation estimate? An inferential audit of the multi-cohort omics evaluation protocol

---

## Abstract

**Motivation.** Leave-one-cohort-out (LOCO) cross-validation — training on all cohorts but
one and testing on the cohort held out — has become the recommended evaluation protocol in
multi-cohort omics. Its output is a set of per-cohort performance estimates, and these are
summarised using the statistics of ordinary cross-validation: a mean, a standard
deviation, a confidence interval, a paired test. Those statistics answer a different
question from the one readers ask of them. The clinical-prediction-model literature has
made this point for a decade, prescribes a prediction interval instead, and has measured
how often one covers — for *fixed* models re-validated in new studies. What has not been
measured is how these procedures behave where the model is refitted for every held-out
cohort, which is the omics protocol, at the cohort counts that actually occur.

**Results.** We audit the protocol on 36 public cohorts: 30 gut microbiome cohorts
spanning five diseases and two sequencing technologies, and — to separate a property of
16S data from a property of multi-cohort evaluation — six whole-blood tuberculosis
microarray cohorts from four countries; and in a hierarchical simulator with known ground
truth. A
confidence interval for the mean across cohorts contains the next cohort's performance
61.1% of the time (95% cluster bootstrap over held-out cohorts 48.2–73.4) at a nominal 95%, and — because it narrows
towards the mean while next-cohort uncertainty does not — this **degrades as cohorts
accumulate**. Measured *within* the nine-cohort shotgun task — task, assay, model and
target held fixed, only the number of cohort estimates entering the interval varied —
coverage falls monotonically from **82.3% at three cohorts to 48.8% at eight**, and in
simulation at a fixed data-generating process from 79.2% at $K$=3 to 54.6% at $K$=8. The
corresponding trend across tasks (84.8% to 48.8%) is confounded with task and is not
offered as evidence. Separating the observed
cross-cohort spread into between-cohort heterogeneity and within-cohort sampling noise, we
find the mix spans the entire possible range: the noise share runs from 9.4% to 100%
across task–model combinations, and in 14 of 42 the heterogeneity is estimated at zero. A
reader cannot tell which case they are in from a reported "mean ± SD". Cross-cohort method
comparison is severely underpowered: at the heterogeneity measured here, a **paired
$t$-test over cohorts** needs a difference of 0.155 AUROC at three cohorts and 0.050 at
nine for 80% power, 94% of the observed differences between model families fall below the
difference detectable at their own cohort count, **not one of 270 comparisons survives
Benjamini–Hochberg**, and 44 cohorts would be needed to detect a 0.02 AUROC difference —
238 if the between-cohort SD of the difference is 0.10 rather than the 0.0151 measured
here.
A simple $t$ prediction interval over the per-cohort estimates is well calibrated
(96.9%, 92.0–100); a more elaborate procedure we assembled from published components was
**not** better (97.6%, 93.5–100) and was 27% wider, and a search over all 16 combinations
of its four components finds **none that is even closer to nominal**, let alone closer and
no wider. The logit-scale prediction interval the clinical-prediction literature
prescribes matches it in coverage (97.1%, 93.8–99.5) and is never truncated at a bound, but
is narrower on one corpus and wider on the other. The procedure that performed best in the
clinical-prediction validation of these intervals — a random-effects interval with $\tau$
*fixed* at 0.055 rather than estimated — covers 91.3% (81.3–99.5) here while being 28%
narrower than the simple interval and never truncated, so the two frequentist answers to
an unestimable $\tau$ trade coverage against width rather than dominating each other. That simple
interval is also the most robust: when between-cohort heterogeneity is injected directly
into the AUROC, its coverage moves by 0.004 across distribution shapes spanning kurtosis
2.5 to 5.3, against 0.049 for the confidence interval the field reports.

**Conclusion.** The LOCO mean and its confidence interval describe a population of
cohorts, not the next one. We recommend reporting a prediction interval over the
per-cohort estimates alongside the heterogeneity/noise decomposition, both of which are
computable from quantities a LOCO run already produces at negligible cost
(<0.004% of model-fitting time), and treating cross-cohort performance comparisons at
realistic cohort counts as underpowered unless shown otherwise.

**Availability.** Code, configuration and all machine-written result files are released
with the paper; all three corpora are public and version-pinned.

---

## Key Points

- LOCO cross-validation is the recommended multi-cohort omics protocol, but its output is
  summarised with statistics borrowed from i.i.d. cross-validation that target a different
  estimand. The prediction-interval remedy is established in clinical prediction modelling,
  where its coverage has also been validated by holding out whole studies — for *fixed*
  models re-validated in new populations [1]. It has not transferred to
  omics benchmarking, and it has not been evaluated where the model is **refitted for every
  held-out cohort**. This paper supplies that evidence rather than a new estimator.
- A confidence interval for the mean covers the next cohort 61.1% of the time at nominal
  95%, and gets **worse** as cohorts accumulate. Measured *within* one task, so that the
  trend cannot be a difference between tasks, coverage falls monotonically from 82.3% at
  three cohorts to 48.8% at eight on the shotgun corpus, and the same decline appears in
  simulation at a fixed data-generating process.
- The split between genuine between-cohort heterogeneity and within-cohort sampling noise
  spans the full range in this corpus (noise share 9.4%–100%); it is computable from the
  per-sample scores a LOCO run already produces, and is not computable from a reported
  mean and SD.
- Cross-cohort comparisons are underpowered: 94% of observed between-family differences
  fall below what is detectable at their own cohort count, none of the 270 survives
  Benjamini–Hochberg, and seed noise within a single learner (up to 0.089 AUROC) exceeds
  the median difference between learners (0.023).
- The whole pattern repeats on a different assay. On six blood-transcriptome cohorts —
  dense expression instead of sparse counts, country instead of sequencing protocol as the
  batch — the grouping of the procedures is unchanged, the confidence interval again
  under-covers (78.3% at nominal 95%), and the two weakest procedures exchange places: the
  empirical-quantile arm is worst on the transcriptome corpus and second-worst on the
  microbiome one.
- Report a prediction interval, not a confidence interval. The simple $t$ prediction
  interval matched the elaborate procedure we built to beat it; **no combination of that
  procedure's four components is even closer to nominal**, and it is the least sensitive of
  all the procedures tested to the shape of the between-cohort distribution. Its
  logit-scale form matches it in coverage on both corpora and is the one to use below four
  cohorts, because it cannot degenerate to $[0,1]$ — which on the AUROC scale it does in 27%
  of three-cohort intervals.

---

## 1 Introduction

When several independent cohorts measure the same disease, the field has converged on a
single way to evaluate a classifier built from them: train on all cohorts but one, test on
the cohort held out, repeat for each cohort in turn. The protocol travels under several
names — leave-one-cohort-out (LOCO), leave-one-dataset-out (LODO), leave-one-study-out,
cross-study validation, grouped cross-validation, and in clinical prediction modelling
**internal-external cross-validation** (IECV) [2, 3] — and
it is now recommended rather than merely used. The same idea is standard outside
biomedicine wherever the data have group structure [4]. Cross-study validation
was introduced precisely because within-study
cross-validation is optimistic about across-study transfer [5], and
large microbiome meta-analyses have since made LODO their headline evaluation
[6, 7, 8, 9].

The protocol is sound. What happens to its output is not.

A LOCO run produces $K$ numbers, one per held-out cohort, and papers summarise that set
using the vocabulary of ordinary cross-validation. Three distinct quantities are at stake.
Write $\theta_j$ for the performance, in cohort $j$, of a model trained on the other
cohorts, and $\hat\theta_j$ for its finite-sample estimate in that cohort.

1. $\mu$, the **mean over the population of cohorts**. A $t$-based confidence interval on
   the $K$ fold estimates targets this; its width shrinks towards zero as $K$ grows.
2. $\theta_{K+1}$, the performance **in the next cohort**. An interval for it cannot
   shrink below the between-cohort heterogeneity $\tau$, however many cohorts are
   collected. A *prediction* interval targets this.
3. $\theta^{\text{full}}_{K+1}$, the next-cohort performance **of the model actually
   deployed**, fitted on all $K$ cohorts. LOCO estimates performance one cohort short of
   this.

Reporting (1) and discussing it as though it answered (2) is the central confusion, and it
is not subtle: as $K$ grows the confidence interval contracts towards a point while
next-cohort uncertainty converges to a positive constant.

The analogous question for ordinary cross-validation has been answered. Bates, Hastie and
Tibshirani established what $K$-fold cross-validation estimates — the average error over
training sets of a given size, not that of the particular fitted model — showed the naive
standard error is biased downward because folds are dependent, and built intervals with
correct coverage [10], continuing a line of work on what cross-validated error
means and how to test with it [11, 12, 13]. That analysis
assumes exchangeable observations. The grouped protocol breaks exchangeability exactly
where it matters: folds are *cohorts*, each estimate carries both a heterogeneity and a
sampling component, and $K$ is small and fixed by nature. Those results do not transfer,
and their authors do not claim they do.

**One field has already solved this, and we are not claiming otherwise.** The
clinical-prediction-model literature has stated the confidence-interval/prediction-interval
distinction explicitly for a decade: a prediction interval for the c-statistic as "the
performance expected in a new (external validation) study" [14], its
construction on the logit scale [15], and which scale keeps the
between-study c-statistic approximately normal [16]; Steyerberg
and colleagues apply leave-one-study-out validation and report a pooled $c$-statistic with
both intervals [17].

**It has also been validated there, and that validation is the closest prior work to this
paper.** [1] take 469 cardiovascular prediction models with 1603
published external validations, hold out studies one at a time, build a 95% interval for
the AUC the held-out study will *report* — their Table 1 adds that study's own sampling
variance, as our design does — and measure how often it contains it, for five procedures
against the number of validations used. The interval that estimates $\tau$ under-covers
badly below five studies; fixing $\tau$ at their registry-wide mean of 0.055, or putting an
empirical-Bayes prior on it, restores near-nominal coverage, and they recommend the
Bayesian route. **Neither preferring a prediction interval nor measuring whether one covers
is new here, and a reader who knows that literature should see us say so on the first page
rather than in a rebuttal letter.** Their fixed-$\tau$ procedure is added to our comparison
as an arm (§3.3) and their recommendation is answered in §4.

What their design does not contain is a refitted model: the AUCs are read from published
papers with no individual patient data, so the meta-analysis is recomputed for each split
but the model is not. Under LOCO it is refitted for every held-out cohort, which is what
makes estimand 3 and the deployment gap of §3.8 real. Individual-level scores also make
the heterogeneity/noise decomposition computable at all (§3.2), and let the *confidence
interval* — the statistic this literature actually reports — be scored against the next
cohort, which their design never does.

What has not happened is the transfer to omics benchmarking, and that is measurable rather
than asserted. In a reproducible Europe PMC frame of **248** open-access multi-cohort omics
machine-learning papers (2019–2026, indexed as of 30 December 2026) whose Methods name a
grouped protocol — internal-external cross-validation included — 129 mention a standard
deviation or interquartile range and 74 a confidence interval, but only **9 mention a
prediction interval at all**. Nine is small enough to read, and all nine were. Four apply
it to a *gene-level effect size* or a *hazard ratio*; one is off-target; two could not be
read in context. **Two do apply a prediction interval to cross-study model performance** —
a diagnostic-accuracy review pooling other groups' AUCs, and a clinical IPD meta-analysis
reporting one for its pooled IECV $c$-statistic — and neither is an omics benchmark; both
entered the frame on a keyword. No paper in it applies a prediction interval to the
cross-cohort performance of a grouped run it performed itself. The machinery is in this
literature, and the clinical literature already points it at model performance; omics
benchmarking does not (Supplementary §S3).

That gap would only justify a tutorial. The questions this paper answers are the empirical
ones left open at the cohort counts, and in the setting, that multi-cohort omics actually
has. We are not aware of prior work that (i) shows the confidence interval's coverage of
the next cohort **degrades as cohorts accumulate**, measured within a single task with the
target held fixed (§3.3) — [1] give the width mechanism analytically but
never measure a confidence interval's coverage; (ii) **evaluates the empirical coverage** of
competing next-cohort procedures where the model is **refitted for every held-out cohort**,
the setting in which estimand 3 and the deployment gap arise at all; or (iii) reports how
the **heterogeneity/noise mix is distributed** across tasks and model families, using the
per-sample scores a grouped run already stores — which a re-analysis of published summary
AUCs cannot do. The nearest omics work measures coverage of *per-sample* conformal
prediction sets under leave-one-study-out and leave-one-country-out
[18], which is a different quantity from an interval for the next
cohort's performance. These are absences we searched for and did not find, not proofs of absence;
the queries, counts and retrieved titles are in the repository, and §4 records their
limits, including the two claims this list lost at review.

The machinery is all pre-existing. Random-effects meta-analysis supplies heterogeneity
estimation [19, 20], Cochran's $Q$ [21], $I^2$
[22], small-sample standard errors [23, 24] and
prediction intervals for a new study [25]. DeLong's estimator supplies
the within-cohort sampling variance of an AUROC and the covariance of two AUROCs on the same
samples [26, 27]. The second is the key to (iii): a LOCO run already
contains per-sample scores for every held-out cohort, so the within-cohort variance a
decomposition needs is available at no cost and is simply discarded.

The design calculation of §3.6 is pre-existing too, and we withdraw a novelty claim here
that an earlier version made. Boulesteix and colleagues set out hypothesis testing in
real-data comparison studies with **datasets as the sampling unit**, devote a section to
power, and give a method for deciding how many datasets a comparison study needs
[28]; they argue the case for designing benchmark studies the way
clinical trials are designed [29]; and Couronné et al. apply it,
tabulating the number of datasets required to detect a given difference at a given
between-dataset variance [30]. What that framework needs, and what
nobody has measured for this protocol, is the between-cohort SD of the *difference*
between two methods. §3.6 supplies it and reports what follows.

We claim no novelty in these estimators, in the LOCO protocol, in the
confidence-versus-prediction-interval distinction, in measuring the coverage of a
next-setting interval, or in the power calculus over datasets. The contribution is an
inferential audit of the protocol as practised, organised around five questions (RQ1–RQ5,
§2.7), each bound to a pre-specified experiment. Supplementary Table S1 sets out, study by
study, which setting each piece of prior work covers, whether its model is refitted per
held-out unit, what it targets, and whether it measures coverage. Two of our own
pre-registered expectations were falsified by the data and are reported as such (§3.12).

## 2 Methods

**Data.** MicrobiomeHD (16S rRNA genus level; DOI `10.5281/zenodo.1146764`; CC BY-NC 4.0)
[7] supplies five case–control tasks — colorectal cancer, obesity, Crohn's
disease, *C. difficile* infection, HIV — built from the source studies
[31, 32, 33, 34, 35, 36]. All 35 archive files were MD5-verified; OTUs were collapsed to genus
with the RDP classifier at bootstrap confidence 0.5 [37]; ambiguous or off-task
disease labels were excluded *a priori* (Supplementary §S0). A third corpus tests whether any of this is specific to 16S data: six whole-blood
microarray cohorts for active tuberculosis from GEO [38] — GSE37250
[39], GSE39939 and GSE39940 [40], GSE83456
[41] — all on Illumina HumanHT-12 V4.0, so the 47231 probes shared by
all six need no cross-platform mapping. A cohort is a (series, country) pair. Labels come
from each series' curated disease-state field through an explicit allowlist, and the
reconstructed case counts reconcile exactly with GEO's own; GSE42834 was excluded before
any model was fitted. Probes are ranked by variance inside the training folds only. Full
provenance, the allowlist and the exclusion are in Supplementary §S0.

Wirbel et
al. (shotgun mOTUs2 species; DOI `10.5281/zenodo.3517209`; CC BY 4.0) [8, 42] supplies a nine-cohort colorectal cancer task and a second feature
space. Table 1 gives the 30 cohorts: $K \in \{3,4,5,6,9\}$, $n \in [20, 644]$, case
prevalence $\in [0.300, 0.901]$.

**Two further checks.** An AUROC-level simulator sets each cohort's true AUROC directly by solving a binormal model for the separation that attains it, so the shape of the between-cohort AUROC distribution is controlled rather than induced (E11). A component search evaluates all 16 on/off combinations of the proposed interval's four parts against the simple $t$ interval on the E3 design (E12), under a rule fixed before the run.

**Protocol.** For every (task, family, seed) we run LOCO and retain per fold the held-out
cohort's identity, size and prevalence, the AUROC, its DeLong variance, **the per-sample
scores**, the selected hyperparameters, the training cohort count, and AUPRC, balanced
accuracy, Brier score and expected calibration error. A cohort-ignorant pooled stratified
$k$-fold cross-validation runs alongside as a contrast. Eight model families span the usual
tiers with identical preprocessing and splits [43] and grids of **three to
six configurations** per family (§S0.3), selected by an inner LOCO loop over **at most
four** training cohorts — not the "identical tuning budgets" the submitted version claimed.
AUROC
is primary for a specific reason: DeLong supplies its within-cohort sampling variance and
the covariance of two AUROCs on the same samples in closed form, which is what the
decomposition and the paired comparison require; no comparable estimator exists for AUPRC.
AUPRC and Brier are recorded regardless; ranking families by AUPRC instead gives Spearman
correlations of +0.43 to +0.96. Preprocessing is fitted inside each training fold only
(prevalence filter → variance ranking → transform → standardisation → classifier); the
default transform is $\log_{10}(x+\text{pseudocount})$, with relative abundance, centred
log-ratio [44] and within-sample rank compared in §3.7. Selection uses training cohorts only, so it cannot see the
held-out cohort [45]. Two steps are **cohort-local**, on the
transcriptome corpus only — the per-cohort log2-scale detection and the fill of an
all-missing probe with that cohort's own median. Both are label-free, deployment-realisable
and not computable across cohorts without leaking between them, but they do use the
held-out cohort's own values, so the sentence above does not cover them (§S0.3).

**Inference procedures.** Under $\hat\theta_g = \mu + b_g + e_g$, $b_g \sim (0,\tau^2)$,
$e_g \sim (0, s_g^2)$, we compare: the naive confidence interval for the mean; the naive
$t$ prediction interval; a random-effects prediction interval
[25]; the same with the HKSJ standard error [23, 24];
the empirical quantiles of the $K$ per-cohort estimates (implemented as a Monte-Carlo
resample, and labelled `bootstrap_pi` in the released files; it is **not** a bootstrap of a
statistic, see §3.3); and an assembled next-cohort procedure whose four
components are ablated individually (§3.5). $\tau^2$ is reported under DerSimonian–Laird,
Paule–Mandel (primary) and REML.

**Inference procedures, continued.** Two further arms were added in revision because the
literature this paper credits prescribes them and the comparison had omitted them: the
same $t$ prediction interval computed on the **logit scale** and back-transformed by
`expit`, which is the construction of [15] and the scale
[16] identifies as keeping the between-study $c$-statistic closest to normal;
and a random-effects prediction interval on the logit scale, with the within-cohort
variances carried over by the delta method. Neither can leave $[0,1]$, so neither needs
the clipping the AUROC-scale procedures require.

**Judging the procedures.** Two designs. *Nested cohort hold-out on real data*: remove
cohort $j$ entirely; run LOCO **within** the remaining set $S$ of $K-1$ cohorts, so each
of the $|S|$ estimates the interval is built from comes from a model trained on $|S|-1 =
K-2$ cohorts; then fit the **deployed** model on all of $S$ and score it on cohort $j$;
record whether each interval contains that realised AUROC; rotate. The two levels matter
and are easy to miss: the target is a deployed model's performance (estimand 3) while the
interval's centre is one cohort short of it, so the centre is low by the one-step
deployment gain §3.8 measures (median +0.0118 on real data), and the misses should
consequently fall above the upper bound more often than below the lower one — a testable
consequence we report in Table 15 rather than assume. The design requires $K \ge 4$, so the
two three-cohort tasks are excluded from it. The prevalence baseline is excluded from every
coverage summary: it returns a zero-width interval at exactly 0.5 against a realised AUROC
of exactly 0.5 and is therefore counted as covered by construction. *Simulation with known
ground truth*: a
hierarchical simulator with controlled heterogeneity and prevalence variation, cohort
sizes drawn from the real data, and the true next-cohort AUROC computed on 20 000 fresh
samples; settings homogeneous/mild/moderate/strong/moderate+prevalence,
$K \in \{3,5,8,12\}$. Coverage proportions on real data carry cluster bootstrap intervals resampling held-out
cohorts, because each cohort is evaluated once per (model family, seed) and those
evaluations are not independent; Wilson intervals [46] are used only where the
units genuinely are independent replicates, as in the simulation.

**Comparison and power.** Paired comparisons use the DeLong covariance, so that
$\operatorname{var}(\hat\theta_A-\hat\theta_B) = v_A+v_B-2\operatorname{cov}$, falling back
to the independence bound only where that is non-positive. Four tests are reported side by
side rather than selected between — paired $t$, Wilcoxon signed-rank (undefined and
reported as such for $K<5$), exhaustive sign-flip permutation, and a random-effects test
— with Benjamini–Hochberg control across tasks and family pairs [47]. Power is
computed by Monte-Carlo over the number of cohorts, calibrated to the between-cohort SD of
the method *difference* measured in our own data.

### 2.7 Research questions

| RQ | Question | Experiment | Outcome measure |
|---|---|---|---|
| RQ1 | What does the LOCO mean estimate; is its CI a next-cohort statement, and is it a correct statement about $\mu$? | E3, E4, E11 | Coverage of $\mu$, of the true next cohort and of the held-out cohort's measured AUROC, with cluster bootstrap intervals |
| RQ2 | How much of the spread is heterogeneity vs sampling noise? | E2 | $\tau^2$, $I^2$, $Q$, noise share |
| RQ3 | Are next-cohort intervals informative at realistic $K$? | E3, E4, E15 | Interval width, coverage vs $K$ (across tasks and within one task), truncation rate |
| RQ4 | How many cohorts does a comparison need? | E6 | Power vs $K$; minimum detectable effect; required $K$ |
| RQ5 | By how much does LOCO understate the deployed model? | E8, E4 | Extrapolated one-step gain; LOCO mean minus true $\theta$ |

## 3 Results

### 3.1 The protocol's own by-products are enough (Figure 1, Figure 2, Table 1)

720 LOCO folds were evaluated across 6 tasks × 8 model families × seeds, with 720 matching
pooled cross-validation folds. Of those, **690 folds come from the seven non-trivial
families**; the prevalence baseline's 30 folds (one per cohort) are excluded from every
performance summary, decomposition and coverage figure in this paper, because a constant
predictor scores exactly 0.5 in every cohort and so contributes a zero-width interval at
0.5 that is covered by construction. 690 is the denominator used throughout, and 69 is
HIV's share of it (23 model–seed combinations × 3 cohorts). Cohort-ignorant pooled
cross-validation is optimistic
relative to LOCO by a median of **0.086 AUROC** (interquartile range 0.051–0.165;
Figure 3), reproducing the motivation for the protocol [5] on this
corpus and confirming that the grouped design is doing real work.

### 3.2 The heterogeneity/noise mix spans the whole range (RQ2; Figure 4, Figure 5, Table 2)

Decomposing each task–family run with the DeLong within-cohort variances gives a result
that is more useful than a single headline. Medians over the seven non-trivial families:

| Task | $K$ | median $\hat\tau$ | median $I^2$ | median noise share | median naive CI width | median naive $t$ PI width |
|---|---|---|---|---|---|---|
| *C. difficile* (16S) | 3 | 0.146 | 0.888 | 0.108 | 0.542 | 0.941 |
| Obesity (16S) | 6 | 0.094 | 0.856 | 0.340 | 0.230 | 0.607 |
| CRC (shotgun) | 9 | 0.058 | 0.583 | 0.440 | 0.130 | 0.408 |
| HIV (16S) | 3 | 0.002 | 0.002 | 0.998 | 0.329 | 0.658 |
| CRC (16S) | 5 | 0.000 | 0.000 | 1.000 | 0.108 | 0.265 |
| Crohn's (16S) | 4 | 0.000 | 0.000 | 1.000 | 0.094 | 0.211 |

Across all 42 task–family combinations the noise share runs from **0.094 to 1.000**, and
in **14 of 42** the heterogeneity is estimated at exactly zero — the entire observed
cross-cohort spread is consistent with within-cohort sampling noise. In the *C. difficile*
task the position is almost reversed ($I^2 = 0.888$, noise share 0.108).

**The noise share is not a new statistic.** It is $\bar s^2/(\hat\tau^2 + \bar s^2)$, a
monotone transform of the same variance ratio $I^2$ summarises [22],
differing only in its ingredients — a Paule–Mandel $\hat\tau^2$ and the mean DeLong
variance, against Cochran's $Q$ and a typical within-study variance — and across the 42
combinations it tracks $1 - I^2$ at Spearman 0.965 (median absolute difference 0.013).
Table 2 reports both. What is new is not the decomposition but where the within-cohort
term comes from, and that its *distribution* covers the whole range.

Two readings must be kept apart. Where $\hat\tau > 0$ and $Q$ is significant, there is
evidence of genuine between-cohort heterogeneity — though the 42 $Q$ tests carry **no
multiplicity control** and their p-values are descriptive, which is a double standard
against the Benjamini–Hochberg correction §3.6 applies, and is stated rather than fixed
because no claim in this paper rests on an individual $Q$ test. Where $\hat\tau = 0$, **the correct
statement is that heterogeneity is not distinguishable from zero at this $K$, not that the
cohorts are homogeneous**: Cochran's $Q$ has very little power at $K = 3$–5. That caveat
does not weaken the argument, it is the argument. A reader given "AUROC 0.70 ± 0.04 across
five cohorts" cannot tell whether the ±0.04 is heterogeneity that will persist in the next
cohort or noise that would vanish with larger cohorts — and at these cohort counts, often
neither can the analysis.

Honest next-cohort intervals are consequently wider than the confidence interval usually
reported. For the interval this paper recommends — the naive $t$ prediction interval —
the ratio to the naive confidence interval runs from **1.28 to 3.16** with a median of
**2.33**, taken over the 42 task–family combinations as the mean across seeds of each
combination, Paule–Mandel only (Figure 6). Every width statement in this paper names its
procedure, and Table 2 reports all three side by side; the ratio for the random-effects PI,
which §3.3 and §4 conclude under-covers and do not recommend, is 1.12 to 3.47 (median
2.28).

### 3.3 The confidence interval is not a next-cohort statement, and gets worse with more cohorts (RQ1, RQ3; Figure 7, Table 3)

On 552 real nested cohort hold-out evaluations per procedure, at nominal 95%:

| Procedure | Target | Coverage | 95% cluster bootstrap, cohort (task) | Mean width | Truncated: all ($K$=3/4/5/8) | Wider than 0.5: all ($K$=3/4/5/8) |
|---|---|---|---|---|---|---|
| Naive CI for the mean | observed | **0.611** | 0.482–0.734 (0.519–0.758) | 0.195 | 0.000 (0/0/0/0) | 0.018 (0.109/0/0/0) |
| Empirical quantiles of the $K$ estimates | observed | 0.645 | 0.529–0.755 (0.541–0.708) | 0.192 | 0.000 (0/0/0/0) | 0.000 (0/0/0/0) |
| Random-effects PI, logit scale | *true* | 0.862 | 0.750–0.955 (0.773–0.990) | 0.417 | 0.000 (0/0/0/0) | 0.332 (1.000/0.043/0.623/0.000) |
| Random-effects PI | *true* | 0.888 | 0.797–0.962 (0.827–0.986) | 0.437 | 0.270 (1.000/0.026/0.181/0.140) | 0.353 (1.000/0.052/0.703/0.000) |
| Random-effects PI (HKSJ) | *true* | 0.888 | 0.797–0.962 (0.827–0.986) | 0.437 | 0.270 (1.000/0.026/0.181/0.140) | 0.353 (1.000/0.052/0.703/0.000) |
| RE PI, $\tau$ fixed at 0.055 [1] | observed | 0.913 | 0.813–0.995 (0.796–1.000) | 0.333 | 0.000 (0/0/0/0) | 0.000 (0/0/0/0) |
| **Naive $t$ prediction interval** | observed | **0.969** | 0.920–1.000 (0.946–0.996) | 0.462 | **0.225 (0.272/0.026/0.232/0.309)** | 0.332 (0.467/0.209/**0.841**/0.000) |
| **Naive $t$ PI, logit scale** | observed | **0.971** | 0.938–0.995 (0.949–0.988) | 0.438 | **0.000 (0/0/0/0)** | 0.286 (0.359/0.113/0.804/0.005) |
| Next-cohort PI (assembled) | observed | 0.976 | 0.935–1.000 (0.951–1.000) | 0.589 | 0.487 (1.000/0.496/0.435/0.290) | 0.565 (1.000/0.878/0.862/0.000) |

**The Target column is not decoration.** The random-effects prediction intervals target
$\theta_{K+1}$, the next cohort's *true* performance, omitting the new cohort's own sampling
variance by construction [25]; this design scores against a *measured*
AUROC that contains it. Those rows are therefore the coverage of procedures answering a
different question, reported for contrast and not as competitors, and ranking all nine in
one column without that annotation is the error this paper is about. The prevalence
baseline is excluded here and in every other coverage summary (§2, §3.1). The intervals
resample **held-out cohorts**, not evaluations: the 552 evaluations are 24 cohorts scored
once per (model family, seed), so a Wilson interval over all 552 would be about three times
too narrow (Supplementary §S1). **The cohort is not the only defensible unit, and it is the
more generous one:** two cohorts of one task share $K-2$ of the inner estimates their
intervals are built from, plus the disease, assay and heterogeneity, so the bound on
independent information is the **four tasks**. The table gives that bootstrap in
parentheses; it is *narrower*, not wider, because four clusters cannot reach the tails, so
it is descriptive only and no two procedures should be separated by either bound
(Supplementary §S1).

**The logit-scale interval the cited literature actually prescribes.** [15]
constructs the prediction interval for a $c$-statistic on the logit scale and
[16] identifies that scale as keeping the between-study $c$-statistic closest
to normal. Evaluated here, it covers **0.971** [0.938–0.995] against the AUROC-scale
interval's 0.969 [0.920–1.000] — indistinguishable — while being **5% narrower** (0.438
against 0.462) and **never truncated** (0.000 against 0.225). **The width advantage does
not replicate:** on the transcriptome corpus it covers 0.891 against 0.906 and is *wider*
(0.502 against 0.451), so the scale does not decide calibration. We keep the AUROC-scale
interval as the default, because a reader can compute it in one line from quantities
already in front of them, and recommend the logit form where an interval that cannot
degenerate to $[0,1]$ matters — at $K \lesssim 4$ (Supplementary §S2.3).

**The procedure that won the clinical-prediction comparison, evaluated here.** Fixing
$\tau$ at 0.055 instead of estimating it gave [1] near-nominal coverage
at every number of studies. Their constant is imported unchanged — never fitted to or
tuned on these corpora — and lands close to the median $\hat\tau$ of 0.059 measured here.
As a ninth arm it covers **0.913** [0.813–0.995] against the $t$ prediction interval's
0.969, while being **28% narrower** (0.333 against 0.462) and **never truncated**. In
simulation it covers the observed next-cohort estimate between 0.918 and 0.992 across all
seven settings and four cohort counts, the flattest profile here; but it is the only arm
that cannot adapt, and in the homogeneous setting at $K$ = 12 it is 0.283 wide against the
$t$ interval's 0.209, because a fixed $\tau$ cannot shrink when there is nothing to
shrink. The two frequentist answers to an unestimable $\tau$ trade coverage against width;
neither dominates, and both beat estimating it (§4).

**How much of this coverage was earned (RQ3; Table 15).** An interval truncated at 0 or 1
cannot fail on the truncated side, so coverage cannot be read without the truncation rate,
and the table above now gives it per $K$ for all nine procedures. The assembled procedure's
apparently perfect 1.000 at three cohorts is produced *entirely* by intervals that are the
whole of $[0,1]$ — 100% truncated, 100% wider than 0.5 — as is the random-effects PI's.
**For the recommended interval the degeneracy is neither confined to small $K$ nor
monotone in it**, which the submitted version got wrong by quoting only $K$=3: truncation
runs 27.2%, 2.6%, 23.2% and **30.9%** at $K$ = 3, 4, 5 and 8 — highest at the *largest*
cohort count, because the shotgun AUROCs sit near 0.8 and the upper bound reaches 1 — and
at $K$=5 the interval exceeds width 0.5 in **84.1%** of cases. The headline 0.969 is earned
in part at every cohort count here, not only below four. **The logit-scale form is truncated
0.000 of the time at every $K$**, by construction. So on the AUROC scale the interval must
be truncated to $[0,1]$ and the rate reported; the logit form avoids this and is what we
recommend wherever degeneracy would otherwise read as calibration. The confidence interval
is never truncated, being never wide enough.

**Which way the misses fall.** The interval's centre is one cohort short of the model it is
judged against (§2), so it is low by the deployment gain of §3.8 and the misses should be
asymmetric upward. They are: 130 of the naive confidence interval's 215 misses (60.5%) fall
above the upper bound, 137 of the bootstrap's 196 (69.9%) and 46 of the random-effects PI's
62 (74.2%). This is a property of the design, and it means these real-data coverages are if
anything *optimistic* about an interval used to forecast a deployed model.

The pooled number also has a trend with cohort count, **but on real data that trend is
perfectly confounded with task and must not be read as a cohort-count effect**:

| cohorts used to build the interval | 3 | 4 | 5 | 8 |
|---|---|---|---|---|
| *the only task with this count* | Crohn's (16S) | CRC (16S) | Obesity (16S) | CRC (shotgun) |
| Naive CI for the mean | 0.848 | 0.687 | 0.572 | **0.488** |
| Empirical quantiles of the $K$ estimates | 0.565 | 0.522 | 0.674 | 0.729 |
| Naive $t$ prediction interval | 0.946 | 0.991 | 1.000 | 0.947 |

The nested design fixes the cohorts available to an interval at $K-1$ per task and no two
tasks share a $K$, so **each column is one task** — a different disease, assay, feature
space and heterogeneity. The alternative explanation is in §3.2's own table: the $K$=3
column is Crohn's ($\hat\tau = 0.000$, noise share 1.000) and the $K$=8 column is shotgun
CRC ($\hat\tau = 0.058$, $I^2 = 0.583$), so the task with the most cohorts is also the most
heterogeneous, which would produce this pattern on its own. The submitted version called
this table "the decisive observation"; it is not evidence for a cohort-count effect.

Two designs that *can* separate them follow, and both support the claim. First, within one
task: building each interval from a random subset of $K'$ of the inner LOCO estimates E3
already computed holds task, assay, feature space, model, seed and target fixed while
varying only the cohort count (E15, Table 14). **The trend survives the de-confounding.** On
the nine-cohort shotgun task the naive confidence interval falls monotonically from
**0.823** at $K'$=3 through 0.734, 0.640, 0.570 and 0.540 to **0.488** at $K'$=8, while the
naive $t$ prediction interval stays between 0.936 and 0.947 and the empirical-quantile arm rises
from 0.464 to 0.730; the same decline appears in obesity (0.843 → 0.705 → 0.572) and 16S
CRC (0.861 → 0.687). The fixed-$\tau$ arm is flat too (0.937 to 0.942), and the comparison
that makes the mechanism plain is that at $K'$=3 it and the confidence interval have the
*same* mean width, 0.337, and cover 0.937 against 0.823: the confidence interval is not
mis-sized, it is pointed at the wrong quantity, and only it narrows as cohorts accumulate
(0.337 → 0.131, against 0.337 → 0.307). The claim is right and the evidence first offered
for it was not.
Second, the simulation below, where $K$ varies at a fixed data-generating process.

**The arm released as `bootstrap_pi` is not a bootstrap.** Its inner resample draws one
element of a resampled index set, which is exactly uniform on the $K$ observed estimates, so
the outer resample cancels and the procedure is a Monte-Carlo approximation to the
**empirical quantiles of the $K$ per-cohort estimates** — at $K$=3, $[\min\hat\theta, \max\hat\theta]$. The arithmetic was never wrong, only the name, so no number changes. It
fails in the opposite direction for a structural reason — quantiles of $K$ points cannot
leave their observed range, so it is anticonservative where $K$ is smallest — but **that is
a property of this estimator, not of bootstrapping over cohorts**: a bootstrap-$t$, or a
bootstrap of the predictive quantity, does not share it, and none is evaluated here (§4,
(xv)).

The simulation with known ground truth (89 991 intervals across five settings with normal
between-cohort effects) agrees and extends the trend (Figure 8, Table 4). Coverage of the
*true* next-cohort performance by the naive CI falls from 0.864 at $K=3$ to 0.762 at
$K=12$; of the *observed* estimate, from 0.775 to **0.455**. It falls monotonically with
heterogeneity too: 0.921 (homogeneous) to 0.706 (strong).

**Does the confidence interval at least answer its own question? (RQ1; Table 13.)** The
claim that it "answers a different question" has to be checked against *its* question too,
and in the submitted version it was not: no result file recorded coverage of $\mu$. Each
replicate now contributes one fresh-cohort oracle draw of $\mu$, the mean true AUROC over
the population of cohorts for a model trained on $K-1$ cohorts. **The confidence interval
under-covers $\mu$ as well, on average at every $K$**: 0.883, 0.896, 0.891 and 0.918 at
$K$ = 3, 5, 8 and 12 against a nominal 0.95 (Monte-Carlo SE 0.011 at that cell, $n$=500),
reproduced independently by the AUROC-level simulator (0.874 to 0.907). Those are means
over the five normal settings and **the shortfall is concentrated in the heterogeneous
ones**: at $K$=12 the homogeneous and mild cells are 0.940 and 0.944, at nominal within
Monte-Carlo error, against 0.888 and 0.890 for moderate+prevalence and strong. This is the shortfall the cross-validation literature predicts
— LOCO folds share training cohorts, so the fold estimates are positively dependent and the
naive $t$ standard error is biased downward [10] — and unlike the next-cohort
shortfall it does **not** grow with $K$. The two failures are of different orders, 0.88–0.92
for $\mu$ against **0.46–0.78** for the next cohort's measured AUROC, so the sentence this
interval supports is "approximately right about the population of cohorts, badly wrong
about the next one". The prediction intervals cover $\mu$ conservatively (0.966–1.000),
as they must, being wider.

**Is the simulation favourable by construction?** A random-effects interval assumes normal
between-cohort effects and the simulator draws them that way, so we added two
misspecification arms at the same heterogeneity (36 000 further intervals): Student $t_3$
and a contaminated two-point mixture, both scaled to unit variance so any change reflects
*shape*, not spread. Coverage barely moved — at most **1.3 percentage points** across the
three shapes, over every procedure.

That check is weaker than it looks, and we say so rather than bank it: heterogeneity
enters through 50 feature coefficients and AUROC is a smooth function of their sum, so a
central-limit effect pulls the *induced* AUROC distribution back towards normality
whatever the feature-level shape (kurtosis 3.12–3.65 across arms). It establishes
robustness to non-normal **feature-level** effects, not to non-normality in AUROC space.

So we built the generator that does test it (Table 10). A binormal construction solves for
the class separation achieving a requested per-cohort AUROC, $d_g = \sqrt{2}\,\Phi^{-1}
(\theta_g)$, setting the between-cohort AUROC distribution directly at matched mean and
spread. Realised kurtosis then spans **2.54** (bimodal) to **5.32** (heavy-tailed) against
3.01 for the normal arm. Over 48 000 further evaluations **the recommended simple $t$
prediction interval moves by 0.004 across the three shapes** (0.929/0.930/0.933); the
random-effects PI moves by 0.030 and the naive confidence interval by 0.049. The procedure
the field uses is the one most sensitive to a distributional assumption it never states.

**On informativeness (RQ3).** Calibration is bought with width. At $K=3$ in simulation the
mean widths are 0.271 (naive CI), 0.499 (naive $t$ PI), 0.797 (random-effects PI) and
0.967 (assembled procedure) — the last spanning almost the whole of $[0,1]$. By $K=12$ the
naive $t$ PI (0.273) and the assembled procedure (0.272) coincide. **An honest next-cohort
interval at three cohorts is close to uninformative, and that is a fact about the
evidence, not a defect of the interval.**

### 3.4 The elaborate procedure does not beat the simple one

The assembled next-cohort procedure covers 0.976 (0.935–1.000) against the naive $t$
prediction interval's 0.969 (0.920–1.000) — a 0.7 percentage-point difference with almost
completely overlapping intervals — while being 27% wider (0.589 vs 0.462). We
therefore do **not** recommend it. The recommendation of this paper is the simple $t$
prediction interval over the per-cohort estimates, which any group can compute today.

A marginal ablation cannot establish that, because some *other* combination of the same
components might do better. We therefore searched the whole space: the four switches give
16 procedures, evaluated against the simple $t$ interval, its logit-scale counterpart and
the naive confidence interval on the same nested cohort hold-out design — 19 procedures ×
552 held-out-cohort evaluations over 24 cohorts, 10 488 in all (Table 11). The rule was
fixed before the run: a combination beats the simple interval only if its coverage is
closer to nominal **and** it is not wider, since width alone buys coverage. The
deployment shift is held at the median over E8's **estimable** rows, $\delta = 0.0118$
(§3.8), and a sensitivity sweep over $\delta \in \{0, 0.0030, 0.0118, 0.0245\}$ is
released with the results.

**No combination beats it, and none even gets closer to nominal.** The simple $t$
prediction interval covers 0.969 and is the closest of all 19 procedures to nominal; the
closest *variant* reaches 0.976 and is 25.4% wider (0.579 against 0.462). The naive
confidence interval, which is what the field actually reports, covers 0.611.

**This reverses a sub-conclusion of the submitted version.** That version reported that
"six variants do land closer to nominal", the best reaching 0.939, and invited a reader who
values calibration over width to prefer one of them. There are no such variants. The six
were exactly the six deployment-shift variants, and their apparent closeness was an
artefact of the prevalence baseline, which E12's summary included and E3's had always
excluded: that baseline's interval has width 0 at exactly 0.5 against a realised AUROC of
exactly 0.5, so **without** a shift it is counted as covered 24 times out of 24 and **with**
one as missed 24 times out of 24. The contamination ran in opposite directions for the two
halves of the search, deflating precisely the shift-on variants, and that is what produced
the ordering. With the baseline excluded, every coverage here matches Table 3 exactly where
the two previously disagreed (0.969 and 0.611 against 0.971 and 0.627), and the shift moves
coverage by 0.002 across the whole $\delta$ sweep. Component D does nothing at any magnitude
the study measures — the submitted conclusion, reached for the wrong reason.

The HKSJ switch is again exactly inert: all **8** pairs of variants differing only in it
are identical in both coverage and width, which is the algebraic identity of §3.5
confirmed across the whole space rather than at one point.

### 3.5 Only one of the four components does any work, and it is a choice of estimand (Figure 9, Table 5)

The $2^4$ ablation in simulation isolates each switch (coverage of the observed
next-cohort estimate; coverage of the true next-cohort performance; mean width):

| Component | off | on | effect |
|---|---|---|---|
| A: noise-separated $\tau^2$ | 0.979 / 0.998 / 0.417 | 0.871 / 0.957 / 0.297 | **lowers coverage** |
| B: HKSJ standard error | 0.9252 / 0.9772 / 0.3569 | 0.9253 / 0.9772 / 0.3572 | **none** |
| C: new cohort's sampling variance | 0.867 / 0.955 / 0.291 | 0.984 / 0.999 / 0.423 | **the one that matters** |
| D: deployment shift | 0.926 / 0.978 / 0.358 | 0.925 / 0.976 / 0.357 | negligible |

**Component C is not an empirical tuning win; it is which estimand the interval targets.**
With the new cohort's sampling variance on, the procedure targets $\hat\theta_{K+1}$, the
AUROC a finite new cohort would report, which is what both designs score against; with it
off it targets $\theta_{K+1}$, the new cohort's true performance, and is then correctly
narrower. The 0.867 → 0.984 jump is the estimand being redefined, and reading it as a
component that "works" would be the conflation this paper is about. The same applies to the
random-effects prediction intervals, marked TRUE in Table 3 for that reason.

Component B has *no* effect, to four decimal places, and this is not a numerical accident.
Under a Paule–Mandel $\tau^2$ the HKSJ standard error is **algebraically identical** to the
inverse-variance standard error: Paule–Mandel solves $\sum_g w_g(\hat\theta_g-\mu)^2 = k-1$
by construction, so

$$\mathrm{SE}^2_{\mathrm{HKSJ}} = \frac{1}{k-1}\cdot\frac{\sum_g w_g(\hat\theta_g-\mu)^2}{\sum_g w_g} = \frac{1}{\sum_g w_g} = \mathrm{SE}^2_{\mathrm{IV}}.$$

The ratio is 1.0000 in every Paule–Mandel case we tested across $k \in \{3,5,8,12\}$,
whereas under DerSimonian–Laird and REML — which do not solve that equation — it reaches
1.0599 and 1.0646. The identity is enforced by a unit test. We searched for a prior
statement of it and did not find one, which is not evidence that there is none: it follows
in one line from the two definitions and we claim nothing for it beyond an explanation of
why component B is inert. (Our HKSJ standard error is the modified, ad hoc corrected
Knapp–Hartung form, never shorter than the inverse-variance one [48]; that is
why the identity appears as exact equality rather than as a ratio below one.) We report
HKSJ as a *non-component* rather than as a contribution; on real data the random-effects PI and its
HKSJ version were identical over all 552 intervals (maximum width difference exactly 0).

### 3.6 Cross-cohort comparisons are badly underpowered (RQ4; Figure 10, Tables 6–7)

The framework is Boulesteix and colleagues': treat datasets as the sampling unit, test
over them as a clinical trial tests over patients, and compute how many are needed
[28, 29]; Couronné et al. tabulate that number at
a given between-dataset variance [30]. The input it needs is the
between-cohort SD of the *difference* between two methods in this protocol, which has not
been measured. Calibrated to that quantity in our own data — $\tau_d = 0.0151$ and mean
within-cohort variance of the difference $0.00200$, both medians over the **270 genuine
model-family pairs**; the submitted version used 0.0178 and 0.00232, which included 42
comparisons against the prevalence baseline that §3.1 excludes everywhere else — the
minimum difference detectable with 80% power is:

| cohorts $K$ | 3 | 5 | 8 | 9 | 12 | 20 |
|---|---|---|---|---|---|---|
| paired $t$-test (primary) | **0.155** | 0.080 | 0.055 | 0.050 | 0.045 | 0.035 |
| random-effects, HKSJ **with the variance floor** | 0.160 | 0.085 | 0.060 | 0.055 | 0.045 | 0.035 |
| random-effects, **unfloored** Knapp–Hartung | 0.155 | 0.080 | 0.055 | 0.050 | 0.045 | 0.035 |

Each entry is the first point of a 0.005 grid whose Monte-Carlo power ($n$ = 1000) reaches
0.80; the binomial standard error there is **0.012** and first crossing biases the estimate
downward, so the MDEs are optimistic and the underpowering conclusion conservative.
Equivalently, 80% power needs **44 cohorts** (46 with the floor) for a 0.02 AUROC
difference, 10 for 0.05 and 4 for 0.10. **The requirement depends far more on $\tau_d$ than
on the test, and the submitted version did not report the sweep its own result file
contains:** cohorts required for 0.02 run 44, 51, 88 and **238** at $\tau_d$ = 0.0151, 0.02,
0.05 and 0.10, and the MDE at $K$=3 runs 0.155, 0.160, 0.220 and *not reached by 0.300*.
As $\tau_d$ is itself a median of zero-truncated estimates this paper calls badly determined
(§3.2), read these as an order of magnitude at a stated $\tau_d$, not a requirement.

Set against the differences actually observed: across **270** model-family pairs (every
pair of the seven non-trivial families, in each of the six tasks, at every seed each family
was run with) the median absolute difference is **0.023**, and **93.9% of them fall below
the difference detectable at their own cohort count** by the paired $t$-test, over the 180
whose $K$ the design grid covers (98.9% at $K=3$, 91.1% at $K=5$, 86.7% at $K=9$; 94.4%
with the floor). **Not one comparison survives Benjamini–Hochberg**: 0 of 270 by the paired
$t$, where the submitted version reported 27 of 312 — and **19 of those 27 were comparisons
against the prevalence baseline**. Aggregating the five seeds within each (task, pair),
which is the honest family because seed replicates of one pair in one task are repeats of
one hypothesis, gives 0 of **126** distinct hypotheses. For reference, 53 of 270 and 20 of
126 have a raw $p<0.05$.

**The two tests differ by one `max()`, and that is the finding.** The paired $t$-test holds
its nominal level throughout (type-I error 0.042–0.052 across $K$). The floored
random-effects test has type-I error **0.000 at $K=3$** (0 of 2000 simulated null datasets
rejected), rising only to 0.013 at $K=8$, 0.038 at $K=30$ and 0.045 at $K=50$. **The
submitted version read that as a property of the random-effects test. It is not: it is
produced by a variance floor.** Our HKSJ standard error is the ad hoc corrected
Knapp–Hartung form $\max(\mathrm{SE}_{\mathrm{KH}}, \mathrm{SE}_{\mathrm{IV}})$
[48]. At equal within-cohort variances — which this simulator gives every cohort
by construction — the *raw* Knapp–Hartung standard error is algebraically the paired-$t$
one, $\sum w(\hat d_g-\mu)^2/[(k-1)\sum w] = s_d^2/k$, the pooled $\mu$ is the unweighted
mean and both tests refer to $t_{k-1}$, so the arms differ by the floor and nothing else
(Supplementary §S2.6). The floor binds on **70.2%** of null draws at $K$=3, substituting the
*assumed* sampling variance for a small *observed* residual spread in exactly the draws
where a test on that spread would reject. **Removing it as a third arm settles the
question: the unfloored arm is identical to the paired $t$ at all 320 grid points**, type-I
error and power alike. So the honest statement is not "the random-effects test is unusable
at small $K$" but **"the ad hoc floor on the HKSJ standard error, not the random-effects
model, destroys power at small $K$"** — §3.5 shows the adjustment is otherwise inert under
Paule–Mandel, so the floor is its only effect. Its power cost at $K$=3 is large, not, as the
submitted version said, "negligible": 0.007 against 0.179 at $\Delta = 0.05$, 0.236 against
0.508 at $\Delta = 0.10$, converging only at $\Delta = 0.15$ (0.745 against 0.787).

**One caveat covers all of it.** The type-I calibration above is established in a simulator
drawing $k$ **independent** cohort differences, while LOCO folds share training cohorts, so
on real data the differences are positively dependent and the naive $t$ standard error is
biased downward [10] — exactly what §3.3 establishes for the confidence interval.
The real-data paired $t$ is therefore if anything **anticonservative**, the 0.042–0.052
cannot be carried to the 270 real comparisons as a validated level, and the MDEs are
optimistic. Both errors point the same way.

An independent route to the same conclusion costs nothing to check. Changing only the
random seed moves a fold's AUROC by up to **0.089** for random forest and **0.061** for
gradient boosting (§3.9). **Seed noise inside one learner is larger than the median
difference between learners (0.023).**

### 3.7 Robustness (E7; full detail in Supplementary §S2)

The decomposition does not depend on the variance estimator: across the 60 configurations
in which every other setting is held fixed and only the within-cohort variance estimator
changes, median $\hat\tau$ is 0.0572 (DeLong), 0.0581 (bootstrap) and 0.0583
(Hanley–McNeil) [49], and the largest paired difference from DeLong in any single
configuration is 0.0133 (Supplementary §S2.1). It is sensitive, as it
should be, to choices that change the data. Medians over the same 12 task–model
configurations, de-duplicated, every other setting at default: the rank transform gives a
higher $\hat\tau$ (**0.045**) than log (0.029) or CLR (**0.022**); the prevalence filter is
**not monotone** — 0.029 at the 5% default against **0.065** unfiltered and **0.067** at
20%, for which we have no mechanism beyond the sketch in Supplementary §S2.2; and
subsampling every cohort to $n=50$ drives the noise share to **0.975**, so heterogeneity
becomes undetectable when cohorts are small. Computed on
the variance-stabilised logit scale [16] the conclusions are unchanged —
$I^2$, which is scale-free, agrees almost exactly across scales (Spearman 0.992).

Two specific threats were checked and dismissed. **Tuning:** E3 measures coverage at
default hyperparameters while E1 reports tuned models, but paired by task–family,
$\hat\tau$ is **identical in 7 of 12 combinations** and changes by at most 0.0107. The
twelve are two representative families (L2 logistic regression and random forest) across
the six tasks, not a sample of the 42 task–family combinations; the restriction is a cost
constraint, because nested selection multiplies the number of fits by the grid size.
**Harmonisation:** aligning cohorts on the union of genera makes a median third to half of
columns all-zero in any one cohort, but restricting to the core set present everywhere
*raises* $\hat\tau$ (**0.0290 → 0.0340**) rather than lowering it, so the heterogeneity is
not an artefact of padding.

### 3.8 LOCO is pessimistic about the deployed model, by a small and noisy amount (RQ5; Figure 11, Table 9)

In simulation, where the deployed model's true next-cohort performance is known, the LOCO
mean sits below it by 0.0245 ($K=3$), 0.0082 ($K=5$), 0.0045 ($K=8$) and 0.0015 ($K=12$).
The log-linear extrapolation recovers this well at $K \ge 5$ (estimated 0.0100 against a
true 0.0082 at $K=5$; 0.0041 against 0.0045 at $K=8$; 0.0020 against 0.0015 at $K=12$) but
is **not estimable at $K=3$**, which is exactly where the bias is largest.

On real data the estimate is available for 8 of 12 task–family combinations and is small
and noisy: median **+0.0118**, range **−0.0139 to +0.0417**, two of the eight negative. The
twelve are **two representative families (L2 logistic regression and random forest) across
the six tasks**, not twelve of the 42 — RQ5 rests on a quarter of the model families, which
is a limitation, not a sample (§4, (xii)). The four missing values are the two three-cohort
tasks, where the one-step extrapolation does not exist; they are recorded as not estimable
rather than zero, which matters because a median counting them as zero would be 0.0030, a
factor of four low (§3.4). We therefore report the deployment gap as real in direction but
too noisy at these cohort counts to correct for, consistent with component D moving
coverage very little once tested at the magnitude actually measured.

### 3.9 Which cohorts fall outside, and what it costs (Figure 12, Figure 13, Table 8)

The strongest correlate of a prediction interval missing is how compositionally distant
the held-out cohort is from the rest — **and this corpus cannot establish it**. Over the
552 evaluations (prevalence baseline excluded, as everywhere else) the point-biserial
correlation between coverage and the Bray–Curtis distance of the cohort centroid to the
rest is **−0.316** for the assembled procedure and **−0.272** for the naive $t$ PI. But
those 552 evaluations are **24 cohorts**, and the predictor is constant within a cohort:
aggregated to a coverage rate per cohort the correlations are −0.501 and −0.455, with
cluster-permutation $p$ of 0.013 and 0.021, and **after Benjamini–Hochberg across the 54
tests nothing here is significant** (0.559 for both). The submitted version reported
$p<10^{-4}$ from the evaluations treated as independent, which is the error §2 commits this
paper against. The direction is as expected and the effect the largest of six pre-label
descriptors, but 24 cohorts cannot resolve it; size and depth are weaker still. The single
hardest cohort is US-CRC-2 in the shotgun task (coverage 0.483 averaged over all nine
procedures; $n=56$; the largest Bray–Curtis distance to the rest, 0.486).

All of this is computationally free. Building one interval takes 0.1–0.2 ms for every
procedure except the bootstrap (24 ms), which is 0.0008%–0.004% of the model-fitting time
it annotates (bootstrap 0.40%).

### 3.10 Calibration transfers worse than discrimination

Everything above concerns AUROC, which is a statement about *ranking*. A clinical decision
depends on calibrated risk, so the obvious question is whether the problem is better or
worse for calibration. It is worse. Taking the Brier score recorded for every fold
alongside the AUROC, and comparing the cross-cohort coefficient of variation of each,
paired within task–family (36 combinations; AUROC and Brier are strongly inversely
related, Spearman **−0.789** over those 36 combinations, $p = 1\times10^{-8}$ — the
submitted version gave $p<10^{-100}$ from 690 folds nested in 30 cohorts, treated as
independent):

| | median cross-cohort coefficient of variation |
|---|---|
| AUROC | 0.125 |
| Brier score | **0.234** |

The relative cross-cohort spread in calibration is about **1.9 times** that in
discrimination, and the Brier coefficient of variation exceeds the AUROC one in **27 of 36**
combinations. A next-cohort interval on AUROC is already close to uninformative at three
cohorts (§3.3); for calibration the same exercise would be worse still. We report this as a
direction rather than developing it, because the decomposition machinery used here depends
on DeLong's closed-form within-cohort variance, which exists for AUROC and not for the Brier
score — building the equivalent for calibration is a separate piece of work and we do not
claim to have done it. (Brier is missing for the RBF-SVM folds — 29 of the 690 non-trivial folds (§3.1) — because that
estimator provides a decision function rather than calibrated probabilities under the
scikit-learn version pinned here; AUROC, being rank-based, is unaffected.)

### 3.11 A finding that constrains how these cohorts should be used

Every model family transfers **below chance** on the HIV task: LOCO AUROC 0.345–0.446
averaged over folds, individual folds as low as 0.222, only 4 of its 69 non-trivial fold evaluations above
0.5 (23 model–seed combinations × 3 cohorts; §3.1), consistently across all seven non-trivial families and all three held-out cohorts. A
model trained on two of these cohorts systematically ranks cases *below* controls in the
third. This is neither noise nor a pipeline bug: the same code transfers sensibly on the
other five tasks. The explanation is documented in the source literature — in these
cohorts sexual preference, not HIV status, is the dominant correlate of gut microbiome
composition [36] — so a classifier trained on one population composition can
invert in another. It is the sharpest illustration of the paper's point: no interval
centred on the other cohorts' mean would have anticipated it, and "mean ± SD" conveys none
of it.

### 3.12 Two pre-registered expectations that the data refuted

Recorded here rather than removed. **(i)** We expected naive LOCO prediction intervals to
*under*-cover, because they ignore between-cohort heterogeneity. They do not: in the pilot
simulation they covered at or above nominal in every setting, and in the full study the
naive $t$ prediction interval is the best-calibrated procedure tested. The undercoverage
claim was deleted rather than reworded; what survives is the narrower and better-supported
claim about the *confidence* interval. **(ii)** We expected the train-size (deployment)
bias to be negligible. In simulation at $K=3$ it is 0.0245 AUROC, the same order as the
differences cross-cohort comparisons are used to adjudicate — though on real data it is
too noisy to correct for (§3.8).

### 3.13 None of this is a property of 16S data (E13; Figure 14, Table 12)

Every result above comes from gut microbiome cohorts, so the obvious objection is that we
describe sparse compositional count data rather than multi-cohort evaluation. We tested
that on a corpus sharing none of its features: six whole-blood microarray cohorts
for active tuberculosis (GPL10558, 47231 shared probes, $n$ = 157-300) from Malawi, South
Africa, Kenya and the UK, adults and children, HIV prevalence 0-52%
[39, 40, 41, 38]. Dense
continuous expression replaces sparse counts; country and age replace sequencing protocol
as the reason cohorts differ.

The task is harder, and the **composition** of its cross-cohort spread is different.
Median LOCO AUROC is 0.788 (against 0.716 over the microbiome corpus's 42 task–family
combinations); median $\hat\tau$ is **0.0605**, **not** materially larger than the
microbiome corpus's 0.0591 computed the same way (Paule–Mandel, AUROC scale, baseline
excluded, median over task–family combinations). An earlier version called this corpus
"more heterogeneous" on the strength of a comparison against a stale figure from a
superseded E7 run (§S4); on the like-for-like comparison the two $\hat\tau$ are **close to
equal** and that part of the claim does not survive. What replicates, and is the part that
matters, is the *mix*: median $I^2$ **0.867** against 0.570 and noise share **0.205**
against 0.485 — between-cohort heterogeneity dominates sampling noise here, where in the 16S
corpus the two are comparable: the same $\hat\tau$ reached with much less noise around it.
(The submitted 0.216 was a *different* estimator — $\bar s^2$ over the observed sample
variance, not over $\hat\tau^2+\bar s^2$ — in a sentence whose point is that both sides are
computed the same way; one row returned 1.003, which a bounded ratio cannot. Conclusion
unchanged, direction slightly stronger.)
The naive $t$ prediction interval is 2.48 times the confidence interval's width.

Across 138 held-out-cohort evaluations **the grouping of the procedures is unchanged — the
prediction intervals above the random-effects intervals above the confidence interval and
the bootstrap — the confidence interval again under-covers, and the two weakest procedures
exchange places** (Figure 14). The naive confidence interval covers the
realised next-cohort AUROC **0.783** of the time [0.601-0.920] at nominal 95%; the naive
$t$ prediction interval 0.906 [0.804-1.000]; its logit-scale form 0.891; the assembled
interval 0.964; the random-effects interval 0.870; and the fixed-$\tau$ interval of
[1] 0.877 [0.761-0.978] at 0.275 width, repeating its microbiome
behaviour — the narrowest interval of the eight non-degenerate ones, a little below the
$t$ interval in coverage. The empirical-quantile arm is **worst here, at
0.667**, where on the microbiome corpus it is second-worst (0.645) and the confidence
interval is last — a statement about quantiles of six points, not about bootstrapping. The
random-effects interval is again
**exactly identical** with and without HKSJ, as §3.5 requires. **With six resampling
clusters the cluster bootstrap cannot resolve the upper tail at all — 6 of the 9 arms
return an upper bound of exactly 1.000 — so these bounds are descriptive and no two arms
should be separated by them.**

One difference cuts against us: the confidence interval under-covers *less* badly here
(0.783 against 0.611, or against 0.572 at the matched cohort count of five inner cohorts).
We have no mechanism the data supports — the transcriptome confidence interval is in fact
**narrower** at that matched count (0.210 against 0.254), so the explanation previously
given, that a larger $\hat\tau$ made it wider relative to the spread, is wrong in both
halves. We record that rather than invent a replacement. The gap to nominal is still 0.167.

## 4 Discussion

**What we are and are not claiming.** We claim no new estimator and no credit for the
confidence-versus-prediction-interval distinction, which predates this work
[14, 15, 16, 17];
nor for the idea of measuring whether such an interval covers, which
[1] did first, on 1603 external validations of fixed clinical prediction
models; nor for the power calculus over datasets, which is
[28, 30]. Our assembled procedure did not beat the
simple interval that literature already implies, and no combination of its components did
(§3.4) — an argument for adopting the established recommendation rather than a new one.
The contribution is the audit, in the setting where the model is refitted for every
held-out cohort: what the reported statistics estimate, what the spread is made of, how
the procedures behave at realistic cohort counts, how underpowered the comparisons are,
and what it costs to do better (almost nothing). Supplementary Table S1 places each piece
of prior work against ours on five axes.

**A reply to "use empirical Bayes".** [1] conclude that because $\tau$
cannot be estimated from a handful of studies it should come from a prior, the frequentist
alternatives having under-covered. We agree with the diagnosis and differ on the remedy.
The $\tau$-estimating interval does under-cover here, at the observed target (0.888) and
at its own true target in simulation (0.858 and 0.830 at $K$ = 8). But two frequentist
procedures that never estimate $\tau$ do not: the textbook $t$ prediction interval covers
0.969, and their own fixed-$\tau$ procedure 0.913, 28% narrower (§3.3). The $t$ interval
needs neither a prior nor an external constant, which matters when — as in multi-cohort
omics — there is no registry of 469 comparable models to estimate one from; the
fixed-$\tau$ interval is tighter and never degenerates, at the price of importing a
heterogeneity measured in another field and of being unable to narrow when the cohorts
really are homogeneous. A proper empirical-Bayes arm would need a prior over $\tau$ from
many independent benchmarks; with six tasks it would be fitted on the data it is applied
to, so we do not report one, and that comparison stays open.

**What should change in practice.** Three things, each cheap. Report a *prediction*
interval over the per-cohort estimates alongside the mean, and stop presenting a confidence
interval for the mean as a deployment forecast — at eight cohorts it contained the next
cohort's performance less than half the time here. Retain per-fold per-sample scores and
report the heterogeneity/noise decomposition: it is the only way a reader can tell whether
a spread will persist, and it costs microseconds. And treat a comparison at
$K \lesssim 10$ as underpowered unless a power calculation says otherwise — at the
heterogeneity measured here, differences below roughly 0.05 AUROC are undetectable at nine
cohorts, and that figure moves by a factor of four across plausible $\tau_d$ (§3.6).

**The recipe, in full.** The recommendation is small enough to state completely. Given
per-cohort estimates $\hat\theta_1,\dots,\hat\theta_K$ from a LOCO run, with
$\bar\theta$ their mean and $s$ their sample standard deviation, report

$$\bar\theta \;\pm\; t_{K-1,\,1-\alpha/2}\; s\sqrt{1 + 1/K}\,, \quad\text{then truncated to } [0,1]$$

as the interval for the next cohort, **instead of** the confidence interval
$\bar\theta \pm t_{K-1,1-\alpha/2}\, s/\sqrt{K}$. An earlier version said "instead of (or
beside)"; the "or beside" is withdrawn, because §3.3 shows the confidence interval is
mildly anticonservative even for the population mean it targets (0.88–0.92 against a
nominal 0.95 across $K$ = 3–12). The two differ only by
$\sqrt{K+1}$, so no new quantity is needed and nothing has to be re-run. **The truncation
is not optional and the earlier version omitted it:** every interval evaluated in this
paper was computed with `bounded=True`, so a reader following an untruncated recipe would
not obtain the widths in Table 3. **Report the truncation rate with the interval**, or use
the logit form, which cannot leave $[0,1]$ and was never truncated at any $K$ here.
Alongside it,
report $\hat\tau^2$ and the mean within-cohort sampling variance
$\bar s^2 = K^{-1}\sum_g s_g^2$, taking $s_g^2$ from DeLong on the held-out cohort's
stored scores, and state the noise share $\bar s^2/(\hat\tau^2 + \bar s^2)$. State $K$
next to both, and where $\hat\tau^2 = 0$ say "not distinguishable from zero at $K$ = …"
rather than "homogeneous".

**The recommendation does not depend on estimating heterogeneity.** This matters, because
$\hat\tau^2$ is badly determined at realistic cohort counts — exactly zero in 14 of 42
fits here, an artefact of small $K$ rather than evidence of homogeneity. The interval
above never forms $\hat\tau^2$ at all: it uses only $s$, whose uncertainty the $t$
quantile absorbs by construction. Heterogeneity enters only through the diagnostics
reported beside it, where a noisy estimate is reported as noisy rather than acted on.

**Why the random-effects prediction intervals under-covered, and why it is not
$\hat\tau^2$'s fault.** An earlier version attributed their shortfall to a badly determined
$\hat\tau^2$. That is the wrong mechanism, and saying so matters in a paper about estimand
discipline. The interval of [25] targets $\theta_{K+1}$, the next
cohort's *true* performance, omitting the new cohort's sampling variance
$s^2_{\text{new}}$ **by construction**, and both designs here score against a *measured*
AUROC that carries it. Its 0.888 and 0.870 are largely the coverage of a procedure answering a
different question, as §3.5's ablation confirms: adding $s^2_{\text{new}}$ alone moves
coverage of the observed estimate from 0.867 to 0.984, while the HKSJ standard error
changes it by less than $10^{-3}$.

**Largely, but not entirely; the qualification is new at revision.** Prediction
intervals that estimate $\tau$ are known to under-cover on their own terms:
[50] find the conventional interval reliable after REML only when
heterogeneity is large and study sizes similar, and [51] propose an
alternative for the same reason. That second mechanism is present in our data but is not
the one driving Table 3. In simulation the random-effects interval covers its own TRUE
target 0.980 at $K$ = 8 when cohorts are homogeneous, but 0.858 and 0.830 under moderate
and strong heterogeneity — a shortfall with no estimand mismatch to explain it. On real
data it covers 0.829 where the task–family $I^2$ exceeds 0.30 and 0.990 where it does not.
Both locate the problem in the high-heterogeneity regime, the *opposite* of the low-$I^2$,
unequal-size regime [50] identify, so their precise mechanism is
probably not ours — and the 0.990 is unearned anyway, every three-cohort interval in that
stratum being the whole of $[0,1]$ (Table 15). The omitted $s^2_{\text{new}}$ is the
dominant term, a $\tau$-estimating interval's own fragility a second, and the
recommendation follows from either. Tables 3 and 12 carry a Target
column for the same reason: one coverage column that ranks these procedures together
compares answers to different questions.

**Why a negative result about our own procedure is the useful one.** We assembled a
next-cohort interval from published components expecting it to beat the naive one. It did
not: its HKSJ component is algebraically inert under the primary $\tau^2$ estimator and
its deployment-shift component contributes nothing. Reporting that the simple procedure
suffices is a stronger recommendation than a complicated one.

**Limitations.** (i) The real-data design measures coverage of an *observed* next-cohort
estimate, not of a truth; the simulation covers the truth but is a model. Both are reported
because neither alone suffices, and they agree. (ii) It requires $K \ge 4$, so the two
three-cohort tasks — where the problem is most acute — contribute to the decomposition but
not to the real-data coverage analysis. (iii) The eight families include no neural network;
at these sample sizes boosting and regularised linear models are the appropriate strong
baselines for tabular data, and §3.6 shows between-family differences are mostly
undetectable here anyway. (iv) Two assays, not many. §3.13 replicates the comparison on six blood-transcriptome
cohorts and the simulations contain no omics structure, so the finding is not an artefact
of 16S data; but six cohorts give wide intervals, all three corpora are case–control, and
proteomic, imaging and electronic-health-record cohorts are untested. (v) Each dataset's processing pipeline is fixed by its authors, so cross-cohort
differences include their processing decisions — representative of real re-analysis
practice, but not a controlled variable. (vi) Subject-level overlap can be checked only at
the level of identifiers the sources publish. (vii) Within-cohort batch structure cannot be
assessed, as sequencing-run identifiers are not published consistently, so some of what we
attribute to between-cohort heterogeneity may be within-cohort batch effect
[52]. (viii) The absences in §1 rest on a reproducible keyword search, not a systematic review,
and that search has already failed once: its queries required an omics term or the omics
literature's names for the protocol, so they could not retrieve [1],
which is clinical and says leave-one-study-out, or [28, 30], which say "benchmark experiment" and "datasets". A referee found
both; two of the four absences claimed in the submitted version were withdrawn, and §1 now
states what they established. The queries have been renumbered to match §1, re-run with
those terms added and with a prior-art check for each (repository record) — but keyword
recall is still unknown, and this limitation has now been shown to bite. (ix) "The next cohort" is a draw from the same population as
the $K$ observed, whereas a clinician wants performance at *their* institution, which is
not an exchangeable draw from published research cohorts; §3.9 points the same way
(coverage degrades with compositional distance, $r = -0.316$, not significant at 24
cohorts). Our interval is a *lower bound* on deployment uncertainty; a confidence interval for the mean is not even that. (x) The
AUROC-level simulator must clip at the bounds of the AUROC scale, so the heavy-tailed arm
loses a little spread (realised SD 0.067 against 0.075; 1.4% of draws clipped), which makes
that arm mildly easier to cover and our stability result there slightly optimistic.
(xi) $\hat\tau = 0$ at small $K$ should never be read as "homogeneous"; the test has
little power there, and we flag this wherever the value appears. (xii) RQ5 — the
deployment gap — rests on **two of the eight model families** (L2 logistic regression and
random forest) across the six tasks, because the learning-curve estimate needs $O(K^2)$
extra fits; §3.8's "12 task–family combinations" are those two families, not twelve of the
42.
(xiii) The within-task analysis (Table 14) isolates the interval's cohort-count dependence
at a fixed target; it is not a simulation of running the study at smaller $K$, since a
model trained on three cohorts would also be a worse model. E4, where $K$ varies end to
end, includes that second effect. (xiv) $\mu$ is unobservable on real data, so Table 13 is
a simulation result only, and its $\mu$ carries a small Monte-Carlo error. (xv) The arm
released as `bootstrap_pi` is the empirical quantiles of the $K$ estimates, not a bootstrap
of a statistic (§3.3), and **no genuine bootstrap predictive interval is evaluated here**,
so nothing in this paper is evidence about bootstrap intervals in general. (xvi) The paired $t$-test's nominal level is
established under independent cohort differences, which LOCO violates, so on real data it
is if anything anticonservative (§3.6).

**Conclusion.** Leave-one-cohort-out cross-validation is the right protocol, summarised
with the wrong statistics. The mean and its confidence interval describe a population of
cohorts; practitioners want the next one. The distinction is free to respect, and the
information needed to respect it is already sitting in every LOCO run that has ever been
performed.

---

## Statements

**Data availability.** All three corpora are public: MicrobiomeHD,
`10.5281/zenodo.1146764` (CC BY-NC 4.0); Wirbel et al. 2019, `10.5281/zenodo.3517209`
(CC BY 4.0); and GEO series GSE37250, GSE39939, GSE39940 and GSE83456. No new data were
generated. The Zenodo download scripts verify every file against the repositories'
published MD5 manifests; GEO publishes no checksums, so the GEO downloader records the
SHA-256 of each file it fetched instead, which pins what was used without being able to
confirm it against the source.

**Code availability.** All code, configuration, the full test suite and every
machine-written result file are released with the paper. A single entry point reproduces
the study end to end in `--mode quick` or `--mode full`; hardware is detected rather than
assumed; library versions and the git commit are recorded with every run.

**Funding.** *(to be completed by the authors.)*

**Conflict of interest.** *(to be completed by the authors.)*

**Author contributions.** *(to be completed by the authors.)*

**Ethics.** This study is a secondary analysis of publicly available, de-identified data
and required no new ethical approval. Ethical approval for the original studies is
reported in their respective publications.


---



## References



1. van Leeuwen FD, Steyerberg EW, van Klaveren D, et al. Instability of the AUROC of Clinical Prediction Models. *Statistics in Medicine* 2025. doi:10.1002/sim.70011

2. Takada T, Nijman S, Denaxas S, et al. Internal-external cross-validation helped to evaluate the generalizability of prediction models in large clustered datasets. *Journal of Clinical Epidemiology* 2021. doi:10.1016/j.jclinepi.2021.03.025

3. de Jong VMT, Moons KGM, Eijkemans MJC, et al. Developing more generalizable prediction models from pooled studies and large clustered data sets. *Statistics in Medicine* 2021. doi:10.1002/sim.8981

4. Roberts DR, Bahn V, Ciuti S, et al. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 2017. doi:10.1111/ecog.02881

5. Bernau C, Riester M, Boulesteix AL, et al. Cross-study validation for the assessment of prediction algorithms. *Bioinformatics* 2014. doi:10.1093/bioinformatics/btu279

6. Pasolli E, Truong DT, Malik F, et al. Machine Learning Meta-analysis of Large Metagenomic Datasets: Tools and Biological Insights. *PLoS Computational Biology* 2016. doi:10.1371/journal.pcbi.1004977

7. Duvallet C, Gibbons SM, Gurry T, et al. Meta-analysis of gut microbiome studies identifies disease-specific and shared responses. *Nature Communications* 2017. doi:10.1038/s41467-017-01973-8

8. Wirbel J, Pyl PT, Kartal E, et al. Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer. *Nature Medicine* 2019. doi:10.1038/s41591-019-0406-6

9. Thomas AM, Manghi P, Asnicar F, et al. Metagenomic analysis of colorectal cancer datasets identifies cross-cohort microbial diagnostic signatures and a link with choline degradation. *Nature Medicine* 2019. doi:10.1038/s41591-019-0405-7

10. Bates S, Hastie T, Tibshirani R. Cross-validation: what does it estimate and how well does it do it?. *Journal of the American Statistical Association* 2024. doi:10.1080/01621459.2023.2197686

11. Dietterich TG. Approximate statistical tests for comparing supervised classification learning algorithms. *Neural Computation* 1998. doi:10.1162/089976698300017197

12. Nadeau C, Bengio Y. Inference for the Generalization Error. *Machine Learning* 2003. doi:10.1023/A:1024068626366

13. Varoquaux G. Cross-validation failure: Small sample sizes lead to large error bars. *NeuroImage* 2018. doi:10.1016/j.neuroimage.2017.06.061

14. Snell KI, Hua H, Debray TP, et al. Multivariate meta-analysis of individual participant data helped externally validate the performance and implementation of a prediction model. *Journal of Clinical Epidemiology* 2016. doi:10.1016/j.jclinepi.2015.05.009

15. Riley RD, Ensor J, Snell KIE, et al. External validation of clinical prediction models using big datasets from e-health records or IPD meta-analysis: opportunities and challenges. *BMJ* 2016. doi:10.1136/bmj.i3140

16. Snell KI, Ensor J, Debray TP, et al. Meta-analysis of prediction model performance across multiple studies: Which scale helps ensure between-study normality for the C-statistic and calibration measures?. *Statistical Methods in Medical Research* 2017. doi:10.1177/0962280217705678

17. Steyerberg EW, Nieboer D, Debray TP, et al. Assessment of heterogeneity in an individual participant data meta-analysis of prediction models: An overview and illustration. *Statistics in Medicine* 2019. doi:10.1002/sim.8296

18. Zhang Y, Cidan Y, Xu J, et al. CRC-TrustBench: benchmarking cross-study and cross-country generalization in gut metagenomic colorectal cancer prediction. *Frontiers in Microbiology* 2026. doi:10.3389/fmicb.2026.1971707

19. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Controlled Clinical Trials* 1986. doi:10.1016/0197-2456(86)90046-2

20. Paule R, Mandel J. Consensus values and weighting factors. *Journal of Research of the National Bureau of Standards* 1982. doi:10.6028/jres.087.022

21. Cochran WG. The Combination of Estimates from Different Experiments. *Biometrics* 1954. doi:10.2307/3001666

22. Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine* 2002. doi:10.1002/sim.1186

23. Hartung J, Knapp G. A refined method for the meta-analysis of controlled clinical trials with binary outcome. *Statistics in Medicine* 2001. doi:10.1002/sim.1009

24. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. *Statistics in Medicine* 2002. doi:10.1002/sim.1262

25. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. *Journal of the Royal Statistical Society Series A* 2009. doi:10.1111/j.1467-985X.2008.00552.x

26. DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. *Biometrics* 1988. doi:10.2307/2531595

27. Sun X, Xu W. Fast Implementation of DeLong's Algorithm for Comparing the Areas Under Correlated Receiver Operating Characteristic Curves. *IEEE Signal Processing Letters* 2014. doi:10.1109/LSP.2014.2337313

28. Boulesteix AL, Hable R, Lauer S, et al. A Statistical Framework for Hypothesis Testing in Real Data Comparison Studies. *The American Statistician* 2015. doi:10.1080/00031305.2015.1005128

29. Boulesteix AL, Wilson R, Hapfelmeier A. Towards evidence-based computational statistics: lessons from clinical research on the role and design of real-data benchmark studies. *BMC Medical Research Methodology* 2017. doi:10.1186/s12874-017-0417-2

30. Couronné R, Probst P, Boulesteix AL. Random forest versus logistic regression: a large-scale benchmark experiment. *BMC Bioinformatics* 2018. doi:10.1186/s12859-018-2264-5

31. Baxter NT, Ruffin MT, Rogers MAM, et al. Microbiota-based model improves the sensitivity of fecal immunochemical test for detecting colonic lesions. *Genome Medicine* 2016. doi:10.1186/s13073-016-0290-3

32. Zeller G, Tap J, Voigt AY, et al. Potential of fecal microbiota for early-stage detection of colorectal cancer. *Molecular Systems Biology* 2014. doi:10.15252/msb.20145645

33. Goodrich JK, Waters JL, Poole AC, et al. Human genetics shape the gut microbiome. *Cell* 2014. doi:10.1016/j.cell.2014.09.053

34. Gevers D, Kugathasan S, Denson LA, et al. The treatment-naive microbiome in new-onset Crohn's disease. *Cell Host & Microbe* 2014. doi:10.1016/j.chom.2014.02.005

35. Schubert AM, Rogers MAM, Ring C, et al. Microbiome data distinguish patients with Clostridium difficile infection and non-C. difficile-associated diarrhea from healthy controls. *mBio* 2014. doi:10.1128/mBio.01021-14

36. Noguera-Julian M, Rocafort M, Guillén Y, et al. Gut Microbiota Linked to Sexual Preference and HIV Infection. *EBioMedicine* 2016. doi:10.1016/j.ebiom.2016.01.032

37. Wang Q, Garrity GM, Tiedje JM, et al. Naive Bayesian classifier for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Applied and Environmental Microbiology* 2007. doi:10.1128/AEM.00062-07

38. Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Research* 2012. doi:10.1093/nar/gks1193

39. Kaforou M, Wright VJ, Oni T, et al. Detection of Tuberculosis in HIV-Infected and -Uninfected African Adults Using Whole Blood RNA Expression Signatures: A Case-Control Study. *PLoS Medicine* 2013. doi:10.1371/journal.pmed.1001538

40. Anderson ST, Kaforou M, Brent AJ, et al. Diagnosis of Childhood Tuberculosis and Host RNA Expression in Africa. *New England Journal of Medicine* 2014. doi:10.1056/NEJMoa1303657

41. Blankley S, Graham CM, Turner J, et al. The Transcriptional Signature of Active Tuberculosis Reflects Symptom Status in Extra-Pulmonary and Pulmonary Tuberculosis. *PLOS ONE* 2016. doi:10.1371/journal.pone.0162220

42. Milanese A, Mende DR, Paoli L, et al. Microbial abundance, activity and population genomic profiling with mOTUs2. *Nature Communications* 2019. doi:10.1038/s41467-019-08844-4

43. Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research* 2011.

44. Aitchison J. The Statistical Analysis of Compositional Data. *Journal of the Royal Statistical Society Series B* 1982. doi:10.1111/j.2517-6161.1982.tb01195.x

45. Cawley GC, Talbot NLC. On Over-fitting in Model Selection and Subsequent Selection Bias in Performance Evaluation. *Journal of Machine Learning Research* 2010.

46. Wilson EB. Probable Inference, the Law of Succession, and Statistical Inference. *Journal of the American Statistical Association* 1927. doi:10.1080/01621459.1927.10502953

47. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B* 1995. doi:10.1111/j.2517-6161.1995.tb02031.x

48. Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Medical Research Methodology* 2015. doi:10.1186/s12874-015-0091-1

49. Hanley JA, McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve. *Radiology* 1982. doi:10.1148/radiology.143.1.7063747

50. Partlett C, Riley RD. Random effects meta-analysis: Coverage performance of 95% confidence and prediction intervals following REML estimation. *Statistics in Medicine* 2017. doi:10.1002/sim.7140

51. Nagashima K, Noma H, Furukawa TA. Prediction intervals for random-effects meta-analysis: A confidence distribution approach. *Statistical Methods in Medical Research* 2019. doi:10.1177/0962280218773520

52. Gibbons SM, Duvallet C, Alm EJ. Correcting for batch effects in case-control microbiome studies. *PLoS Computational Biology* 2018. doi:10.1371/journal.pcbi.1006102
