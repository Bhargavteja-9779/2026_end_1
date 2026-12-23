# What does leave-one-cohort-out cross-validation estimate? An inferential audit of the multi-cohort omics evaluation protocol

---

## Abstract

**Motivation.** Leave-one-cohort-out (LOCO) cross-validation — training on all cohorts but
one and testing on the cohort held out — has become the recommended evaluation protocol in
multi-cohort omics. Its output is a set of per-cohort performance estimates, and these are
summarised using the statistics of ordinary cross-validation: a mean, a standard
deviation, a confidence interval, a paired test. Those statistics answer a different
question from the one readers ask of them. The clinical-prediction-model literature has
made this point for a decade and prescribes a prediction interval instead; what is missing
is not the prescription but evidence about how these procedures behave at the cohort counts
that actually occur.

**Results.** We audit the protocol on 30 public cohorts spanning five diseases and two
sequencing technologies, and in a hierarchical simulator with known ground truth. A
confidence interval for the mean across cohorts contains the next cohort's performance
61.1% of the time (95% cluster bootstrap over held-out cohorts 48.2–73.4) at a nominal 95%, and — because it narrows
towards the mean while next-cohort uncertainty does not — this **degrades as cohorts
accumulate**, from 84.8% at three cohorts to 48.8% at eight. Separating the observed
cross-cohort spread into between-cohort heterogeneity and within-cohort sampling noise, we
find the mix spans the entire possible range: the noise share runs from 9.4% to 100%
across task–model combinations, and in 14 of 42 the heterogeneity is estimated at zero. A
reader cannot tell which case they are in from a reported "mean ± SD". Cross-cohort method
comparison is severely underpowered: at the heterogeneity measured here, 80% power
requires a difference of 0.195 AUROC at three cohorts and 0.065 at nine, while 75% of the
observed differences between model families fall below the difference detectable at their
own cohort count, and 69 cohorts would be needed to detect a 0.02 AUROC difference.
A simple $t$ prediction interval over the per-cohort estimates is well calibrated
(96.9%, 92.0–100); a more elaborate procedure we assembled from published components was
**not** better (97.6%, 93.5–100) and was 27% wider, and a search over all 16 combinations
of its four components finds none that is both closer to nominal and no wider. That simple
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
with the paper; both datasets are public and DOI-versioned.

---

## Key Points

- LOCO cross-validation is the recommended multi-cohort omics protocol, but its output is
  summarised with statistics borrowed from i.i.d. cross-validation that target a different
  estimand. The prediction-interval remedy is established in clinical prediction modelling
  and has not transferred to omics benchmarking; this paper supplies the missing empirical
  evidence rather than a new estimator.
- A confidence interval for the mean covers the next cohort 61.1% of the time at nominal
  95%, and gets **worse** as cohorts accumulate (84.8% at $K$=3 → 48.8% at $K$=8).
- The split between genuine between-cohort heterogeneity and within-cohort sampling noise
  spans the full range in this corpus (noise share 9.4%–100%); it is computable from the
  per-sample scores a LOCO run already produces, and is not computable from a reported
  mean and SD.
- Cross-cohort comparisons are underpowered: 75% of observed between-family differences
  fall below what is detectable at their own cohort count, and seed noise within a single
  learner (up to 0.089 AUROC) exceeds the median difference between learners (0.048).
- Report a prediction interval, not a confidence interval. The simple $t$ prediction
  interval matched the elaborate procedure we built to beat it; no combination of that
  procedure's four components improves on it without being wider, and it is the least
  sensitive of all the procedures tested to the shape of the between-cohort distribution.

---

## 1 Introduction

When several independent cohorts measure the same disease, the field has converged on a
single way to evaluate a classifier built from them: train on all cohorts but one, test on
the cohort held out, repeat for each cohort in turn. The protocol travels under several
names — leave-one-cohort-out (LOCO), leave-one-dataset-out (LODO), leave-one-study-out,
cross-study validation, grouped cross-validation — and it is now recommended rather than
merely used. Cross-study validation was introduced precisely because within-study
cross-validation is optimistic about across-study transfer [1], and
large microbiome meta-analyses have since made LODO their headline evaluation
[2, 3, 4, 5].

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
correct coverage [6], continuing a line of work on what cross-validated error
means and how to test with it [7, 8] and on how wide the error bars
get at small samples [9]. That analysis assumes exchangeable observations. The
grouped protocol breaks exchangeability exactly where it matters: folds are *cohorts*, each
estimate carries both a heterogeneity and a sampling component, and $K$ is small and fixed
by nature rather than chosen. Those results do not transfer, and their authors do not claim
they do.

**One field has already solved this, and we are not claiming otherwise.** The
clinical-prediction-model literature has stated the confidence-interval/prediction-interval
distinction explicitly for a decade. Snell and colleagues report a prediction interval for
the c-statistic as "the performance expected in a new (external validation) study"
[10]; Riley and colleagues give the construction on the logit scale
[11]; Snell and colleagues examine which scale keeps the between-study
c-statistic approximately normal [12]. Closest of all, Steyerberg and
colleagues apply leave-one-study-out validation, report a pooled $c$-statistic with both a
confidence interval and a prediction interval, note that the two coincide when
heterogeneity is absent, and read the prediction interval as the plausible range in a new
setting [13]. **The recommendation to prefer a prediction interval
is therefore not new, and a reader who knows that literature should see us say so on the
first page rather than in a rebuttal letter.** What that paper does not do — the word
"coverage" does not occur in it — is ask how often such an interval actually contains the
next study's realised performance. Prescription is not validation, and it is validation
that is missing.

What has not happened is the transfer. The multi-cohort omics machine-learning literature
that popularised LOCO — the meta-analyses this paper's corpus is drawn from included
[2, 3, 4, 5] — reports a mean across held-out
cohorts with a standard deviation or a confidence interval, not a prediction interval, and
not a heterogeneity estimate. Two communities analyse the same experimental design and only
one of them has the inferential apparatus for it.

That gap would only justify a tutorial. The questions this paper answers are the empirical
ones that literature leaves open: how these procedures behave at the cohort counts that
occur in practice. We are not aware of prior work that (i) **evaluates the empirical coverage** of competing next-cohort procedures by
holding out whole cohorts and checking whether the interval contained the held-out cohort's
realised performance, (ii) shows that the confidence interval's coverage of the next cohort
**degrades as cohorts accumulate**, (iii) **decomposes** the observed cross-cohort spread
into heterogeneity and within-cohort sampling noise using the per-sample scores a grouped
run already stores, or (iv) quantifies the **statistical power** of cross-cohort method
comparison — the cohort count needed to detect a given difference. These are absences we
searched for and did not find, not proofs of absence; the queries, counts and retrieved
titles are in the repository, and §4 records their limits.

The machinery is all pre-existing. Random-effects meta-analysis supplies heterogeneity
estimation [14, 15], Cochran's $Q$ [16], $I^2$
[17], small-sample standard errors [18, 19] and
prediction intervals for a new study [20]. DeLong's estimator supplies
the within-cohort sampling variance of an AUROC and the covariance of two AUROCs on the same
samples [21, 22]. The second is the key to (iii): a LOCO run already
contains per-sample scores for every held-out cohort, so the within-cohort variance a
decomposition needs is available at no cost and is simply discarded.

We claim no novelty in these estimators, in the LOCO protocol, or in the
confidence-versus-prediction-interval distinction itself. The contribution is an
inferential audit of the protocol as practised, organised around five questions (RQ1–RQ5,
§2.7), each bound to a pre-specified experiment. Two of our own pre-registered
expectations were falsified by the data and are reported as such (§3.12).

## 2 Methods

**Data.** MicrobiomeHD (16S rRNA genus level; DOI `10.5281/zenodo.1146764`; CC BY-NC 4.0)
[3] supplies five case–control tasks — colorectal cancer, obesity, Crohn's
disease, *C. difficile* infection, HIV — built from the source studies
[23, 24, 25, 26, 27, 28]. All 35 archive files were MD5-verified. OTUs were collapsed to genus
with the RDP classifier at bootstrap confidence 0.5 [29]; samples with <100
assigned reads were dropped; counts converted to relative abundance. Ambiguous or off-task
disease labels were excluded *a priori* and the exclusion list is in the code. Wirbel et
al. (shotgun mOTUs2 species; DOI `10.5281/zenodo.3517209`; CC BY 4.0) [4, 30] supplies a nine-cohort colorectal cancer task and a second feature
space. Table 1 gives the 30 cohorts: $K \in \{3,4,5,6,9\}$, $n \in [20, 644]$, case
prevalence $\in [0.300, 0.901]$.

**Two further checks.** An AUROC-level simulator sets each cohort's true AUROC directly by solving a binormal model for the separation that attains it, so the shape of the between-cohort AUROC distribution is controlled rather than induced (E11). A component search evaluates all 16 on/off combinations of the proposed interval's four parts against the simple $t$ interval on the E3 design (E12), under a rule fixed before the run.

**Protocol.** For every (task, family, seed) we run LOCO and retain per fold the held-out
cohort's identity, size and prevalence, the AUROC, its DeLong variance, **the per-sample
scores**, the selected hyperparameters, the training cohort count, and AUPRC, balanced
accuracy, Brier score and expected calibration error. A cohort-ignorant pooled stratified
$k$-fold cross-validation runs alongside as a contrast. Eight model families span the usual
tiers with identical preprocessing, splits and tuning budgets [31]. AUROC
is primary for a specific reason: DeLong supplies its within-cohort sampling variance and
the covariance of two AUROCs on the same samples in closed form, which is what the
decomposition and the paired comparison require; no comparable estimator exists for AUPRC.
AUPRC and Brier are recorded regardless, and ranking families by AUPRC instead gives
Spearman correlations of +0.43 (obesity) to +0.96 (Crohn's). Preprocessing is fitted inside
each training fold only
(prevalence filter → transform → standardisation → classifier); the default transform is
$\log_{10}(x+\text{pseudocount})$, with relative abundance, centred log-ratio
[32] and within-sample rank compared in §3.7. Hyperparameters are selected by
an inner LOCO loop over training cohorts only, so that selection cannot see the held-out
cohort — the selection bias that follows when it can is well documented
[33].

**Inference procedures.** Under $\hat\theta_g = \mu + b_g + e_g$, $b_g \sim (0,\tau^2)$,
$e_g \sim (0, s_g^2)$, we compare: the naive confidence interval for the mean; the naive
$t$ prediction interval; a random-effects prediction interval
[20]; the same with the HKSJ standard error [18, 19];
a percentile bootstrap over cohorts; and an assembled next-cohort procedure whose four
components are ablated individually (§3.5). $\tau^2$ is reported under DerSimonian–Laird,
Paule–Mandel (primary) and REML.

**Judging the procedures.** Two designs. *Nested cohort hold-out on real data*: remove one
cohort entirely, build each interval from the remaining $K-1$, record whether it contains
the removed cohort's observed AUROC, rotate. This requires $K \ge 4$, so the two
three-cohort tasks are excluded from it. *Simulation with known ground truth*: a
hierarchical simulator with controlled heterogeneity and prevalence variation, cohort
sizes drawn from the real data, and the true next-cohort AUROC computed on 20 000 fresh
samples; settings homogeneous/mild/moderate/strong/moderate+prevalence,
$K \in \{3,5,8,12\}$. Coverage proportions on real data carry cluster bootstrap intervals resampling held-out
cohorts, because each cohort is evaluated once per (model family, seed) and those
evaluations are not independent; Wilson intervals [34] are used only where the
units genuinely are independent replicates, as in the simulation.

**Comparison and power.** Paired comparisons use the DeLong covariance, so that
$\operatorname{var}(\hat\theta_A-\hat\theta_B) = v_A+v_B-2\operatorname{cov}$, falling back
to the independence bound only where that is non-positive. Four tests are reported side by
side rather than selected between — paired $t$, Wilcoxon signed-rank (undefined and
reported as such for $K<5$), exhaustive sign-flip permutation, and a random-effects test
— with Benjamini–Hochberg control across tasks and family pairs [35]. Power is
computed by Monte-Carlo over the number of cohorts, calibrated to the between-cohort SD of
the method *difference* measured in our own data.

### 2.7 Research questions

| RQ | Question | Experiment | Outcome measure |
|---|---|---|---|
| RQ1 | What does the LOCO mean estimate; is its CI a next-cohort statement? | E3, E4 | Coverage of the held-out / next cohort, with cluster bootstrap intervals |
| RQ2 | How much of the spread is heterogeneity vs sampling noise? | E2 | $\tau^2$, $I^2$, $Q$, noise share |
| RQ3 | Are next-cohort intervals informative at realistic $K$? | E3, E4 | Interval width and coverage vs $K$ |
| RQ4 | How many cohorts does a comparison need? | E6 | Power vs $K$; minimum detectable effect; required $K$ |
| RQ5 | By how much does LOCO understate the deployed model? | E8, E4 | Extrapolated one-step gain; LOCO mean minus true $\theta$ |

## 3 Results

### 3.1 The protocol's own by-products are enough (Figure 1, Figure 2, Table 1)

720 LOCO folds were evaluated across 6 tasks × 8 model families × seeds, with 720 matching
pooled cross-validation folds. Cohort-ignorant pooled cross-validation is optimistic
relative to LOCO by a median of **0.086 AUROC** (interquartile range 0.051–0.165;
Figure 3), reproducing the motivation for the protocol [1] on this
corpus and confirming that the grouped design is doing real work.

### 3.2 The heterogeneity/noise mix spans the whole range (RQ2; Figure 4, Figure 5, Table 2)

Decomposing each task–family run with the DeLong within-cohort variances gives a result
that is more useful than a single headline. Medians over the seven non-trivial families:

| Task | $K$ | median $\hat\tau$ | median $I^2$ | median noise share | median CI width | median PI width |
|---|---|---|---|---|---|---|
| *C. difficile* (16S) | 3 | 0.146 | 0.886 | 0.108 | 0.542 | 0.940 |
| Obesity (16S) | 6 | 0.094 | 0.858 | 0.340 | 0.230 | 0.607 |
| CRC (shotgun) | 9 | 0.058 | 0.583 | 0.437 | 0.130 | 0.408 |
| HIV (16S) | 3 | 0.002 | 0.002 | 0.998 | 0.329 | 0.658 |
| CRC (16S) | 5 | 0.000 | 0.000 | 1.000 | 0.108 | 0.265 |
| Crohn's (16S) | 4 | 0.000 | 0.000 | 1.000 | 0.094 | 0.211 |

Across all 42 task–family combinations the noise share runs from **0.094 to 1.000**, and
in **14 of 42** the heterogeneity is estimated at exactly zero — the entire observed
cross-cohort spread is consistent with within-cohort sampling noise. In the *C. difficile*
task the position is almost reversed ($I^2 = 0.886$, noise share 0.108).

Two readings must be kept apart. Where $\hat\tau > 0$ and $Q$ is significant, there is
evidence of genuine between-cohort heterogeneity. Where $\hat\tau = 0$, **the correct
statement is that heterogeneity is not distinguishable from zero at this $K$, not that the
cohorts are homogeneous**: Cochran's $Q$ has very little power at $K = 3$–5. That caveat
does not weaken the argument, it is the argument. A reader given "AUROC 0.70 ± 0.04 across
five cohorts" cannot tell whether the ±0.04 is heterogeneity that will persist in the next
cohort or noise that would vanish with larger cohorts — and at these cohort counts, often
neither can the analysis.

Honest next-cohort intervals are consequently 1.12 to 3.49 times wider than the
confidence interval usually reported (median ratio **2.29**; Figure 6).

### 3.3 The confidence interval is not a next-cohort statement, and gets worse with more cohorts (RQ1, RQ3; Figure 7, Table 3)

On 552 real nested cohort hold-out evaluations per procedure, at nominal 95%:

| Procedure | Coverage | 95% cluster bootstrap CI | Mean width |
|---|---|---|---|
| Naive CI for the mean | **0.611** | 0.482–0.734 | 0.195 |
| Cohort percentile bootstrap | 0.645 | 0.529–0.755 | 0.192 |
| Random-effects PI | 0.888 | 0.797–0.962 | 0.437 |
| Random-effects PI (HKSJ) | 0.888 | 0.797–0.962 | 0.437 |
| **Naive $t$ prediction interval** | **0.969** | 0.920–1.000 | 0.462 |
| Next-cohort PI (assembled) | 0.976 | 0.935–1.000 | 0.589 |

The confidence intervals here resample **held-out cohorts**, not individual evaluations.
The 552 evaluations are 24 held-out cohorts each evaluated once per (model family, seed),
and whether an interval contains a cohort's AUROC is driven far more by the cohort than
by which family produced the score. A Wilson interval over all 552 would treat those
repeats as independent trials and be roughly three times too narrow; we report the
cluster bootstrap throughout, and the comparison between the two is given in the
supplementary material.

The decisive observation is not the pooled number but its trend with cohort count:

| cohorts used to build the interval | 3 | 4 | 5 | 8 |
|---|---|---|---|---|
| Naive CI for the mean | 0.848 | 0.687 | 0.572 | **0.488** |
| Cohort percentile bootstrap | 0.565 | 0.522 | 0.674 | 0.729 |
| Naive $t$ prediction interval | 0.946 | 0.991 | 1.000 | 0.947 |

**Collecting more cohorts makes the confidence interval a worse forecast of the next
cohort, not a better one** — at eight cohorts it is wrong more often than it is right.
This is the predicted mechanism made visible: the interval narrows towards the mean while
next-cohort uncertainty stays at $\tau$. The percentile bootstrap over cohorts fails in
the opposite direction and for a structural reason: resampling $K$ cohort estimates cannot
produce an interval outside their observed range, so it is anticonservative exactly where
$K$ is smallest.

The simulation with known ground truth (59 994 intervals across five settings with
normally distributed between-cohort effects; two further misspecification arms are reported
below) agrees and extends the trend
(Figure 8, Table 4). Coverage of the *true* next-cohort performance by the naive CI falls
from 0.864 at $K=3$ to 0.762 at $K=12$; coverage of the *observed* next-cohort estimate
falls from 0.775 to **0.455**. It also falls monotonically with heterogeneity: 0.921
(homogeneous), 0.877 (mild), 0.768 (moderate), 0.706 (strong).

**Is the simulation favourable by construction?** A random-effects interval assumes normal
between-cohort effects and the simulator draws them that way, so we added two
misspecification arms at the same heterogeneity (24 000 further intervals): Student $t_3$
(heavy-tailed) and a contaminated two-point mixture (bimodal, as two assay platforms would
give). All three are scaled to unit variance, so any change reflects the distribution's
*shape*, not its spread. Coverage barely moves — the largest difference across the three
shapes, over every procedure, is **1.3 percentage points** (naive CI 0.754/0.765/0.769 for
mixture/normal/$t_3$; naive $t$ PI 0.979/0.982/0.982), and widths differ by at most 0.014.

That check is weaker than it looks, and we say so rather than bank it. Heterogeneity enters
through 50 feature coefficients and AUROC is a smooth function of their sum, so a
central-limit effect pulls the *induced* AUROC distribution back towards normality whatever
the feature-level shape (kurtosis 3.12, 3.34, 3.65 in the normal, $t_3$ and mixture arms).
The arm establishes robustness to non-normal **feature-level** effects, not to
non-normality in AUROC space.

So we built the generator that does test it (Table 10). A binormal construction solves for
the class separation achieving a requested per-cohort AUROC, $d_g = \sqrt{2}\,\Phi^{-1}
(\theta_g)$, which lets the between-cohort AUROC distribution be set directly, at matched
mean and spread. The realised kurtosis then spans **2.54** (bimodal) to **5.32**
(heavy-tailed) against 3.01 for the normal arm — a far more severe test than the 3.12–3.65
the feature-level arms could reach. Over 36 000 further interval evaluations, **the
recommended simple $t$ prediction interval is almost unaffected: its coverage moves by
0.004 across the three shapes** (0.929/0.930/0.933). The random-effects PI moves by 0.030
and the naive confidence interval by 0.049 — the procedure the field uses is also the one
most sensitive to a distributional assumption it never states. The normality assumption
that worried us turns out not to be where the risk lies.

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
16 procedures, all evaluated against the simple $t$ interval on the same nested cohort
hold-out design (10 368 evaluations over 24 held-out cohorts, 18 procedures; Table 11).
The rule was fixed before the run — a combination beats the simple interval only if its
coverage is closer to nominal **and** it is not wider, since width alone buys coverage.

**No combination beats it.** Six variants do land closer to nominal — the best,
`[hksj+s2new+delta]`, reaches 0.939 against the simple interval's 0.971 — but every one of
them is wider, the best by 43% (0.631 vs 0.442). A reader who values nominal calibration
above width may legitimately prefer one of those six, and we report them for that reason;
a reader who wants the most coverage per unit width should use the simple interval, whose
error is in the conservative direction. The naive confidence interval, which is what the
field actually reports, covers 0.627. The HKSJ switch is again exactly inert: all **8**
pairs of variants differing only in it are identical in both coverage and width, which is
the algebraic identity of §3.5 confirmed across the whole space rather than at one point.

### 3.5 Only one of the four components does any work (Figure 9, Table 5)

The $2^4$ ablation in simulation isolates each switch (coverage of the observed
next-cohort estimate; coverage of the true next-cohort performance; mean width):

| Component | off | on | effect |
|---|---|---|---|
| A: noise-separated $\tau^2$ | 0.979 / 0.998 / 0.417 | 0.871 / 0.957 / 0.297 | **lowers coverage** |
| B: HKSJ standard error | 0.9252 / 0.9772 / 0.3569 | 0.9253 / 0.9772 / 0.3572 | **none** |
| C: new cohort's sampling variance | 0.867 / 0.955 / 0.291 | 0.984 / 0.999 / 0.423 | **the one that matters** |
| D: deployment shift | 0.926 / 0.978 / 0.358 | 0.925 / 0.976 / 0.357 | negligible |

Component B has *no* effect, to four decimal places, and this is not a numerical accident.
Under a Paule–Mandel $\tau^2$ the HKSJ standard error is **algebraically identical** to the
inverse-variance standard error: Paule–Mandel solves $\sum_g w_g(\hat\theta_g-\mu)^2 = k-1$
by construction, so

$$\mathrm{SE}^2_{\mathrm{HKSJ}} = \frac{1}{k-1}\cdot\frac{\sum_g w_g(\hat\theta_g-\mu)^2}{\sum_g w_g} = \frac{1}{\sum_g w_g} = \mathrm{SE}^2_{\mathrm{IV}}.$$

The ratio is 1.0000 in every Paule–Mandel case we tested across $k \in \{3,5,8,12\}$,
whereas under DerSimonian–Laird and REML — which do not solve that equation — it reaches
1.0599 and 1.0646. The identity is enforced by a unit test. We report HKSJ as a
*non-component* rather than as a contribution; on real data the random-effects PI and its
HKSJ version were identical over all 552 intervals (maximum width difference exactly 0).

### 3.6 Cross-cohort comparisons are badly underpowered (RQ4; Figure 10, Tables 6–7)

Calibrated to the between-cohort SD of the method difference measured in our own data
($\tau_d = 0.0219$, mean within-cohort variance of the difference $0.0029$), the minimum
difference detectable with 80% power is:

| cohorts $K$ | 3 | 5 | 8 | 9 | 12 | 20 |
|---|---|---|---|---|---|---|
| minimum detectable $\Delta$AUROC | **0.195** | 0.105 | 0.070 | 0.065 | 0.055 | 0.040 |

Equivalently, 80% power requires **69 cohorts** to detect a 0.02 AUROC difference, 13 for
0.05 and 6 for 0.10.

Set against the differences actually observed: across 168 model-family pairs the median
absolute difference is 0.048, and **75% of the observed differences fall below the
difference detectable at their own cohort count** (87.5% at $K=3$, where 0 of 56 pairs
reach significance after Benjamini–Hochberg; 71.4% at $K=5$; 53.6% at $K=9$). Only 23 of
168 comparisons are significant after correction by the paired $t$-test, and 20 of 168 by
the random-effects test.

Two tests behave very differently at small $K$, evaluated at the same measured
$\tau_d = 0.0219$. The paired $t$-test holds its nominal level throughout (type-I error
0.040–0.052 across $K$). The random-effects test is severely conservative exactly where it
is most needed: its type-I error is **0.000 at $K=3$** (0 of 2000 simulated null datasets
rejected), rising only to 0.013 at $K=8$, 0.041 at $K=30$ and 0.044 at $K=50$ — it does not
reach the nominal 5% anywhere in the grid, with correspondingly negligible power. A test
that never rejects is not a conservative choice; it is an uninformative one.

An independent route to the same conclusion costs nothing to check. Changing only the
random seed moves a fold's AUROC by up to **0.089** for random forest and **0.061** for
gradient boosting (§3.9). **Seed noise inside one learner is larger than the median
difference between learners.**

### 3.7 Robustness (E7)

The decomposition does not depend on the variance estimator: median $\hat\tau$ is 0.0306
(DeLong), 0.0314 (bootstrap), 0.0317 (Hanley–McNeil) [36]. It is sensitive, as it
should be, to choices that change the data: the rank transform gives a higher median
$\hat\tau$ (0.058) than log (0.029) or CLR (0.034), and the prevalence filter matters
greatly — 0.087 ($I^2=0.72$) unfiltered, 0.031 at 5%, 0.000 at 20%. Subsampling every
cohort to $n=50$ drives the noise share to 0.987 and $\hat\tau$ to 0.011: heterogeneity
becomes undetectable when cohorts are small. The decomposition is also computed on the
variance-stabilised logit scale, which [12] established as keeping the
between-study distribution of the c-statistic closest to normal; we adopt their result
rather than re-deriving it. The conclusions are unchanged there: $I^2$, which is scale-free,
agrees almost exactly between the two scales (Spearman 0.992 over the 12 task–family
combinations, e.g. 0.867 vs 0.872 for *C. difficile* with logistic regression, 0.000 vs
0.000 for Crohn's). $\hat\tau$ itself is *not* comparable across scales, being in AUROC
units in one case and logit units in the other, so we do not compare it.

**Does untuned-model coverage transfer to tuned models?** E3 measures coverage at default hyperparameters while E1 reports tuned models; if tuning
changed the heterogeneity structure the coverage conclusions would not carry over. We ran
nested selection on and off across all six tasks and both probe families. Paired by
task–family the effect is negligible: $\hat\tau$ is **identical in 7 of 12 combinations**
and changes by at most 0.0107 (median 0.0000, mean +0.0012); the noise share changes by at
most 0.103. Tuning does what it should to the mean — up to +0.048 AUROC, shotgun CRC with
logistic regression — without materially changing how the spread divides. (Comparing *medians* across the
pooled arms rather than pairwise would suggest a large shift, from $\hat\tau$ 0.014 to
0.031; that is an artefact of ties at zero moving which row the median lands on, and the
paired comparison is the correct one.)

**Is the heterogeneity an artefact of harmonisation?** Cohorts are aligned on the *union*
of genera, so a median third to half of the columns are entirely zero in any one cohort
(0.34–0.50 median across the five 16S tasks). Such a zero is ambiguous — the genus may be absent, or unobservable given that cohort's
primers — so it is fair to ask whether the heterogeneity is an artefact of that ambiguity.
We repeated the decomposition on the **core** genera observed in every cohort. It is not
an artefact, and the direction inverts: the core set *raises* median $\hat\tau$ from
0.0141 to 0.0340 and *lowers* the median noise share from 0.949 to 0.748 ($I^2$ 0.107 to
0.323). The per-combination direction is not uniform (CRC/logistic 0.0141 → 0.000,
Crohn's/logistic 0.000 → 0.035, 5 of 12 zero under both), so we do not claim the core set is
the better representation — only what the arm tests: the union is not manufacturing the
heterogeneity, and if anything understates it. $\tau^2$ estimator choice matters in the expected
direction (median 0.019 DL, 0.032 REML, 0.044 PM).

### 3.8 LOCO is pessimistic about the deployed model, by a small and noisy amount (RQ5; Figure 11, Table 9)

In simulation, where the deployed model's true next-cohort performance is known, the LOCO
mean sits below it by 0.0245 ($K=3$), 0.0082 ($K=5$), 0.0045 ($K=8$) and 0.0015 ($K=12$).
The log-linear extrapolation recovers this well at $K \ge 5$ (estimated 0.0100 against a
true 0.0082 at $K=5$; 0.0041 against 0.0045 at $K=8$; 0.0020 against 0.0015 at $K=12$) but
is **not estimable at $K=3$**, which is exactly where the bias is largest.

On real data the estimate is available for 8 of 12 task–family combinations (the two
three-cohort tasks are excluded) and is small and noisy: median **+0.0118**, range
**−0.0139 to +0.0417**, with two of the eight negative. We therefore report the
deployment gap as real in direction but too noisy at these cohort counts to be worth
correcting for, and we do not recommend applying the correction — consistent with
component D contributing nothing in the ablation (§3.5).

### 3.9 Which cohorts fall outside, and what it costs (Figure 12, Figure 13, Table 8)

The strongest correlate of a prediction interval missing is how compositionally distant
the held-out cohort is from the rest: the point-biserial correlation between coverage and
Bray–Curtis distance of the cohort centroid to the remaining cohorts is −0.309
($p < 10^{-4}$) for the assembled procedure and −0.266 ($p < 10^{-4}$) for the naive $t$
PI. Cohort size and sequencing depth are weaker and inconsistent correlates. The single
hardest cohort is US-CRC-2 in the shotgun task (coverage 0.435; $n=56$; the largest
Bray–Curtis distance to the rest, 0.486).

All of this is computationally free. Building one interval takes 0.1–0.2 ms for every
procedure except the bootstrap (24 ms), which is 0.0008%–0.004% of the model-fitting time
it annotates (bootstrap 0.40%).

### 3.10 Calibration transfers worse than discrimination

Everything above concerns AUROC, which is a statement about *ranking*. A clinical decision
depends on calibrated risk, so the obvious question is whether the problem is better or
worse for calibration. It is worse. Taking the Brier score recorded for every fold
alongside the AUROC, and comparing the cross-cohort coefficient of variation of each,
paired within task–family (36 combinations; AUROC and Brier are strongly inversely related
across folds, Spearman −0.778, $p < 10^{-100}$):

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
claim to have done it. (Brier is missing for the RBF-SVM folds — 29 of 690 — because that
estimator provides a decision function rather than calibrated probabilities under the
scikit-learn version pinned here; AUROC, being rank-based, is unaffected.)

### 3.11 A finding that constrains how these cohorts should be used

Every model family transfers **below chance** on the HIV task: LOCO AUROC 0.345–0.446
averaged over folds, individual folds as low as 0.222, only 4 of 69 fold evaluations above
0.5, consistently across all seven non-trivial families and all three held-out cohorts. A
model trained on two of these cohorts systematically ranks cases *below* controls in the
third. This is neither noise nor a pipeline bug: the same code transfers sensibly on the
other five tasks. The explanation is documented in the source literature — in these
cohorts sexual preference, not HIV status, is the dominant correlate of gut microbiome
composition [28] — so a classifier trained on one population composition can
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

## 4 Discussion

**What we are and are not claiming.** We claim no new estimator and no credit for the
confidence-versus-prediction-interval distinction: random-effects meta-analysis, DeLong
variances, prediction intervals for a new study, the LOCO protocol and the recommendation
to report one [10, 11, 12, 13] all predate this work. Our assembled procedure did not improve
on the simple interval that literature already implies, and no combination of its
components did either (§3.4) — itself an argument for adopting the established
recommendation rather than a new one. The contribution is the audit: what the reported
statistics estimate, what the spread is made of, how the procedures behave at the cohort
counts that occur, how underpowered the comparisons are, and what it costs to do better
(almost nothing).

**What should change in practice.** Three things, each cheap. Report a *prediction*
interval over the per-cohort estimates alongside the mean, and stop presenting a confidence
interval for the mean as a deployment forecast — at eight cohorts it contained the next
cohort's performance less than half the time here. Retain per-fold per-sample scores and
report the heterogeneity/noise decomposition: it is the only way a reader can tell whether
a spread will persist, and it costs microseconds. And treat a cross-cohort comparison at
$K \lesssim 10$ as underpowered unless a power calculation says otherwise — at the
heterogeneity measured here, differences below roughly 0.07 AUROC are undetectable at nine
cohorts.

**The recipe, in full.** The recommendation is small enough to state completely. Given
per-cohort estimates $\hat\theta_1,\dots,\hat\theta_K$ from a LOCO run, with
$\bar\theta$ their mean and $s$ their sample standard deviation, report

$$\bar\theta \;\pm\; t_{K-1,\,1-\alpha/2}\; s\sqrt{1 + 1/K}$$

as the interval for the next cohort, instead of (or beside) the confidence interval
$\bar\theta \pm t_{K-1,1-\alpha/2}\, s/\sqrt{K}$. The two differ only by
$\sqrt{K+1}$, so no new quantity is needed and nothing has to be re-run. Alongside it,
report $\hat\tau^2$ and the mean within-cohort sampling variance
$\bar s^2 = K^{-1}\sum_g s_g^2$, taking $s_g^2$ from DeLong on the held-out cohort's
stored scores, and state the noise share $\bar s^2/(\hat\tau^2 + \bar s^2)$. State $K$
next to both, and where $\hat\tau^2 = 0$ say "not distinguishable from zero at $K$ = …"
rather than "homogeneous". That is the whole of it; our implementation is released, but the
formula above is the contribution a reader needs.

**Why a negative result about our own procedure is the useful one.** We assembled a
next-cohort interval from published components expecting it to beat the naive one. It did
not; its HKSJ component is algebraically inert under the primary $\tau^2$ estimator, and
its deployment-shift component contributes nothing. That is more useful than reporting a
0.7-point gain as a win: it tells practitioners the simple procedure suffices, which is a
stronger recommendation than a complicated one.

**Limitations.** (i) The real-data design measures coverage of an *observed* next-cohort
estimate, not of a truth; the simulation covers the truth but is a model. Both are reported
because neither alone suffices, and they agree. (ii) It requires $K \ge 4$, so the two
three-cohort tasks — where the problem is most acute — contribute to the decomposition but
not to the real-data coverage analysis. (iii) The eight families include no neural network;
at these sample sizes boosting and regularised linear models are the appropriate strong
baselines for tabular data, and §3.6 shows between-family differences are mostly
undetectable here anyway. (iv) Our cohorts are gut-microbiome case–control studies. The
argument is about the protocol rather than the assay, and the simulations (§3.3) contain no
microbiome structure at all, but we have not tested it on transcriptomic or proteomic
cohorts. (v) Each dataset's processing pipeline is fixed by its authors, so cross-cohort
differences include their processing decisions — representative of real re-analysis
practice, but not a controlled variable. (vi) Subject-level overlap can be checked only at
the level of identifiers the sources publish. (vii) Within-cohort batch structure cannot be
assessed, as sequencing-run identifiers are not published consistently, so some of what we
attribute to between-cohort heterogeneity may be within-cohort batch effect
[37]. (viii) The four absences in §1 rest on a keyword search, not a
systematic review. It is reproducible — queries, counts and retrieved titles are in the
repository with our reading of each, and no record refutes any of the four — but keyword
recall is unknown and one search returned only five records, as consistent with a narrow
query as with a real absence. (ix) "The next cohort" is a draw from the same population as
the $K$ observed. A clinician wants performance at *their* institution, which is not an
exchangeable draw from published research cohorts. §3.9 points the same way: coverage
degrades with compositional distance from the training cohorts ($r = -0.309$), so a site
unlike them is exactly where the interval fails. Our interval is a *lower bound* on
deployment uncertainty; a confidence interval for the mean is not even that. (x) The
AUROC-level simulator must clip at the bounds of the AUROC scale, so the heavy-tailed arm
loses a little spread (realised SD 0.067 against 0.075; 1.4% of draws clipped), which makes
that arm mildly easier to cover and our stability result there slightly optimistic.
(xi) $\hat\tau = 0$ at small $K$ should never be read as "homogeneous"; the test has
little power there, and we flag this wherever the value appears.

**Conclusion.** Leave-one-cohort-out cross-validation is the right protocol, summarised
with the wrong statistics. The mean and its confidence interval describe a population of
cohorts; practitioners want the next one. The distinction is free to respect, and the
information needed to respect it is already sitting in every LOCO run that has ever been
performed.

---

## Statements

**Data availability.** Both datasets are public and DOI-versioned: MicrobiomeHD,
`10.5281/zenodo.1146764` (CC BY-NC 4.0); Wirbel et al. 2019,
`10.5281/zenodo.3517209` (CC BY 4.0). No new data were generated. Download scripts verify
every file against the repositories' published MD5 manifests.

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



1. Bernau C, Riester M, Boulesteix AL, et al. Cross-study validation for the assessment of prediction algorithms. *Bioinformatics* 2014. doi:10.1093/bioinformatics/btu279

2. Pasolli E, Truong DT, Malik F, et al. Machine Learning Meta-analysis of Large Metagenomic Datasets: Tools and Biological Insights. *PLoS Computational Biology* 2016. doi:10.1371/journal.pcbi.1004977

3. Duvallet C, Gibbons SM, Gurry T, et al. Meta-analysis of gut microbiome studies identifies disease-specific and shared responses. *Nature Communications* 2017. doi:10.1038/s41467-017-01973-8

4. Wirbel J, Pyl PT, Kartal E, et al. Meta-analysis of fecal metagenomes reveals global microbial signatures that are specific for colorectal cancer. *Nature Medicine* 2019. doi:10.1038/s41591-019-0406-6

5. Thomas AM, Manghi P, Asnicar F, et al. Metagenomic analysis of colorectal cancer datasets identifies cross-cohort microbial diagnostic signatures and a link with choline degradation. *Nature Medicine* 2019. doi:10.1038/s41591-019-0405-7

6. Bates S, Hastie T, Tibshirani R. Cross-validation: what does it estimate and how well does it do it?. *Journal of the American Statistical Association* 2024. doi:10.1080/01621459.2023.2197686

7. Dietterich TG. Approximate statistical tests for comparing supervised classification learning algorithms. *Neural Computation* 1998. doi:10.1162/089976698300017197

8. Nadeau C, Bengio Y. Inference for the Generalization Error. *Machine Learning* 2003. doi:10.1023/A:1024068626366

9. Varoquaux G. Cross-validation failure: Small sample sizes lead to large error bars. *NeuroImage* 2018. doi:10.1016/j.neuroimage.2017.06.061

10. Snell KI, Hua H, Debray TP, et al. Multivariate meta-analysis of individual participant data helped externally validate the performance and implementation of a prediction model. *Journal of Clinical Epidemiology* 2016. doi:10.1016/j.jclinepi.2015.05.009

11. Riley RD, Ensor J, Snell KIE, et al. External validation of clinical prediction models using big datasets from e-health records or IPD meta-analysis: opportunities and challenges. *BMJ* 2016. doi:10.1136/bmj.i3140

12. Snell KI, Ensor J, Debray TP, et al. Meta-analysis of prediction model performance across multiple studies: Which scale helps ensure between-study normality for the C-statistic and calibration measures?. *Statistical Methods in Medical Research* 2017. doi:10.1177/0962280217705678

13. Steyerberg EW, Nieboer D, Debray TP, et al. Assessment of heterogeneity in an individual participant data meta-analysis of prediction models: An overview and illustration. *Statistics in Medicine* 2019. doi:10.1002/sim.8296

14. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Controlled Clinical Trials* 1986. doi:10.1016/0197-2456(86)90046-2

15. Paule R, Mandel J. Consensus values and weighting factors. *Journal of Research of the National Bureau of Standards* 1982. doi:10.6028/jres.087.022

16. Cochran WG. The Combination of Estimates from Different Experiments. *Biometrics* 1954. doi:10.2307/3001666

17. Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine* 2002. doi:10.1002/sim.1186

18. Hartung J, Knapp G. A refined method for the meta-analysis of controlled clinical trials with binary outcome. *Statistics in Medicine* 2001. doi:10.1002/sim.1009

19. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. *Statistics in Medicine* 2002. doi:10.1002/sim.1262

20. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. *Journal of the Royal Statistical Society Series A* 2009. doi:10.1111/j.1467-985X.2008.00552.x

21. DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. *Biometrics* 1988. doi:10.2307/2531595

22. Sun X, Xu W. Fast Implementation of DeLong's Algorithm for Comparing the Areas Under Correlated Receiver Operating Characteristic Curves. *IEEE Signal Processing Letters* 2014. doi:10.1109/LSP.2014.2337313

23. Baxter NT, Ruffin MT, Rogers MAM, et al. Microbiota-based model improves the sensitivity of fecal immunochemical test for detecting colonic lesions. *Genome Medicine* 2016. doi:10.1186/s13073-016-0290-3

24. Zeller G, Tap J, Voigt AY, et al. Potential of fecal microbiota for early-stage detection of colorectal cancer. *Molecular Systems Biology* 2014. doi:10.15252/msb.20145645

25. Goodrich JK, Waters JL, Poole AC, et al. Human genetics shape the gut microbiome. *Cell* 2014. doi:10.1016/j.cell.2014.09.053

26. Gevers D, Kugathasan S, Denson LA, et al. The treatment-naive microbiome in new-onset Crohn's disease. *Cell Host & Microbe* 2014. doi:10.1016/j.chom.2014.02.005

27. Schubert AM, Rogers MAM, Ring C, et al. Microbiome data distinguish patients with Clostridium difficile infection and non-C. difficile-associated diarrhea from healthy controls. *mBio* 2014. doi:10.1128/mBio.01021-14

28. Noguera-Julian M, Rocafort M, Guillén Y, et al. Gut Microbiota Linked to Sexual Preference and HIV Infection. *EBioMedicine* 2016. doi:10.1016/j.ebiom.2016.01.032

29. Wang Q, Garrity GM, Tiedje JM, et al. Naive Bayesian classifier for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Applied and Environmental Microbiology* 2007. doi:10.1128/AEM.00062-07

30. Milanese A, Mende DR, Paoli L, et al. Microbial abundance, activity and population genomic profiling with mOTUs2. *Nature Communications* 2019. doi:10.1038/s41467-019-08844-4

31. Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research* 2011.

32. Aitchison J. The Statistical Analysis of Compositional Data. *Journal of the Royal Statistical Society Series B* 1982. doi:10.1111/j.2517-6161.1982.tb01195.x

33. Cawley GC, Talbot NLC. On Over-fitting in Model Selection and Subsequent Selection Bias in Performance Evaluation. *Journal of Machine Learning Research* 2010.

34. Wilson EB. Probable Inference, the Law of Succession, and Statistical Inference. *Journal of the American Statistical Association* 1927. doi:10.1080/01621459.1927.10502953

35. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B* 1995. doi:10.1111/j.2517-6161.1995.tb02031.x

36. Hanley JA, McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve. *Radiology* 1982. doi:10.1148/radiology.143.1.7063747

37. Gibbons SM, Duvallet C, Alm EJ. Correcting for batch effects in case-control microbiome studies. *PLoS Computational Biology* 2018. doi:10.1371/journal.pcbi.1006102
