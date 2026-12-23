# What does leave-one-cohort-out cross-validation estimate? An inferential audit of the multi-cohort omics evaluation protocol

*Working draft — Introduction and Methods. Results, Discussion and the abstract are
written only after the corresponding experiments have run; no number appears in this file
that is not read from a result file.*

---

## Key Points

- Leave-one-cohort-out (LOCO) cross-validation is the recommended evaluation protocol in
  multi-cohort omics, but its output is summarised with statistics borrowed from i.i.d.
  cross-validation, which answer a different question.
- A confidence interval for the mean across cohorts is routinely read as a forecast for
  the next cohort. It is not one, and the mismatch **grows** as cohorts accumulate.
- The spread of per-cohort performance can be separated into between-cohort heterogeneity
  and within-cohort sampling noise using information a LOCO run already produces; in this
  corpus the mix runs from entirely noise to almost entirely heterogeneity, and a reader
  cannot tell which case they are in without computing it.
- At the cohort counts that actually occur (K = 3–9), honest next-cohort intervals are
  wide, and cross-cohort method comparisons are badly underpowered relative to the
  differences such comparisons are used to adjudicate.
- We recommend reporting a prediction interval over the per-cohort estimates together
  with the heterogeneity/noise decomposition. A more elaborate procedure we assembled did
  **not** improve on this simple one.

---

## Introduction

When several independent cohorts measure the same disease, the field has converged on a
single way to evaluate a classifier built from them. A model is trained on all cohorts but
one and tested on the cohort held out; this is repeated for each cohort in turn. The
protocol travels under several names — leave-one-cohort-out (LOCO), leave-one-dataset-out
(LODO), leave-one-study-out, cross-study validation, grouped cross-validation — and it is
now recommended rather than merely used. Cross-study validation was introduced precisely
because within-study cross-validation is optimistic about across-study transfer, and large
microbiome meta-analyses have since made LODO their headline evaluation.

The protocol is sound. What happens to its output is not.

A LOCO run produces K numbers, one per held-out cohort. Papers summarise that set using
the vocabulary of ordinary cross-validation: a mean, a standard deviation, often a
standard error or a t-based 95% confidence interval, and frequently a paired test against
a competing method. Each of these statistics has a precise meaning, and in the grouped
setting that meaning is not the one readers take from it.

Three distinct quantities are at stake. Write $\theta_j$ for the performance, in cohort
$j$, of a model trained on the other cohorts, and $\hat\theta_j$ for its finite-sample
estimate in that cohort.

1. $\mu$, the **mean performance over the population of cohorts** from which these $K$
   were drawn. A $t$-based confidence interval on the $K$ fold estimates targets this.
   Its width shrinks towards zero as $K$ grows.
2. $\theta_{K+1}$, the performance **in the next cohort** — the quantity a practitioner
   deploying the model cares about. An interval for it cannot shrink below the
   between-cohort heterogeneity $\tau$, however many cohorts are collected. A *prediction*
   interval, not a confidence interval, targets this.
3. $\theta^{\text{full}}_{K+1}$, the next-cohort performance **of the model actually
   deployed**, which is fitted on all $K$ cohorts rather than $K-1$. LOCO never estimates
   this; it estimates performance at a training-set size one cohort smaller than the one
   that will be shipped.

Reporting (1) and discussing it as though it answered (2) is the central confusion, and it
is not subtle: as $K$ grows the confidence interval contracts towards a point while
next-cohort uncertainty converges to a positive constant. The two statements diverge in the
limit that practitioners regard as progress.

The analogous question for ordinary cross-validation has been answered. Bates, Hastie and
Tibshirani established what $K$-fold cross-validation estimates — the average error over
training sets of a given size, not the error of the particular fitted model — showed that
the naive cross-validation standard error is biased downward because folds are dependent,
and constructed intervals with correct coverage. That analysis assumes exchangeable
observations, and it is explicitly about the i.i.d. setting. The grouped protocol breaks
exchangeability in the one way that matters here: folds are *cohorts*, each fold estimate
carries both a heterogeneity component and a within-cohort sampling component, and $K$ is
small and fixed by nature rather than chosen by the analyst. None of those results
transfer, and their authors do not claim they do.

Every ingredient needed to repair the situation already exists, in a literature the
machine-learning evaluation community rarely draws on. Random-effects meta-analysis
supplies heterogeneity estimation, Cochran's $Q$, $I^2$, small-sample standard errors and
prediction intervals for a new study. DeLong's estimator supplies the sampling variance of
an AUROC within a single cohort, and its covariance for two AUROCs computed on the same
samples. The second of these is the key: a LOCO run already contains per-sample scores for
every held-out cohort, so the within-cohort variance that a random-effects decomposition
requires is available at no additional cost and is simply discarded.

This paper assembles those ingredients and asks what they say. We make no claim to novelty
in the statistical estimators, which are decades old, nor in the LOCO protocol itself. The
contribution is an inferential audit of the protocol as practised, on real data, with five
questions:

- **RQ1.** What does the LOCO mean estimate, and does a confidence interval for it behave
  as a next-cohort statement?
- **RQ2.** How much of the observed cross-cohort spread is between-cohort heterogeneity,
  and how much is within-cohort sampling noise?
- **RQ3.** Are next-cohort intervals informative at the cohort counts that actually occur?
- **RQ4.** How many cohorts does a cross-cohort method comparison need?
- **RQ5.** By how much does LOCO understate the model that is actually deployed?

Each question is bound to a pre-specified experiment with a pre-specified outcome measure,
on 30 cohorts spanning five diseases and two sequencing technologies, and on a
hierarchical simulator in which the truth is known by construction. Two of our own
pre-registered expectations were falsified by the data and are reported as such.

---

## Methods

### Data

**MicrobiomeHD** (16S rRNA amplicon; DOI `10.5281/zenodo.1146764`; CC BY-NC 4.0) supplies
five case–control tasks: colorectal cancer, obesity, Crohn's disease, *Clostridioides
difficile* infection and HIV. All 35 archive files were downloaded and verified against
the repository's MD5 manifest. De-novo OTUs were collapsed to genus using the RDP
classifier's bootstrap confidence at a threshold of 0.5; samples with fewer than 100
assigned reads were discarded; counts were converted to relative abundance; and the
genus-level read-assignment fraction was retained per cohort as a covariate for the error
analysis. Controls are the source's `H` and `nonIBD` labels. Ambiguous or off-task labels
(`nonCRC`, `nonCDI`, `postFMT_CDI`, `OW`, `IBDundef`, `nonNASH-OB`, `PSA`, `CIRR`, `MHE`)
were excluded *a priori*, and two studies carrying no usable disease-state field were
dropped; the exclusion list is in the code rather than left implicit.

**Wirbel et al.** (shotgun metagenomics, mOTUs2 species profiles; DOI
`10.5281/zenodo.3517209`; CC BY 4.0) supplies a ninth-cohort colorectal cancer task, a
second sequencing technology, and a second feature space (KEGG functional profiles) used
in the robustness analysis. All downloaded files were MD5-verified.

Within a task, cohorts are aligned to the **union** of observed features, with absent
features set to zero. The intersection would discard most of the feature space across
independently processed studies, and would additionally let the held-out cohort delete
columns from the training matrix; the union is label-free and determined only by which
feature names exist.

### Evaluation protocol

For every (task, model family, seed) we run leave-one-cohort-out evaluation and retain,
per fold, the held-out cohort's identity, size and case prevalence, the AUROC, the DeLong
variance of that AUROC, **the per-sample scores**, the selected hyperparameters, the
training cohort count, and AUPRC, balanced accuracy, Brier score and expected calibration
error. Retaining per-sample scores is the one non-standard requirement the analysis places
on practitioners, and it is what makes the decomposition possible.

AUROC is the primary metric because it is what this literature reports, because it is
invariant to the case prevalence that ranges from 0.30 to 0.90 across our cohorts, and
because a closed-form within-cohort sampling variance is available for it and not cheaply
for the alternatives.

A cohort-ignorant pooled stratified $k$-fold cross-validation is run alongside, as the
contrast that quantifies the optimism of sample-level cross-validation.

### Models

Eight families span the usual tiers: a prevalence-only baseline; $L_2$, $L_1$ and
elastic-net penalised logistic regression; random forest; histogram gradient boosting; an
RBF-kernel support vector machine; and $k$-nearest neighbours. These families are the
*subject matter* rather than competitors — the object under evaluation is the inference
procedure applied to their LOCO output — so all receive identical preprocessing, identical
splits and identical hyperparameter budgets, and none is handicapped. The prevalence-only
baseline is included so that a degenerate case (AUROC exactly 0.5, DeLong variance exactly
zero) is forced through every downstream procedure rather than quietly dropped.

Preprocessing is fitted inside each training fold only, as a pipeline: prevalence filter
at 5% of training samples, transform, standardisation, classifier. The default transform
is $\log_{10}(x + \text{pseudocount})$; relative abundance, centred log-ratio and
within-sample rank are compared in the robustness analysis.

Hyperparameters are selected by an inner leave-one-cohort-out loop over the **training
cohorts only**; the held-out cohort never enters selection. At most four inner cohorts are
scored, drawn deterministically from the seed, which bounds run time without changing
which cohorts are eligible. Where fewer than three training cohorts are available an inner
cohort split is impossible, pipeline defaults are used, and that is recorded per fold.

Five seeds (0–4) were declared in the configuration before any run. Seeds are never
selected after inspecting results. Which families require multiple seeds was settled by
measurement rather than by inspecting the algorithms, and the measurement is reported in
Results.

### Inference procedures compared

Let $\hat\theta_g$ be the AUROC in held-out cohort $g$ and $s_g^2$ its DeLong variance.
Under the usual random-effects measurement model
$\hat\theta_g = \mu + b_g + e_g$, with $b_g \sim (0, \tau^2)$ between cohorts and
$e_g \sim (0, s_g^2)$ within, we compare six ways of turning $\{(\hat\theta_g, s_g^2)\}$
into an interval:

1. **Naive confidence interval for the mean**, $\bar{\theta} \pm t_{K-1,1-\alpha/2}\,
   \mathrm{SD}/\sqrt{K}$ — the interval most often reported.
2. **Naive $t$ prediction interval**, $\bar{\theta} \pm t_{K-1,1-\alpha/2}\,
   \mathrm{SD}\sqrt{1 + 1/K}$.
3. **Random-effects prediction interval** in the Higgins–Thompson–Spiegelhalter form.
4. **The same with the Hartung–Knapp–Sidik–Jonkman standard error.**
5. **Percentile bootstrap over cohorts** — resampling the $K$ cohort estimates.
6. **An assembled next-cohort procedure** combining a noise-separated $\tau^2$, the HKSJ
   standard error, an explicit term for the new cohort's own sampling variance, and a
   deployment-shift correction. Its four components are ablated individually.

$\tau^2$ is reported under DerSimonian–Laird, Paule–Mandel and REML, with Paule–Mandel
pre-specified as primary. All intervals are clipped to the metric's range, which is itself
part of what makes small-$K$ intervals uninformative.

### How the procedures are judged

Two designs, because neither alone is sufficient.

**Nested cohort hold-out on real data.** One cohort is removed entirely; each interval is
built from the remaining $K-1$ cohorts; we record whether it contains the removed cohort's
observed AUROC; this rotates over cohorts. This measures what a practitioner would
experience, but the target is a finite-sample estimate rather than a truth, and it
requires $K \ge 4$, so the two three-cohort tasks are excluded from it.

**Simulation with known ground truth.** A hierarchical cohort simulator draws cohorts with
controlled between-cohort heterogeneity and prevalence variation; cohort sizes are taken
from the real data; the *true* next-cohort AUROC of a fitted model is computed on 20 000
fresh samples. Settings span homogeneous, mild, moderate, strong and
moderate-with-prevalence-variation; $K \in \{3, 5, 8, 12\}$. Here coverage is assessed
against both the true next-cohort performance and the observed estimate, which are
different targets and are reported separately.

Coverage proportions are reported with Wilson intervals, never as bare fractions.

### Method comparison and power

Comparisons between two model families on the same cohorts are paired, and the pairing is
taken seriously: because both methods are evaluated on the same held-out samples, the
variance of the difference uses the DeLong **covariance**,
$\operatorname{var}(\hat\theta_A - \hat\theta_B) = v_A + v_B - 2\operatorname{cov}$,
falling back to the independence bound only where that is non-positive. Four tests are
reported side by side rather than selected between: paired $t$, Wilcoxon signed-rank
(returned as undefined with a note when $K < 5$, where it has no power), an exhaustive
sign-flip permutation test (exact for $K \le 20$), and a random-effects test with the HKSJ
standard error. Multiplicity across tasks and family pairs is controlled by
Benjamini–Hochberg.

Power is computed by Monte-Carlo simulation over the number of cohorts, calibrated to the
between-cohort SD of the method *difference* measured in our own data, and reported as
power against $K$, as the minimum detectable difference at each $K$, and as the number of
cohorts required for 80% power.

### Reproducibility

All experiments are driven by a single entry point with `--mode quick` and `--mode full`;
hardware is detected rather than assumed (CPU, CUDA and MPS are each handled, and this
study ran on CPU only); library versions and the git commit are recorded with every run.
Figures and tables are generated exclusively from machine-written result files — no figure
draws a number that is not read from a results CSV, and a figure whose input is missing is
skipped and the omission recorded rather than filled in. A test suite covers the
statistical kernels against independent implementations and closed-form cases, and
separately covers the leakage and determinism properties the manuscript relies on; the
data-leakage audit and the tests that enforce each of its items are given in full in the
supplementary material.
