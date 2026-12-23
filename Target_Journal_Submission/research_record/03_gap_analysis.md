# Phase 3 — Literature and gap analysis

## 3.1 The practice this paper is about

Multi-cohort omics machine learning has converged on a protocol. When several independent
cohorts measure the same disease, a model is trained on all cohorts but one and tested on
the held-out cohort; this is repeated for each cohort in turn. The protocol goes by
several names — leave-one-cohort-out (LOCO), leave-one-dataset-out (LODO),
leave-one-study-out, cross-study validation, grouped cross-validation. It is now
*recommended* rather than merely used: the cross-study-validation line of work established
that within-study cross-validation is optimistic relative to across-study transfer, and
large microbiome meta-analyses adopted LODO as the headline evaluation.

The protocol's output is a set of K numbers — one performance estimate per held-out
cohort. Papers summarise this set in one of a small number of ways:

| Reported summary | What is implied to the reader |
|---|---|
| mean ± SD across cohorts | "performance is about this, give or take" |
| mean ± SEM, or a t-based 95% CI | "we know the mean to this precision" |
| mean with a range or boxplot | "performance lies somewhere in here" |
| a per-cohort forest plot | (the honest display; still leaves the estimand implicit) |
| a paired test of method A vs B across cohorts | "A beats B" |

## 3.2 The three estimands that get conflated

Let $\theta_j$ be the performance of a model trained on the other cohorts and deployed in
cohort $j$, and let $\hat\theta_j$ be its finite-sample estimate in cohort $j$.

1. **$\mu$ — the mean performance over the population of cohorts.** A confidence interval
   for $\mu$ shrinks as $K$ grows. This is what a t-based CI on the K fold estimates
   targets.
2. **$\theta_{K+1}$ — the performance in *the next* cohort.** This is what a practitioner
   deploying the model actually wants. An interval for it cannot shrink below the
   between-cohort heterogeneity $\tau$, no matter how large $K$ becomes. A *prediction*
   interval, not a confidence interval, targets this.
3. **$\theta^{\text{full}}_{K+1}$ — the performance in the next cohort of the model
   actually deployed**, which is trained on all $K$ cohorts rather than $K-1$. LOCO never
   estimates this; it estimates performance at training-set size $K-1$.

Reporting a CI for $\mu$ and discussing it as though it answered (2) is the central
confusion. It is not a subtle one: as $K$ grows the CI narrows toward a point while the
next-cohort uncertainty converges to $\tau > 0$.

## 3.3 What the literature already supplies

**Inference for i.i.d. cross-validation — solved.** Bates, Hastie & Tibshirani (JASA)
established what K-fold CV estimates — the average error over training sets of a given
size, not the error of the particular fitted model — showed that the naive CV standard
error is biased downward because folds are dependent, and constructed intervals with
correct coverage (nested CV). This is the correct anchor, and it is explicitly about the
i.i.d./exchangeable setting.

**Random-effects meta-analysis — solved, elsewhere.** Heterogeneity estimation
(DerSimonian–Laird, Paule–Mandel, REML), $Q$, $I^2$, the Hartung–Knapp–Sidik–Jonkman
small-$k$ standard error, and Higgins–Thompson–Spiegelhalter prediction intervals are
mature tools for combining study-level effects. They are built for *published effect
sizes with known within-study variances*, not for cross-validation fold outputs, and they
are essentially absent from the ML-evaluation literature.

**Within-cohort AUROC variance — solved.** DeLong's variance estimator and its fast
midrank computation (Sun & Xu) give the sampling variance of an AUROC within one cohort,
and the covariance of two AUROCs on the same samples. This is exactly the within-study
variance a random-effects decomposition needs, and it is available for free from any LOCO
run — but is not routinely computed in LOCO papers.

**Cross-study heterogeneity in omics — documented qualitatively.** That classifiers
degrade across studies, and that batch effects and population structure drive it, is well
documented. What is documented is the *existence* of the degradation, not a decomposition
of a reported spread into its heterogeneity and noise parts.

## 3.4 The gap

Each ingredient exists; the assembly does not. Specifically, for the grouped protocol that
omics now recommends, none of the following is available in the literature:

- **G1.** A statement of which estimand each commonly reported LOCO summary actually
  targets, with the consequences made explicit.
- **G2.** A decomposition of the observed cross-cohort spread into between-cohort
  heterogeneity and within-cohort sampling noise, on real omics cohorts, using the
  within-cohort variances that the protocol already makes available.
- **G3.** An empirical calibration assessment of candidate next-cohort intervals at the
  values of $K$ that actually occur (3–10), on real cohorts and in a simulator with known
  ground truth.
- **G4.** A power/design analysis in the *number of cohorts*: how many cohorts a
  cross-cohort method comparison needs to detect a given difference, and what the minimum
  detectable difference is at the $K$ a reader has.
- **G5.** A quantification of LOCO's train-size pessimism relative to the model that is
  actually deployed.

G1–G5 are the five research questions. The anchor sentence for the manuscript is: *the
inferential analysis that Bates et al. carried out for i.i.d. cross-validation has no
counterpart for the grouped cross-validation protocol, despite grouped cross-validation
being the protocol the field recommends.*

## 3.5 Why this gap has persisted

Three reasons, all of which are worth stating in the paper because each predicts that the
gap will not close by itself:

1. The fold estimates look like ordinary CV fold estimates, so the ordinary CV summary
   (mean ± SE) is applied reflexively.
2. The within-cohort variance needed for a decomposition is never computed, because a
   single AUROC per fold is all that is retained.
3. $K$ is small, so every honest interval is wide, and a wide interval is a weaker-looking
   result than a narrow one. The incentive runs against reporting it.

## 3.6 Sources consulted

The verification record for the journal is separate (`../journal_selection/`). For the
science, searches were run against PubMed/E-utilities, GitHub code search, and the open
web for each of: leave-one-dataset-out / leave-one-cohort-out / cross-study validation
inference; grouped cross-validation standard error; prediction interval cross-validation;
conformal prediction for unseen groups; random-effects pooling of classifier performance;
AUROC heterogeneity meta-analysis; cohort-level power for model comparison. Negative
search outcomes (i.e. the directions that *were* already occupied) are recorded in
`01_candidate_directions.md` and `04_novelty_defense.md` rather than being omitted.

**Limitation of this search, stated honestly.** Springer/BMC journal pages were
unreachable from this environment (301 → 303 redirect to an identity endpoint), and the
JCR itself is paywalled. Literature coverage therefore rests on PubMed metadata, arXiv,
publisher pages that did resolve, and code search. A systematic review was not performed
and is not claimed.
