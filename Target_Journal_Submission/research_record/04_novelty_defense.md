# Phase 4 — Prior-art and novelty defense

This document states, for each nearest neighbour in the literature, what it does, how this
work differs, and — where the difference is thin — what was changed or dropped. Directions
abandoned outright because prior art was too close are listed first, because they are the
strongest evidence that this check was done in earnest rather than performed after the
fact.

## 4.1 Directions abandoned because prior art was too close

| Abandoned direction | Prior art that closed it |
|---|---|
| Conformal prediction for scRNA-seq cell-type annotation | Published in *Bioinformatics* (btaf521, 2025); `scConform` Bioconductor package with a hierarchy-aware variant |
| Conformal prediction for AMR phenotype prediction | ConformalAMR (MALDI-TOF); ALPAR in *Bioinformatics*; population-structure confounding already in *PLOS Biology* |
| Hierarchical conformal prediction for an unseen group | Dunn et al. 2023 (conformal prediction with hierarchical data); Lee et al. 2026; a 2026 group-hierarchical variant |
| Cross-cohort conformal reliability in omics | Active arXiv preprint (2607.17405) on sepsis omics |
| CRC microbiome trustworthiness benchmark | "CRC-TrustBench" already exists |
| Random-effects/HKSJ pooling of per-cohort AUROCs as *the* contribution | Already done; retained here only as a baseline procedure |

Six candidate projects were discarded on prior art. The direction that survived is the one
for which no occupying work was found.

## 4.2 Nearest neighbours to the surviving direction

### N1. Bates, Hastie & Tibshirani — "Cross-validation: what does it estimate and how well does it do it?" (JASA)
**What it does.** For i.i.d. data: identifies the estimand of K-fold CV as the average
error over training sets of a given size rather than the error of the fitted model; shows
the naive CV standard error is too small because folds are dependent; proposes nested CV
intervals with correct coverage.
**Difference.** Exchangeable observations, folds chosen by the analyst, K a design
parameter. Here folds are cohorts: not exchangeable, K fixed by nature at 3–10, and each
fold estimate carries both a heterogeneity and a within-cohort sampling component. Their
machinery does not extend and is not claimed by them to extend.
**Status: anchor, not competitor.** Cited as the thing this work is the grouped-protocol
counterpart of. The manuscript states the delta in one sentence rather than implying
independence.

### N2. Cross-study validation in genomics (Bernau/Waldron line) and LODO microbiome meta-analyses
**What they do.** Establish that within-study CV is optimistic relative to across-study
transfer; make LODO the recommended protocol; report per-cohort performance and its
spread.
**Difference.** They establish *that* the protocol should be used and *that* transfer
degrades. They do not analyse what the protocol's summary statistic estimates, do not
decompose the spread, and do not assess interval calibration. This work takes their
protocol as given and audits its inferential output.
**Risk of overlap: low.** The claim here is not "use LODO" — that is theirs and is cited
as such.

### N3. Random-effects meta-analysis methodology (DerSimonian–Laird; Paule–Mandel; HKSJ; Higgins–Thompson–Spiegelhalter prediction intervals)
**What it does.** Pools study-level effects with known within-study variances; estimates
$\tau^2$; corrects the small-$k$ standard error; builds prediction intervals for a new
study.
**Difference.** Developed for published effect estimates, not for cross-validation fold
outputs, and the within-study variance there is reported by the study. Here the
within-cohort variance has to be *manufactured* from the fold's own predictions via
DeLong, which is possible only because the fold retains per-sample scores. The
contribution is not the meta-analysis mathematics — it is the observation that a LOCO run
already contains everything a random-effects analysis needs, plus the empirical finding of
what that analysis says on real omics data.
**Honesty requirement met.** No part of DL/PM/REML/HKSJ/HTS is claimed as new. One
component that was initially included (HKSJ) was found to be algebraically redundant under
a Paule–Mandel $\tau^2$ and is reported as a *non*-component — see
`06_negative_and_null_results.md`.

### N4. DeLong (1988) / Sun & Xu (2014) AUROC variance
**Status.** Used as a tool, cited, not claimed. Implementation validated against
`sklearn` to ≤1.11e-16 and against a bootstrap (variance ratios 1.01–1.07).

### N5. Conformal / hierarchical-conformal prediction for unseen groups (N3/N4 of §4.1)
**Difference.** Those methods construct valid prediction sets for *individual predictions*
in a new group. The object here is a *performance metric* (an AUROC for a whole cohort),
which is not an individual prediction and for which exchangeability of the cohort-level
quantity is exactly what is in question. The two are complementary, and the manuscript
says so rather than competing with them.

### N6. Benchmark and reproducibility-audit papers in omics ML
**Difference.** Those evaluate methods; this evaluates the *evaluation*. The specific
result that a cross-cohort comparison at K=3–9 is underpowered to detect the effect sizes
such benchmarks report is a statement about benchmark papers, derived here rather than
asserted.

## 4.3 Novelty claims, stated at the level they can be defended

The manuscript will claim exactly these, and no more:

1. **Not claimed as new:** LOCO/LODO as a protocol; random-effects meta-analysis; DeLong
   variance; prediction intervals for a new study; conformal prediction; the existence of
   cross-cohort heterogeneity.
2. **Claimed as new (analysis):** the estimand audit of grouped CV summaries (G1); the
   heterogeneity-vs-noise decomposition of cross-cohort performance spread computed on
   real omics cohorts from the protocol's own by-products (G2); the empirical calibration
   of candidate next-cohort intervals at realistic K, in real data and a ground-truth
   simulator (G3); the cohort-count power and minimum-detectable-effect analysis (G4); the
   quantification of LOCO's train-size pessimism (G5).
3. **Claimed as new (assembly, weakly):** a next-cohort interval procedure for LOCO output
   assembled from published components. This is deliberately framed as an assembly, with
   its ablation reporting which components matter and which (HKSJ) do not.
4. **Explicitly not claimed:** state of the art of any kind; that naive prediction
   intervals undercover (the pilot refuted this and the claim was deleted); any novelty in
   the statistical estimators themselves.

## 4.4 Residual novelty risk

- **Medium.** A random-effects decomposition of cross-study classifier performance may
  exist in a venue not reachable from this environment (Springer/BMC pages did not
  resolve; JCR is paywalled). Mitigation: the contribution does not rest on the
  decomposition alone — G1, G3, G4 and G5 would each stand if G2 turned out to be
  anticipated — and the manuscript cites the meta-analysis lineage prominently enough that
  an overlooked application paper would be an addition to related work, not a refutation.
- **Low–medium.** Someone may have run a cohort-count power analysis inside an applied
  paper's supplement. Mitigation: the analysis here is tied to the measured $\tau$ values
  from the same study, which an isolated supplement would not supply.
- **Low.** The estimand audit (G1) being pre-empted. It is the kind of point a discussion
  section might make in passing; no paper was found that makes it as a claim with
  supporting measurement.

## 4.5 Revision after review 2 — two of these claims did not survive

Added after an internal review found two pieces of prior art that §4.2 did not contain and
that §4.4's own risk assessment half-anticipated ("low–medium: someone may have run a
cohort-count power analysis"). The record is kept rather than rewritten: the point of
§4.4 was to state what might be wrong, and this is what was.

### N7. van Leeuwen, Steyerberg, van Klaveren, Wessler, Kent & van Zwet — "Instability of the AUROC of Clinical Prediction Models" (*Statistics in Medicine* 44(5):e70011, 2025; arXiv:2406.08628)
**What it does.** 469 cardiovascular clinical prediction models with 1603 published
external validations. For each model it fixes *n* = 1…5 validations, builds a 95%
prediction interval for the **observed** AUC of validation *n*+1 — including that study's
own standard error — and measures how often the held-out observed AUC falls inside, for
five procedures (fixed-effect, RE/REML, RE with τ fixed at 0.055, two empirical-Bayes
variants). Concludes that frequentist methods under-cover below five studies and
recommends empirical Bayes.
**Difference.** The models are **not refitted**: the AUCs come from published papers and
there is no individual patient data, so only the meta-analysis moves between splits.
Estimand 3 and the deployment gap therefore do not arise, the per-sample DeLong
decomposition is not available to them, and the coverage of a **confidence interval** for
the mean is never measured. Our setting refits the model for every held-out cohort.
**Status: closest prior work, cited as such.** The absence claim "it is validation that is
missing" is **withdrawn**. Their τ-fixed procedure is now a comparator arm (§3.3) and
their conclusion is answered in §4: at these cohort counts two τ-free frequentist
intervals are better calibrated than the τ-estimating one, which is a reply to "use
empirical Bayes" rather than a disagreement with the diagnosis.

### N8. Boulesteix and colleagues — power and design of real-data comparison studies
**What it does.** [boulesteix2015framework] treats datasets as the sampling unit in method
comparison studies, with a section on power and a method for choosing how many datasets
are needed; [boulesteix2017evidence] argues for designing benchmark studies as clinical
trials are designed; [couronne2018benchmark] applies it over 243 datasets and tabulates
the number of datasets needed at a given between-dataset variance.
**Difference.** None in framework. What is left for §3.6 is the measured input — the
between-cohort SD of the *difference* between methods under this protocol
(τ_d = 0.0178) — and its consequence.
**Status: prior art.** Novelty claim G4 is **withdrawn**; §3.6 now cites all three and
claims only the measurement.

### What this changes in §4.3
Claim 2 is reduced to: the estimand audit (G1); the *distribution* of the
heterogeneity/noise mix across 42 task–family combinations computed from stored per-sample
scores (G2, unchanged); the empirical calibration of next-cohort intervals **in the
refit-per-fold setting**, including the degradation of the *confidence interval's*
coverage with K measured within one task (G3, narrowed and sharpened); and the
quantification of LOCO's train-size pessimism (G5). G4 is now a measurement, not an
absence.

### What this changes in §4.4
The residual-risk assessment was right about the kind of risk and wrong about its size.
Both misses came from searching only the omics literature's vocabulary; the searches in
`10_systematic_search.md` now carry the clinical and benchmarking literatures' terms and
two explicit prior-art checks, and limitation (viii) in the manuscript says plainly that
this failure mode has already occurred once.
