# How multi-cohort omics papers actually report cross-cohort performance

The paper's premise — that the field summarises grouped cross-validation with statistics
that answer a different question — was asserted from reading rather than measured. This is
the measurement. It is produced by `code/scripts/practice_survey.py` and every number here
comes from that script's output files.

## Sampling frame

Europe PMC, open-access articles published 2019–2026 whose **Methods section** names a
grouped cross-validation protocol (`leave-one-dataset-out`, `leave-one-cohort-out`,
`leave-one-study-out`, `cross-study validation`), that mention an omics assay, and that
mention a predictive-modelling term.

Three deliberate choices, each with a cost:

- **Methods rather than anywhere.** Selects papers that *ran* the protocol over papers
  that cite someone who did.
- **A predictive-modelling term is required.** "Leave-one-study-out" is also standard
  meta-analysis jargon for a sensitivity analysis. Without this screen the frame filled
  with clinical meta-analyses; the first pilot drew a cattle artificial-insemination
  review. The screen is not perfect — see the concrete paper below.
- **Open access only.** A real restriction, and the only way to read what a paper says.

**Frame size: 234 papers.**

## Census — exact, no classification rules

| measure | papers | share |
|---|---|---|
| frame | 234 | 100% |
| mentions "prediction interval" anywhere | **6** | **2.6%** |
| mentions "confidence interval" anywhere | 67 | 28.6% |
| mentions "standard deviation" or "interquartile" | 120 | 51.3% |

This asks only whether a phrase occurs. It needs no judgement and can be re-run by anyone.

## The six, read in full

Six is small enough to be a census rather than a sample, so all six were read. **Not one
applies a prediction interval to cross-cohort model performance.**

| paper | what the prediction interval is for |
|---|---|
| PMC13585864 | gene-level effect size — a differential-expression effect, with $I^2$, $k$ and a leave-one-cohort-out range |
| PMC13693928 | hazard ratio — a random-effects HR whose PI crosses the null |
| PMC13820371 | hazard ratio — DerSimonian–Laird pooling with Hartung–Knapp CIs and 95% PIs for per-SD HRs |
| PMC13808996 | gene-level effect size — descriptive PI for pooled Hedges' $g$ |
| PMC13301972 | **off-target** — conformal PIs around individual regression predictions, in a concrete compressive-strength study that passed the omics keyword filter |
| PMC13604127 | the phrase matched the indexed record but was not locatable in the retrieved body |

**This is the finding, and it is sharper than the count.** The machinery is already
present in this literature — random-effects pooling, $\tau^2$, $I^2$, Cochran's $Q$,
Hartung–Knapp, prediction intervals — and three of these papers use it competently. They
point it at *gene-level effects and hazard ratios*. None points it at the performance
estimates the leave-one-cohort-out run produced, which are reported alongside as bare
numbers. The tools are in the room; they are not aimed at the benchmark.

## Sampled classification — reported, and not relied on

A fixed-seed random sample of 60 papers from the frame was classified by rule over
extracted sentences: 58.3% point estimate only, 21.7% a confidence interval, 10.0% an SD,
IQR or range, 10% unresolved. **Zero** a prediction interval.

**We do not rely on that breakdown, and the manuscript does not quote it.** Reading the
extracted sentences shows the rule has substantial false positives: a window wide enough
to catch "LODO AUC 0.793, 95% CI 0.702–0.940" also catches "five-fold out-of-fold
predictions, ROC-AUC confidence intervals from 1000 bootstrap resamples", which is
*within-dataset* cross-validation and a different thing. Roughly half the confidence-
interval and SD hits inspected were of that kind.

Tightening the rule to require the metric and the protocol in one sentence was the first
attempt and failed in the other direction, leaving 43% of a pilot sample unresolved,
because papers name the protocol in one sentence and give the number in the next.

The sentences are released in `results/e14_practice_sentences.csv` so the classification
can be checked rather than taken on trust. The census above does not depend on any of it.

## What this does and does not establish

**Does:** in a reproducible frame of 234 multi-cohort omics machine-learning papers, the
prediction interval is essentially absent (2.6%), and in every case where it appears it is
applied to something other than cross-cohort model performance. The gap this paper
addresses is real in the literature, not only in principle.

**Does not:** it is a keyword frame over open-access literature, not an expert read of all
234. Papers that report a prediction interval only in a figure, a supplementary table, or
without the phrase would be missed. The direction of that error inflates our case, and we
say so rather than leave it for a referee.

---

## Re-run at revision (30 December 2026) — the frame was too narrow and the headline was too strong

Review 2 pointed out that the frame's list of protocol aliases omitted
**internal-external cross-validation**, the clinical-prediction literature's own name for
this design, and that §1's "every one applies it to a gene-level effect size or a hazard
ratio" contradicted the table above, in which one paper is off-target and one not
locatable. Both are correct. The term was added to the frame (`PROTOCOL` in
`code/scripts/practice_survey.py`) and the census re-run.

| measure | 24 Dec 2026 frame | 30 Dec 2026 frame, IECV included |
|---|---|---|
| frame | 234 | **248** |
| of which with a PMCID | 220 | **233** |
| mentions "prediction interval" | 6 | **9** |
| mentions "confidence interval" | 67 | **74** |
| mentions "standard deviation" or "interquartile" | 120 | **129** |

Six days of index growth account for part of the increase (the unchanged query returned
240 on 30 December); adding IECV accounts for 8 papers and 2 of the prediction-interval
papers. The two frame-size numbers that previously appeared in different files with no
explanation — 234 and 220 — are Europe PMC's hit count and the subset with a PMCID, and
both are now written to `results/e14_practice_census.csv` with labels.

**The headline claim changed, against us.** Of the nine, two *do* apply a prediction
interval to cross-study model performance:

- **PMC13898538** — a diagnostic-accuracy review of oral and gastric microbial
  classifiers: four validated AUCs pooled on the logit scale, 0.899 (95% CI 0.831–0.942),
  $\tau^2$ 0.27, $I^2$ 73%, 95% PI 0.40–0.99. It pools AUCs published by other groups; its
  "leave-one-study-out" is the meta-analysis sensitivity analysis.
- **PMC10478354** — an IPD meta-analysis of ten acute-rhinosinusitis trials using
  internal-external cross-validation: "The pooled IECV c-statistic estimate (0.58) did
  indicate some discriminative ability with a prediction interval (PI) of 0.56–0.62",
  plus PIs for the calibration intercept and slope. This is the prescription applied to
  cross-study model performance — by the clinical literature, in a paper that reached an
  omics frame on a stray keyword.

Neither is a multi-cohort omics ML benchmark, so the claim the manuscript now makes is the
narrower, checkable one: **no paper in the frame applies a prediction interval to the
cross-cohort performance of a grouped run it performed itself**, while the clinical
literature, under the name IECV, already does. The adjudication carries two flags
(`on_cross_cohort_performance`, `omics_benchmark_paper`) so the claim is recomputed by
`audit_claims.py` rather than asserted.

**One paper could not be adjudicated.** PPR1281300, a medRxiv preprint on bacteraemia
prediction, is counted as unadjudicated: Europe PMC's full-text service returned HTTP 500
for every identifier on 30 December 2026. The same outage is why the 60-paper sampled
classification (§S3.4) was **not** re-drawn — re-running it would have replaced a measured
classification with 60 rows of "full text not retrievable" — and the script now has a
`--census-only` mode so the two halves can be re-run independently.
