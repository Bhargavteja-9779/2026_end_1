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
