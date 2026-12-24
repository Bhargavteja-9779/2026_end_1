# Phase 2 — Skeptical-editor stress test of the selected direction

The selected direction (D13 ∪ D16 ∪ D17) was attacked as a hostile editor at
*Briefings in Bioinformatics* would attack it, **before** any experiment was designed.
Each objection is recorded with the response that was actually adopted, including the
cases where the objection forced a change to the project.

---

### Objection 1 — "This is a statistics paper, not a bioinformatics paper. Desk reject."
**Force of the objection: high.** BiB publishes methods and reviews for computational
biologists, not theorems.
**Response adopted (changed the project).** The paper is framed and evaluated as an
*evaluation-protocol* contribution for multi-cohort omics, not as a statistical theory
contribution. Concretely: (a) every quantitative claim is demonstrated on real public
omics cohorts, not only in simulation; (b) the deliverable includes a decision rule and a
reporting recommendation a practitioner can apply; (c) no new estimator is proposed where
an existing one suffices, and the one new interval procedure is assembled from published
components rather than derived from scratch. The theory content is confined to stating
precisely which estimand each existing procedure targets.

### Objection 2 — "Everyone already knows cohorts differ. Where is the news?"
**Force of the objection: high.** Batch effects and cross-study degradation are
thoroughly documented.
**Response adopted.** The paper does not claim to discover that cohorts differ. It claims
that the *inferential summary* attached to a leave-one-cohort-out evaluation does not
match the quantity readers believe it reports, and it quantifies the gap. The novelty
test applied was: *can a reader, from existing literature, state how much of a reported
cross-cohort SD is sampling noise, or state what fraction of the time a reported interval
contains the next cohort's performance?* The answer is no, and neither number is
obtainable without the decomposition and coverage experiments here.

### Objection 3 — "The anchor paper (Bates et al.) already did this."
**Force of the objection: decisive if true.**
**Response adopted.** Checked directly. Bates, Hastie & Tibshirani treat i.i.d.
cross-validation: what K-fold CV estimates (the average prediction error over training
sets of a given size, not the error of the fitted model), and how to build intervals with
correct coverage. Their analysis assumes exchangeable observations. The grouped protocol
breaks that assumption in the one way that matters: folds are *cohorts*, the fold-level
estimates have both a heterogeneity component and a within-cohort sampling component, and
the number of folds is small and fixed by nature (K = 3–10, not 10 by choice). None of
their results transfer, and they do not claim they do. This is stated in the manuscript as
the explicit anchor and the explicit delta.

### Objection 4 — "K = 3 is absurd. Why not get more cohorts?"
**Force of the objection: medium.**
**Response adopted (and turned into a result).** K is not a design choice; it is how many
cohorts exist for a disease. The datasets used here span K = 3 to K = 9, which is the real
range in published multi-cohort omics. The honest consequence — that at realistic K an
honest next-cohort interval is near-uninformative — is not hidden; it is reported as a
primary finding (RQ3) and converted into the power/design analysis (RQ4), which tells a
reader how many cohorts would be needed.

### Objection 5 — "If your own simulation shows naive intervals are fine, you have no paper."
**Force of the objection: high — and this actually happened.**
**Record.** The pilot simulation refuted the initial hypothesis. Naive LOCO t-intervals
were calibrated or conservative, not anticonservative (τ=0, shift=0 → CI coverage 0.95,
PI coverage 1.00; τ=0.5, shift=0.8 → CI 0.91, PI 0.99).
**Response adopted (changed the claim, not the evidence).** The undercoverage claim was
deleted. The paper does **not** claim naive prediction intervals undercover. What survives
and is supported: (a) the *confidence interval for the mean* is widely reported as if it
were a next-cohort statement, and it is not — its coverage of the next cohort's
performance is poor by construction; (b) honest next-cohort intervals are so wide at
realistic K as to be near-vacuous; (c) the percentile bootstrap over cohorts *is*
anticonservative, because it cannot extend beyond the observed range; (d) the
decomposition and the deployment bias stand independently of any coverage claim.

### Objection 6 — "Reporting that intervals are useless is a nihilistic non-result."
**Force of the objection: medium.**
**Response adopted.** The paper pairs each negative finding with something actionable: the
variance decomposition tells a reader what their own ±SD is made of; the power analysis
tells them how many cohorts a comparison needs; the deployment-delta estimate tells them
the direction and rough size of LOCO's pessimism. The recommendation is not "give up", it
is "report the decomposition and the prediction interval, and stop reporting the
confidence interval for the mean as if it were a deployment forecast".

### Objection 7 — "Single disease, single data modality — not generalizable."
**Force of the objection: medium-high.**
**Response adopted (changed the design).** Scope widened before any results were seen to
five 16S tasks (CRC, obesity, IBD, CDI, HIV) plus one shotgun-metagenomic task (CRC,
species-level, K=9), i.e. 30 cohorts across two sequencing technologies and five diseases,
with a second feature space (KEGG functional profiles) downloaded for a robustness check.

### Objection 8 — "Your conclusions will be an artifact of one classifier."
**Force of the objection: medium.**
**Response adopted.** Seven model families spanning the required baseline tiers are run on
every task, and the primary claims are required to hold across families or else be
reported as family-specific.

### Objection 9 — "Proposing a new interval invites 'why not conformal?'"
**Force of the objection: medium.**
**Response adopted.** Conformal/hierarchical-conformal work for unseen groups exists
(D3/D4) and is cited as related work; it is not re-derived. The procedure assembled here
is built from published meta-analysis components precisely so the contribution rests on
the *analysis* rather than on a claim of a new estimator. Where a component turned out to
be redundant (HKSJ under Paule–Mandel), it is reported as redundant.

### Objection 10 — "Nothing here is falsifiable; it will read as commentary."
**Force of the objection: high.**
**Response adopted.** Every research question is bound to a pre-specified experiment with
a pre-specified outcome measure, and the experiments were designed and committed before
results were examined (`07_experiment_design.md`). Two pre-registered expectations were
subsequently falsified by the data (the undercoverage hypothesis, and the expectation that
deployment bias would be negligible); both reversals are reported.

---

## Verdict carried forward

The direction survives, with four changes forced by this stress test: multi-disease and
multi-modality scope, the deletion of the undercoverage claim, the demotion of HKSJ to a
non-component, and the reframing from "statistical inference" to "evaluation protocol".
