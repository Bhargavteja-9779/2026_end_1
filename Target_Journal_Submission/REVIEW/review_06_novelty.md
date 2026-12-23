# Review round 6 — Reviewer #6, adversarial novelty / prior art

**Angle.** Is any of this new? I searched independently rather than taking the authors'
gap analysis on trust, and I expected to find the paper's central recommendation already
in print.

**I did find it.** This is the round that should have sunk the paper as submitted.

---

## R6.1 (CRITICAL) The central recommendation is a decade old in another field

**Finding.** The paper's framing — that the field reports a confidence interval for the
mean when it wants a statement about the next cohort, and should report a prediction
interval instead — is **established, explicit prior art** in the clinical-prediction-model
and individual-participant-data (IPD) meta-analysis literature:

- **Snell et al. 2016** (*J Clin Epidemiol* 69:40–50, `10.1016/j.jclinepi.2015.05.009`)
  report a prediction interval for the c-statistic alongside the confidence interval for
  its average, and define it as indicating "the performance expected in a new (external
  validation) study, similar to those included in the meta-analysis". That sentence is
  essentially the distinction the submitted Introduction presented as the confusion it was
  correcting.
- **Riley et al. 2016** (*BMJ* 353:i3140, `10.1136/bmj.i3140`) give the approximate
  construction on the logit scale.
- **Snell et al. 2017/18** (*Stat Methods Med Res* 27:3505–3522,
  `10.1177/0962280217705678`) examine which scale keeps the between-study distribution of
  the c-statistic approximately normal.
- **Steyerberg et al. 2019** (*Stat Med* 38:4290–4309, `10.1002/sim.8296`) combine
  leave-one-study-out ("internal–external") validation with two-stage random-effects
  meta-analysis reporting $\tau$, $I^2$ and prediction intervals, over 15
  traumatic-brain-injury studies.

**Severity.** Critical. A referee who works in prediction models would have read the
original Introduction as either ignorant of this literature or concealing it, and either
reading is fatal. No amount of good experimental work survives that impression.

**Fix applied — the Introduction now concedes this on the first page, prominently.** A new
paragraph states that the recommendation is not new, cites all four works, and says so in
terms that cannot be mistaken for grudging: *"The recommendation to prefer a prediction
interval is therefore not new, and any reader who knows that literature should see us say
so on the first page rather than in a rebuttal letter."* The Abstract, the Key Points and
the Discussion were all amended to match — the Discussion now disclaims credit for the
distinction explicitly, and notes that our own assembled procedure failed to improve on the
simple interval that literature already implies, which is an argument for adopting the
*established* recommendation rather than a new one.

**What survives, stated as narrowly as it can be defended.** The gap is not the
prescription but its transfer and its empirical basis. The omics meta-analyses this corpus
is drawn from [pasolli2016; duvallet2017; wirbel2019; thomas2019] report a mean with an SD
or a confidence interval, not a prediction interval and not a heterogeneity estimate. Two
communities analyse the same design and only one has the apparatus. Beyond that transfer,
the paper's defensible contributions are empirical: the **held-out-cohort coverage
evaluation**, the demonstration that the confidence interval's coverage **degrades as $K$
grows**, the **heterogeneity/noise decomposition** from stored per-fold scores, and the
**power analysis** for cross-cohort comparison. §1 lists these four as things "we are not
aware of prior work" doing — phrased as absences searched for, **not** as proofs of
absence.

---

## R6.2 (MAJOR) A prior-art claim resting on a paper the authors could not fully read

**Finding.** The assessment above turns partly on what Steyerberg et al. 2019 does *not*
contain — no power analysis, no CI-narrowing argument, no held-out coverage evaluation. I
could verify only the first third of that paper: Wiley returned HTTP 403, and the PMC copy
(PMC6772012) served only ~40,000 of ~114,000 characters before truncating mid-word in
§5.5, while the PDF endpoint returned a CAPTCHA interstitial. Sections 6–8 — results,
discussion and limitations, exactly where such content would sit — were **not read**.

Asserting an absence from a paper one has not finished reading is the same error the
submission objects to elsewhere.

**Fix applied.** Limitation (viii) now states precisely this: that the full text of
[steyerberg2019heterogeneity] was unreachable, that only the first third was read, that our
characterisation of its contents is therefore incomplete, and that we confine ourselves to
what we verified. It ends by inviting correction: "a referee who knows of prior work
answering any of them should expect us to cite it and narrow the claim accordingly." No
claim about that paper's contents is made in the body beyond what was read.

---

## R6.3 (MODERATE) A prior-art result the paper should adopt rather than rediscover

**Finding.** Snell et al. 2017/18 established that the logit scale keeps the between-study
distribution of the c-statistic closer to normal. The submission ran a logit-scale arm in
E7 without citing the work that motivates it, which reads as independent rediscovery.

**Fix applied.** The scale arm is now attributable to [snell2018scale] rather than
presented as the authors' idea. This is a citation, not a change of result: the arm already
existed and its finding (the variance estimator barely matters; the scale choice does)
is unchanged.

---

## R6.4 Verification of the reference list itself

Re-ran the citation verifier against Crossref and PubMed after adding the four works:
**35 of 37 verified, 0 problems.** The two unverifiable entries are JMLR papers, which
issue no DOI and are not indexed in PubMed; they are reported in their own category and
flagged for human confirmation rather than silently passed.

**A defect found in the verifier while doing this.** Crossref rate-limiting (HTTP 429) was
being recorded as "no record found by DOI, PMID or title" — i.e. a transient refusal
produced the same verdict as a fabricated reference. On successive runs the same reference
list reported 31, then 34, then 32 verified. Had that gone unnoticed, the obvious response
to an "unverified" entry is to delete the citation, so the bug's failure mode is **removing
a correct reference from a manuscript**. Fixed: rate limiting now raises a distinct
`RateLimited` condition and reports `NOT CHECKED` with an explicit note that it is not a
finding about the reference; retries extended to six attempts with capped exponential
backoff. Stable at 35/37 across runs afterwards.

---

## Verdict for this round

The paper's headline framing was wrong and is now corrected at the top of the Introduction
rather than defended. The novelty claim is narrowed from "the field conflates these" to
"one field has solved this, another has not adopted it, and nobody has measured how the
procedures behave at realistic cohort counts" — a smaller claim, and one the experiments
actually support. An overreaching absence-claim was reined in to what was verified, and a
verifier bug that could have deleted correct references was fixed.
