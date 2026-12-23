# Review round 9 — Associate Editor

**Angle.** Not whether the work is correct — Reviewers #1–#8 have been through that — but
whether it belongs in *this* journal, in this form, and whether I would send it out again.

---

## AE.1 (CRITICAL, UNRESOLVED) I cannot verify that this journal accepts this kind of paper

**Finding.** *Briefings in Bioinformatics* is, by name and reputation, a review journal.
Whether it accepts primary research is decisive for this submission, and the sources
conflict:

- A search summary of the OUP author guidelines states the journal "is a review journal and
  does not publish pure original research." If true, this submission is **out of scope** and
  will be desk-rejected.
- Wikipedia (third party, last edited 1 July 2026) says the journal "also publishes primary
  research papers on novel bioinformatic models and tools" — directly contradicting that.
- Empirically, the journal does run a **"Problem Solving Protocol"** article type; a 2026
  article carrying that label was located. That category — "protocols for solving a specific
  problem with different sets of programs" — is the plausible home for this paper.

**I could not settle it.** `academic.oup.com` has now returned **HTTP 403 to every
automated request across four attempts and four different guideline URLs**; the CIRAD
mirror returned 503 twice. The publisher's own instructions have never been read in this
project.

**Status: UNRESOLVED, and the single largest risk to this submission.** It is recorded as
such rather than papered over. **A human must open the live author guidelines and confirm
the article type before submitting.** If the journal is review-only, the work is unaffected
but the venue must change — Phase 0's comparison file holds the ranked alternatives, and
*Bioinformatics* (IF 5.5, verified 23-day median to first decision) is the obvious fallback
that publishes primary research without question.

---

## AE.2 (MAJOR) Length is over the reported limit for the likely article type

**Finding.** The reported limit for a Problem Solving Protocol is 2000–5000 words, with
manuscripts exceeding it by 1000 words or more "usually returned by the Editorial Office
immediately". The submitted body ran **5228 words**.

**Fix applied.** Tightened to **5095 words** by compressing four passages — the
misspecification discussion, the harmonisation arm, and two Discussion paragraphs — without
dropping a single result, caveat or limitation. I stopped there deliberately: cutting the
remaining 95 words would mean deleting content, and the manuscript is now far inside the
1000-word immediate-return margin.

**Caveat carried forward.** The 5000-word figure is itself third-party and **unverified**,
for the same 403 reason as AE.1. The same human check settles both.

---

## AE.3 (MAJOR) Does what survives Reviewer #6 still clear the bar?

**The concern.** Round 6 forced the novelty claim down substantially. The
confidence-versus-prediction-interval distinction is a decade old in clinical prediction
modelling. What remains is: a field-transfer argument, plus empirical evidence about how the
procedures behave at realistic cohort counts. Is that enough for a journal at IF 7.3?

**My assessment: yes, and the paper is stronger for the demotion.** The reasons:

1. The empirical content is not a tutorial. **The confidence interval's next-cohort coverage
   degrades as cohorts accumulate — 0.848 at $K$=3 to 0.488 at $K$=8** — is a concrete,
   counter-intuitive, previously unmeasured result with a direct practical consequence.
2. **75% of observed between-family differences fall below the minimum detectable difference
   at their own cohort count**, and 69 cohorts would be needed for a 0.02 AUROC difference.
   That is a quantitative indictment of a whole class of published comparisons.
3. The audit is self-applied. The authors' own assembled procedure is reported as a failure,
   one of its components is shown to be *algebraically inert*, and two pre-registered
   expectations are reported as refuted. Papers that do this are rare and should be
   encouraged.
4. The recommendation is four lines of arithmetic that any group can adopt today.

A paper whose headline is "the established fix is right, here is what it actually costs and
why your field has not adopted it" is a useful paper. It is not a landmark one, and the
cover letter should not pretend otherwise.

---

## AE.4 (MODERATE) The negative-result framing is a real acceptance risk

**Finding.** The abstract says the authors' own procedure was **not** better. Some referees
read that as "the authors have no contribution". The risk is presentational, not scientific.

**Assessment — keep the framing, fix the emphasis.** The honest result stays exactly as it
is; softening it would violate the project's own rules and is also bad strategy, since
Reviewer #6 would catch the inconsistency. What has been done instead is to make the
*positive* recommendation unmissable: the Abstract now leads with the simple $t$ interval
being well calibrated (96.9%) before noting the elaborate one is not better, the Key Points
state the practical change, and §4 gives the formula outright. The reader is told what to
*do*, not only what fails.

---

## AE.5 (MODERATE) Structure and reporting standards

Checked and satisfactory:
- Key Points section present (journal requirement for this venue, as far as can be
  determined).
- Abstract is structured (Motivation / Results / Conclusion / Availability) at 407 words —
  **also unverified against the journal's limit**, same 403 cause; flagged for the human
  check.
- 13 figures and 9 tables, all cited, now in ascending citation order with a submission
  manifest (fixed in round 8).
- Data and code availability statements name DOI-versioned public sources.
- Funding, conflict of interest, author contributions are marked for completion by the
  authors — they cannot be invented here.
- Ethics statement present and correct for secondary analysis of public de-identified data.

---

## AE.6 What I would say to the referees

The experiments are unusually thorough for a paper of this kind: 720 LOCO folds, 3456
real-data coverage evaluations over 24 held-out cohorts, 83 994 simulated intervals
including two misspecification arms, a $2^4$ component ablation, and a power analysis — with
every one of **73 quantitative claims recomputed from machine-written result files** by an
automated audit, and 35 of 37 references verified against Crossref and PubMed. The weak
points are the venue question (AE.1), the partially-read prior-art paper (round 6), and the
fact that the corpus is gut microbiome only.

---

## AE decision

**Major revision**, conditional on AE.1 being resolved by a human before submission. The
science is sound and the reporting is unusually disciplined; the open question is the venue,
not the work. If this journal is review-only, resubmit unchanged to a journal that publishes
primary research — nothing in the manuscript needs to change for that, only the template.
