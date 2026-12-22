# Selected Target Journal

All figures below were read from the publisher's own pages on **2026-12-22 (UTC)** unless stated
otherwise. Figures that could **not** be independently verified are marked explicitly; nothing in
this file is estimated, inferred, or filled in from memory.

---

## TARGET JOURNAL
**Briefings in Bioinformatics**

## PUBLISHER
Oxford University Press (OUP), on behalf of the journal. Established, non-predatory scholarly
publisher.

## JCR STATUS
Indexed in Clarivate's Science Citation Index Expanded / Journal Citation Reports. The OUP About
page prints Clarivate-sourced JCR metrics (Impact Factor, Eigenfactor, Article Influence Score,
Immediacy Index, Cited Half-Life), which is publisher-side evidence of current JCR coverage. A
third-party Web of Science journal database entry additionally lists the journal's "Status in WoS
core" as *Active*; no Clarivate delisting, suppression, or on-hold action was found for this title.

> Caveat recorded honestly: I did not log in to Clarivate JCR itself (it is paywalled/authenticated),
> so JCR coverage is evidenced by the publisher's printed Clarivate metrics plus third-party index
> listings, not by a direct JCR database read.

## JCR QUARTILE
**Q1 in both of its JCR categories.** Derived arithmetically from the rank/total lines printed on
the OUP About page (quartile = rank ÷ total; Q1 = top 25%):

| JCR category | Printed rank | Percentile | Quartile |
|---|---|---|---|
| Biochemical Research Methods | 4/85 | 4.7% | **Q1** |
| Mathematical & Computational Biology | 6/67 | 9.0% | **Q1** |

Both are comfortably inside Q1, not borderline.

## JOURNAL IMPACT FACTOR
**7.3** — printed as "2025 Impact Factor 7.3" on the OUP About page.
Also printed: 2025 5-Year Impact Factor 8.1; Immediacy Index 1.1; Eigenfactor 0.04728; Article
Influence Score 2.065; Cited Half-Life 3.9 years. (Scopus, for reference only: 2025 CiteScore 13.6,
SNIP 1.763.)

> Note: one third-party page cited a 2024 Impact Factor of 7.7 for the same journal. The 7.3 figure
> used here is the current (2025) figure as printed by the publisher.

## JCR SUBJECT CATEGORY
Biochemical Research Methods; Mathematical & Computational Biology.

## VERIFIED REVIEW/DECISION TIMELINE
Printed on the OUP About page:
- **2025 Median days from submission to first decision: 8 days**
- **2025 Median days from submission to final decision: 8 days**

The journal's own author guidelines state, in tension with the above: *"The average to before first
decision is around 20 days"* and *"We aim, if at all possible, to give a decision within two months
in all cases."* Both the medians and the stated average are recorded here without reconciliation,
because they are different statistics reported by the same publisher.

**Interpretation (deliberately conservative).** A median submission-to-final-decision equal to the
median submission-to-first-decision is the signature of a distribution dominated by manuscripts
decided at the first decision point — i.e. largely desk/first-round rejections. The journal states it
receives >2000 submissions a year and publishes <25% of them, which is consistent with that reading.
These medians are therefore **not** a measurement of how long an *accepted* paper takes.

## VERIFIED ACCEPTANCE TIMELINE
**Could not be independently verified.** OUP does not publish a submission-to-acceptance metric for
this journal, and I found no reliable publisher-side figure for it. Per the user's constraint
(≤72 days to final acceptance) the honest position is:

- Verified: median submission-to-**final decision** = 8 days (2025, publisher-reported); the
  guidelines' stated aim is a decision within two months (~60 days) in all cases.
- Not verified: median submission-to-**acceptance**. A realistic accepted-paper trajectory is
  first decision (8–20 days typical/median, up to the stated 2-month aim) + author revision time
  (controlled by the authors, not the journal) + re-review. Whether this lands under 72 days is
  **plausible but unverified**, and depends materially on how fast revisions are returned.
- No acceptance rate percentage is published; the guidelines state >2000 submissions/year with
  <25% published. No acceptance-rate figure has been invented here.

## APC
**Not verified.** The journal is fully open access (since January 2024), and the author guidelines
route the article processing charge through a SciPris calculator rather than printing it. The only
static dollar figure on the page is a **book review charge of 3625 USD**, which is not the research
article APC and must not be read as one. Licences offered include CC BY and CC BY-NC. A Low- and
Middle-Income Countries discount and Read-and-Publish institutional agreements are referenced.
**Authors must obtain the current APC from the journal's own charge calculator before submission.**

## SCOPE FIT
The About page describes an *"international, interdisciplinary journal serving researchers and
educators across the life sciences, as well as mathematicians, statisticians, computer scientists,
and clinicians applying their expertise to biological problems"*, publishing *"reviews, new methods,
case studies, and opinion articles focused on the use of databases and analytical tools in
contemporary genetics, molecular biology, and systems biology."*

This is an unusually precise fit for the present work, which is (a) authored from a
statistics/computer-science standpoint, (b) about the correct use of **analytical tools** and public
**databases**, and (c) delivered as a **new method** plus a **case study** across real public omics
cohorts. The journal explicitly names statisticians and computer scientists as part of its
readership, which a methodological paper on evaluation statistics needs.

## RESEARCH FIT
The manuscript contributes evaluation/inference methodology for multi-cohort machine learning on
omics data, with software and a multi-dataset empirical study. The journal publishes method and
benchmarking papers of this kind in genomics/metagenomics, and its stated scope covers
"clinical and translational bioinformatics" and "genomics", where cross-cohort transportability is
the live question.

## KEY AUTHOR GUIDELINES (verified from the journal's General Instructions page)
- Fully open access since January 2024; licences include CC BY and CC BY-NC.
- Peer review is **single-anonymized**; manuscripts typically go to **3 reviewers**.
- **ORCID iD required** for the submitting author at submission.
- **Data availability statement is mandatory**: *"The inclusion of a data availability statement is a
  requirement for papers published in the Journal."* Authors are *"required to select a repository
  that issues DOIs"*.
- Code/data sharing: *"Where ethically feasible, the Journal strongly encourages authors to make all
  data and software code on which the conclusions of the paper rely available to readers."*
- Submission site: ScholarOne at `mc.manuscriptcentral.com/bib`.
- Article-type word/page limits were **not retrievable** from the fetched guidelines page (the page
  truncated before the "Preparing your manuscript" limits). The manuscript has therefore been
  written to a conservative, review-friendly length and structure rather than to an assumed limit;
  **authors must confirm the current limit before submission**.

## KEY REJECTION RISKS (for this journal, this paper)
1. **"Method transfer, not new method."** The journal's reviewers will ask what is new relative to
   existing cross-validation inference and meta-analysis literature. Mitigation: the contribution is
   framed against a named, specific gap (inference for *grouped/leave-one-cohort-out* CV, which the
   i.i.d. CV inference literature does not cover) and is backed by both theory-consistent simulation
   and real data.
2. **Desk rejection on fit** if the paper reads as pure statistics with no bioinformatics payload.
   Mitigation: real public omics cohorts, concrete re-analysis consequences, and released software.
3. **Benchmark-only perception.** Mitigation: a usable method + package, not only a critique.
4. **Scale of empirical evidence.** BiB reviewers expect breadth. Mitigation: multiple diseases and
   multiple data modalities rather than a single task.
5. **Overclaiming.** Any statement of superiority must be tied to a reported test and effect size.
