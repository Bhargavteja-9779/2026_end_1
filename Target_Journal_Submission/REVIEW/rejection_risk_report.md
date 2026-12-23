# Rejection-risk report (revised)

Eight risks were identified. **Five are now closed by evidence or new experiments, two are
reduced, one is irreducible.** Each entry says what was done and what remains.

---

## RISK 1 — Journal scope. **CLOSED.**

*Was:* the top risk, unresolved — one source described *Briefings in Bioinformatics* as a
review journal that does not publish original research, and `academic.oup.com` returned
HTTP 403 to every automated request, so it could not be settled.

*Resolved by asking a different question of a different source.* The guidelines are still
unreadable, but the journal's actual output is indexed in PubMed:

- **1179 of 1358** BiB articles published in 2025–2026 are **not** tagged as reviews (86.8%).
- Direct genre precedent: *"Label quality and benchmark design undermine TCR-pMHC model
  assessment for novel epitopes"* (Brief Bioinform 2026, doi 10.1093/bib/bbag698) — a
  critical methodological audit of evaluation practice with a negative finding, which is
  exactly this paper's genre. Also *"Accuracy does not certify mechanism"* and *SurvBoard*,
  a benchmarking paper.
- The "Problem Solving Protocol" article type is confirmed present.

The journal publishes original methodological research of this kind. **The venue stands.**
Word limits, abstract format and reference style remain unverified for the same 403 reason
and still need a human eye, but they are formatting, not acceptance.

## RISK 2 — "The core distinction is not new." **REDUCED, and it cannot be eliminated.**

The distinction *is* prior art and the paper concedes it on page one. Round 6 established
that; this round made the concession **more** generous and the contribution sharper, having
finally obtained the full text of the closest prior work.

That full text matters. The earlier audit recorded Steyerberg et al. 2019 as readable only
in part — and worse, the PMC identifier in use pointed at an unrelated paper on myeloma
staging. Resolving the DOI properly gave the complete article (PMC6772012, 194 kB). It does
more than previously credited: leave-one-study-out validation, a pooled *c*-statistic with
both a confidence interval **and** a prediction interval, the observation that the two
coincide without heterogeneity. The manuscript now says so explicitly.

What it does not do: **the word "coverage" does not appear in it.** It prescribes the
interval; it never measures whether the interval contains the next study's realised
performance. Prescription is not validation. That is the gap, now stated precisely instead
of hedged.

**Residual risk:** a referee may still judge the empirical contribution insufficiently
novel. That is a legitimate editorial judgement and no amount of work removes it.

## RISK 3 — "You recommend the simplest method; where is the contribution?" **CLOSED.**

*Was:* the assembled procedure failed to beat a plain *t* prediction interval, which reads
as a failed paper. A marginal ablation could not answer whether some *other* combination
would do better.

*Now searched exhaustively.* All 16 on/off combinations of the four components were
evaluated on the same nested cohort hold-out design — 10 368 evaluations over 24 held-out
cohorts, 18 procedures — under a rule fixed before the run (closer to nominal **and** not
wider).

**No combination beats it.** Six land closer to nominal (best 0.939 against 0.971) but
every one is wider, the best by 43%. The result is no longer "our method failed" but "the
simple interval is not improved upon within this family, and here is the exhaustive
evidence". The HKSJ switch is inert in all **8** pairs that differ only in it, confirming
the algebraic identity across the whole space rather than at a single point.

## RISK 4 — Gut microbiome only. **REDUCED, honestly and incompletely.**

Not closed. Adding a transcriptomic corpus would mean harmonising GEO series and parsing
phenotype labels from free-text metadata — a real risk of silently wrong labels, which
would be a worse failure than the limitation it fixes. We did not do it.

What the manuscript now says instead is true and was previously left implicit: the
simulation evidence contains **no microbiome structure at all**, so the interval behaviour
is demonstrably not an artefact of the assay. The corpus limitation is stated plainly as
limitation (iv). **A referee may still press this, and would be entitled to.**

## RISK 5 — Small *K* makes τ̂ noisy. **UNCHANGED — it is the paper's own argument.**

τ̂ from three to nine cohorts is poorly determined and 14 of 42 combinations estimate it at
zero. This is the finding, not a flaw: practitioners compute standard deviations and paired
tests on those same three-to-nine numbers. Reported throughout with cluster-bootstrap
intervals rather than bare point estimates, and limitation (xi) warns against reading
τ̂ = 0 as "homogeneous".

## RISK 6 — The simulator may not resemble real data. **CLOSED.**

*Was:* the misspecification arms varied *feature* coefficients, and the central limit
theorem flattened that by the time it reached an AUROC — induced kurtosis moved only
3.12 → 3.65. The manuscript admitted the right experiment "would need a generator injecting
heterogeneity directly into the per-cohort AUROC. We have not built one."

*Built it.* A binormal construction solves for the class separation attaining a requested
per-cohort AUROC, d_g = √2·Φ⁻¹(θ_g), so the between-cohort AUROC distribution is set
directly at matched mean and spread. Realised kurtosis now spans **2.54 to 5.32**.

Over 36 000 further interval evaluations, **the recommended simple *t* interval is almost
unaffected — coverage moves by 0.004** across those shapes, against 0.030 for the
random-effects PI and **0.049 for the naive confidence interval the field actually
reports**. The procedure we recommend is also the least sensitive to the assumption we were
worried about. One residual caveat, now limitation (x): AUROC is bounded, so the
heavy-tailed arm loses a little spread to clipping (realised SD 0.067 vs 0.075, 1.4%
clipped), making that arm mildly easier to cover.

## RISK 7 — Statistical objections to specific choices. **UNCHANGED, low.**

DeLong, Paule–Mandel, HKSJ, cluster bootstrap and BH are standard and cited. The HKSJ null
is explained algebraically, pinned by a unit test, and now confirmed across all 16
component combinations. §3.7 shows the τ² estimator choice barely moves anything.

## RISK 8 — Reproducibility. **CLOSED for environment; one machine remains.**

*Was:* one machine, one library set, no container image.

*Now tested on a second environment* — numpy 2.3.5 (vs 2.5.3), scipy 1.16.3 (vs 1.18.1),
pandas 2.3.3 (vs 3.0.5):

- E2 decomposition, 432 rows, every numeric column: **bit-identical, MD5 of the CSV equal**.
- E1 LOCO model fitting, 24 folds: **max absolute difference 0.000e+00**.

**One real finding:** the code fails outright on scikit-learn 1.7.2
(`LogisticRegression` has no `alpha` before 1.10). `requirements.txt` already pins 1.10.0
and documents why; the pin is now *tested* rather than merely asserted, and the failure mode
is a legible crash rather than silently different numbers.

Still open: one machine, one OS, one CPU architecture, no container image.

---

## Also closed since the last revision

- **Two references were "not machine-verifiable"** (JMLR issues no DOI, is not in PubMed).
  Both are now verified against **the journal's own table of contents at jmlr.org**, and
  the verifier gained that as a third source, so it is reproducible rather than a one-off.
  Author lists for all 37 references are now real: "Cochran et al." for a single-authored
  1954 paper is gone.
- **"No systematic literature review"** is no longer a bare admission. The four claimed
  absences now carry exact PubMed and OpenAlex queries, the counts returned, the titles
  retrieved, and a written reading of each. **No retrieved record refutes any of the four.**
  Recall is still unknown and one search returned only five records — recorded as such.

## What is left for a human

1. Confirm word limit, abstract format, Key Points and reference style against the live
   guidelines. The body is **5373 words** against a *reported* 2000–5000 limit that could
   not be verified; the paper grew because two experiments were added, and prose was
   compressed rather than content dropped.
2. Add authors, affiliations, ORCIDs, funding, conflicts and contributions.

**There is no longer a risk on this list that blocks submission.**
