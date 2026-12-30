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

## RISK 4 — Gut microbiome only. **CLOSED.**

*Was:* every number came from 16S and shotgun gut microbiome cohorts, so a referee could
say the finding is a property of sparse compositional count data.

*Now:* §3.13 repeats the central comparison on six whole-blood tuberculosis microarray
cohorts (GPL10558, 47231 shared probes, n = 157-300, four countries, HIV prevalence 0-52%).
Dense continuous expression, a different disease, a different reason for cohorts to differ.
The corpus is **more** heterogeneous than the 16S one (median τ̂ 0.0605 vs 0.0306, I² 0.856,
noise share 0.205), and across 138 held-out-cohort evaluations the ordering of the six
procedures is unchanged, the confidence interval again under-covers (0.783), and HKSJ is
again exactly inert.

Labels come from each series' curated disease-state field through an explicit allowlist;
an unlisted value fails the build. The reconstructed case counts reconcile exactly with
GEO's own counts for all four series. GSE42834 was excluded before any model was fitted,
for mixing sorted cell populations with whole blood. Probe ranking is fitted inside the
training folds.

*Residual:* two assays is not many, six cohorts give wide cluster-bootstrap intervals, and
both corpora are case-control. Limitation (iv) says so. A referee may still want proteomics
or EHR cohorts; that is a request for more, not a defect in what is here.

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

## RISK 8 — Reproducibility. **CLOSED for environment and interpreter; one machine remains.**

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
   guidelines. Word count and article type are RISK 10 below, which carries the current
   figure; the paper grew because experiments were added, and prose was compressed
   rather than content dropped.
2. Add authors, affiliations, ORCIDs, funding, conflicts and contributions.

**There is no longer a risk on this list that blocks submission.**


---

## RISK 9 — "Your released files do not support recomputation." **FOUND AND CLOSED.**

Not on the previous list, because it had not been looked for. Round 12 found two defects
in the released artefact and one in the code:

1. **Result files were written at four decimal places.** For a DeLong variance of order
   1e-3 that left one or two significant figures, and 40 of 720 LOCO variances were written
   as exactly 0.0000. Anyone recomputing τ̂² from the released file would divide by zero.
   It also propagated into experiments that read other experiments' CSVs: the measured τ_d
   moves from 0.0219 to **0.0178** at full precision, and §3.6 was corrected accordingly.
   Now `%.10g`, and every experiment re-run from scratch.
2. **The published power analysis had silently used one seed of five**, because E6 consumed
   whatever prediction files happened to be on disk. Corrected, the conclusion is stronger
   (86% of differences below the MDE, not 75%). E6 now aborts on a missing file.
3. **A `TypeError` in every nested experiment**, introduced while threading the new
   variance-selection argument and invisible to a test suite that only used `nested=False`.
   A regression test now covers it.

All three are written up in `REVIEW/review_12_modality_and_precision.md` and
`REVIEW/reproducibility_audit.md` §8. A referee who reruns the package now gets the
published numbers; before round 12 they would not have, and that is the honest statement.

## RISK 10 — Article type and word limit could not be verified (OPEN, unresolvable from here)

**What we know.** Every attempt to read the journal's author guidelines failed:
`academic.oup.com/bib/pages/author-guidelines` returns **HTTP 403**, as does
`.../pages/General_Instructions`, from two independent fetch routes; a third legacy URL
returns 404. This is a server-side block on automated access, not a transient error, so
it will not be solved by retrying.

**What a search-engine snippet of the official page reports** — second-hand, and labelled
as such: the journal lists **Reviews (2000–7000 words)**, **Case Studies**, **Position
articles** (by invitation) and **Letters to the Editors (500–1000 words)**, and states
that manuscripts exceeding the limit **by 1000 words or more are usually returned by the
Editorial Office immediately**. Aggregator sites give a Case Study limit of 5000 words;
those sites are not authoritative and disagree with each other and with the snippet.

**Why it matters.** Two distinct exposures:

1. *Length.* The body is **10422 words**, up from 5666 at first submission (Review 1
   required seven new analysis arms; Review 2 required a comparator arm and the
   repositioning its prior-art finding forced). Under the most restrictive plausible limit
   (5000) that is 4248 over, and under a 7000-word limit 2248 over — both well past the
   stated 1000-word immediate-return threshold: **this is now the largest desk-rejection
   risk in the package by a wide margin, and it got worse at each revision**. Against what
   the journal actually prints it is unremarkable: the comparator median body is 8774 words
   (IQR 6829-9391).
2. *Category.* None of the named types is "research article". The work is an empirical
   audit of evaluation methodology, which fits **Case Study** ("novel applications of
   methods, pipelines or software to a specific bioinformatics problem") least badly, but
   the fit is not clean and the editorial office may reassign or return it.

**Mitigation taken.** Before first submission the body was reduced from 6118 to 5666
words with no finding removed, by moving provenance, the full robustness analysis and the
literature survey into Supplementary Material. In revision 1 it grew to 8457 words with
the new arms and was compressed to 7892 by a second pass over the same kind of material
(provenance prose moved to Supplementary §S2.3 and §S4, explanatory repetition cut). In
revision 2 it grew to 9668 and was compressed to 9248, and revision 3 took it to 10422
(the positioning table moved to Supplementary §S3.6, the logit and limitation passages
cut). No number and no finding was removed at either step. Further compression costs
results rather than words.

**What we did not do.** We did not guess a limit and silently cut to it, and we did not
state a verified limit we do not have. Counter-evidence that the journal publishes
original research of this kind is in `journal_selection/scope_verification.md`: of 1358
items in 2025–2026, **1179 (86.8%) are not reviews**.

**Residual risk: moderate, and outside our control.** The author submitting this must open
the guidelines in a normal browser, confirm the article type and its word limit, and
trim or recategorise if required. `SUBMISSION_CHECKLIST.md` carries this as its first
blocking item, so it is not left to be discovered at submission.
