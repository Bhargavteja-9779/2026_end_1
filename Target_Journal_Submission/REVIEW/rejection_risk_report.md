# Rejection-risk report

An honest estimate of how this manuscript fails, ordered by how likely each failure is.
Nothing here is a reason not to submit; several are reasons to check something first.

---

## RISK 1 — The journal may not accept original research of this kind. **HIGH. Unresolved. Check before submitting.**

The one open item that is not about the science.

Sources disagree. One summary of the OUP guidelines describes *Briefings in Bioinformatics*
as a review journal that does not publish pure original research. Wikipedia says it also
publishes primary research. The journal demonstrably runs a **"Problem Solving Protocol"**
article type that fits this paper. `academic.oup.com` returned **HTTP 403 to every automated
request, across four attempts and four URLs**, so this could not be settled here.

- **Probability of desk rejection on scope: unquantified, and plausibly substantial.**
- **Mitigation, and it is cheap:** a human opens the live author guidelines in a browser and
  confirms the article type before submission. Five minutes.
- **Ranked fallback:** *Bioinformatics* (OUP, IF 5.5, **verified** 23-day median to first
  decision), which unambiguously publishes original research and is comfortably within the
  72-day requirement. The work needs no change to go there.

Everything downstream of this — word limits, abstract format, Key Points, reference style,
figure limits — is **unverified for the same reason**. The manuscript uses sensible
conventions a human must confirm.

## RISK 2 — "The core distinction is not new." **HIGH likelihood, LOW severity — already conceded.**

A referee who knows the clinical-prediction-model literature will say the CI-vs-PI
distinction has been made since Snell (2016) and Riley (2016). **They are right**, and round 6
rewrote the paper around that. The introduction concedes it on the first page; the abstract
and Key Points say the machinery is pre-existing.

The contribution is narrowed to four empirical absences, each stated as *"we searched for
this and did not find it"* rather than as a claim of priority. A referee may still judge
that insufficiently novel. That is a legitimate editorial judgement, not a defect we can
engineer away, and the paper no longer overstates its case to avoid it.

## RISK 3 — "You recommend the simplest method; where is the contribution?" **MODERATE.**

We built a next-cohort prediction interval that conditions on the new cohort, and report it
**does not beat a plain *t* prediction interval** — 0.7 pp of coverage for 27% more width.
The recommendation is the simple procedure.

Some referees read a null result for the author's own method as a failed paper. We think it
is the most trustworthy thing here: it is the one result we had every incentive to bury.
The ablation (§3.5) explains *why* — component C, the new cohort's own sampling variance,
is the only one that matters — which turns the null into a finding rather than a dead end.

## RISK 4 — The corpus is gut microbiome only. **MODERATE.**

Thirty cohorts, five diseases, two sequencing technologies, but one body site and one
general kind of assay. A referee may ask whether the conclusions transfer to transcriptomics
or proteomics. They may not, and the manuscript says so. The argument for relevance is that
the *statistical* structure — few cohorts, strong batch heterogeneity, grouped CV — is
shared, not that the effect sizes are.

## RISK 5 — K is small, so the heterogeneity estimates are themselves noisy. **MODERATE, and it is the paper's own point.**

τ̂ estimated from three to nine cohorts is poorly determined; **14 of 42** combinations
estimate it at exactly zero. A referee may say the decomposition is too noisy to support
conclusions. The reply is that this *is* the finding — practitioners are computing standard
deviations and paired tests on the same three-to-nine numbers, and the paper quantifies how
little that supports. Reporting it with cluster-bootstrap intervals rather than point
estimates is what makes it honest.

## RISK 6 — The simulator may not resemble real data. **LOW–MODERATE.**

Addressed with misspecification arms (normal, *t*₃, mixture effects): the largest coverage
gap is **1.3 pp** and widths differ by ≤0.014. But we also report the limitation that these
test *feature-level* non-normality, and the central limit theorem flattens it by the time it
reaches an AUROC (induced kurtosis 3.12 / 3.34 / 3.65). So the robustness check is weaker
than it looks, and the manuscript says precisely that instead of claiming the arms settle it.

## RISK 7 — Statistical objections to specific choices. **LOW.**

DeLong variance, Paule–Mandel τ², HKSJ, cluster bootstrap, BH correction are all standard
and cited. The HKSJ null (exactly zero effect) is explained algebraically and pinned by a
unit test, so it reads as understood rather than as a bug. A referee may prefer REML to
Paule–Mandel; §3.7 shows the estimator choice barely moves anything.

## RISK 8 — Reproducibility challenge. **LOW.**

Public DOI-pinned data, MD5-verified downloads, 47 tests, a quick mode, 81/81 machine-verified
claims. The honest gaps — one machine, one library set, no container image — are listed in
the reproducibility audit rather than papered over.

---

## What would change the assessment

**Submitting without checking RISK 1 is the only real mistake available here.** Everything
else is a referee's judgement about significance, and the paper's framing is now honest
enough to survive the argument or lose it fairly. One browser visit to the author guidelines
removes the single largest source of wasted time.
