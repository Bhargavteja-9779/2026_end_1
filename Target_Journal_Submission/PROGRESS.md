# Review process — progress

Ten AI-assisted internal review rounds against the profile in `reviews/journal_profile.md`.
These are internal reviews, not peer review, and not reports from *Briefings in
Bioinformatics*.

| Round | Reviewer | Findings | Recommendation | Review | Response | Status |
|---|---|---|---|---|---|---|
| 1 | #1 Methodology and significance | 14 (6 major, 7 moderate, 1 minor) | major revision | `reviews/review_01.md` | `reviews/response_01.md` | **done** |
| 2 | #2 Novelty and prior work | — | — | — | — | pending |
| 3 | #3 Statistics, splits, leakage, baselines | 13 (5 major, 5 moderate, 3 minor) | major revision | `reviews/review_03.md` | `reviews/response_03.md` | **done** |
| 4 | #4 Code correctness | — | — | — | — | pending |
| 5 | #5 Datasets, generalization, robustness | — | — | — | — | pending |
| 6 | #6 Computational cost and scalability | — | — | — | — | pending |
| 7 | #7 Writing, structure, figures, tables | — | — | — | — | pending |
| 8 | #8 Alternative explanations | — | — | — | — | pending |
| 9 | #9 Citations, guidelines, AI-use policy | — | — | — | — | pending |
| 10 | #10 Associate editor | — | — | — | — | pending |
| final | #3, #4, #10 re-review | — | — | — | — | pending |

Baseline before any round: `reviews/manuscript_versions/manuscript_r00_baseline.md`.

## Round 1 — outcome

13 of 14 findings accepted; F1.3's sub-request (b) disputed as not computable on real data
(θ_{K+1} is unobservable there, which is why the simulation arm exists).

**Two conclusions changed, both reported rather than softened.**

1. **§3.4 reversed, in the paper's favour.** The submitted version said six variants land
   closer to nominal than the simple t prediction interval. There are none: of 19
   procedures searched, zero beat it. The six were exactly the six deployment-shift
   variants, and the degenerate prevalence baseline had deflated them — it is covered 24/24
   with no shift and 0/24 with one, so the contamination ran in opposite directions across
   the two halves of the search. E12 and E3 now agree exactly (0.9692 / 0.6105) where they
   previously disagreed with no reconciliation.
2. **A §3.13 claim withdrawn.** The transcriptome corpus was called more heterogeneous on
   τ̂ 0.0605 vs 0.0306. That comparator was stale and a different quantity; like-for-like
   it is 0.0591, so the two corpora are close to equal. What replicates is the composition
   of the spread (I² 0.867 vs 0.570, noise share 0.216 vs 0.485).

**Results that went against the paper, kept:**

- The naive confidence interval under-covers μ too (0.883–0.918 at K=3–12 against nominal
  0.95), so it is not reliable for its own estimand. The §4 recipe's "or beside"
  permission is withdrawn.
- The logit-scale interval's width advantage does not replicate on the second corpus (5%
  narrower on microbiome, 11% wider on transcriptome). What does replicate is that it is
  never truncated at a bound.

**Structural fix.** The stale numbers had no registered claim at all — the audit's `CLAIMS`
list is an allowlist, so an unlisted number was unexamined, not verified. `audit_claims.py`
now fails `--strict` if any numbered Results subsection has no registered claim, which
immediately exposed §3.11 and §3.12 as entirely unaudited.

New experiment E15 (within-task cohort count) de-confounds the headline trend; it survives.

Gates after round 1: **198/198 claims** (was 111), **0** consistency problems, **41/41**
package numbers (was 31), **73 tests** (was 61).

## Round 2 — outcome

Review 2 was a prior-art review and it found prior art. Two novelty claims did not survive.

**Fatal finding, accepted.** van Leeuwen et al., "Instability of the AUROC of Clinical
Prediction Models" (*Stat Med* 44(5):e70011, 2025; arXiv:2406.08628) already builds
prediction intervals for the *observed* AUROC of the next validation study, already
measures their coverage leave-one-study-out as a function of the number of prior studies,
and already compares five procedures including one with tau fixed at 0.055. §1's claim
that the prescription "has never been validated" was false. It is withdrawn. What survives
and is now the lead absence is the degradation of the *confidence interval's* coverage with
cohort count; what is ours is the refit-per-held-out-cohort setting, the per-sample
decomposition, and the deployment estimand. Their tau-fixed procedure is now a ninth
comparator arm (E3/E4/E10/E11/E13/E15 re-run; every existing arm bit-identical), and the
paper answers their "use empirical Bayes" recommendation with a measurement rather than
ignoring it.

**Second withdrawal.** The cohort-count power analysis (§3.6) is an instance of a published
framework (Boulesteix 2015, Couronné 2018, Boulesteix 2017), now cited; §3.6 claims only
the measured input.

**The practice census changed against us.** Adding "internal-external cross-validation" to
the frame, which review 2 pointed out was missing, grew it from 234 to 248 papers and from
6 prediction-interval papers to 9 — and **two of the nine do apply a prediction interval to
cross-study model performance**, which the submitted version denied. The claim is now the
narrower, checkable one about grouped runs the paper performed itself.

Gates after round 2: **228/228 claims** (was 198), **0** consistency problems, **41/41**
package numbers, **74 tests** (was 73), **52/52 references verified** (was 41).

## Round 3 — outcome

All thirteen findings accepted; none disputed. **The leakage audit came back clean** — the
reviewer checked every path in the code rather than the prose and found none by which a
held-out cohort reaches a filter, a variance ranking, a hyperparameter or a threshold. The
HKSJ identity, the Paule–Mandel solver, the DeLong components and Tables 3, 11 and 14 were
all confirmed. None of that was touched.

**Two conclusions changed.**

1. **§3.6's verdict on the random-effects test was an artefact of one `max()` call.** With
   the equal within-cohort variances the simulator uses, the raw Knapp–Hartung standard
   error is *algebraically* the paired-$t$ standard error and the pooled mean is the
   unweighted mean, so the unfloored test is the paired $t$. The 0.000 type-I error at
   $K$=3 is produced entirely by `max(hksj, se_mu)` — the ad hoc floor — which binds on
   70.2% of null draws at $K$=3 and inflates the standard error hardest in exactly the
   draws where the test would reject. A third arm was run: it is identical to the paired
   $t$ at all 320 grid points. §3.6 now says the floor, not the model, destroys power.
2. **§3.9's headline correlation is not significant.** With the excluded baseline removed
   (576 → 552 rows), the correlation aggregated to its honest unit (24 cohorts) and BH
   applied across the 54 tests, nothing survives (adjusted $p$ = 0.559 for both arms).

**Results that moved against the paper, kept.**

- The power *design* story is weaker. Removing the 42 prevalence-baseline pairs from the
  medians that calibrate the simulation moved $\tau_d$ 0.0178 → 0.0151 and $s^2_d$
  0.00232 → 0.00200, so 80% power needs **44** cohorts for a 0.02 difference, not 53, and
  the MDE at $K$=3 is 0.155, not 0.170.
- The recommended interval's degeneracy is worse than reported and **not monotone in $K$**:
  truncation 27.2 / 2.6 / 23.2 / **30.9**% at $K$ = 3/4/5/8, highest at the largest cohort
  count. "Below about four cohorts" was wrong.
- The task-level cluster bootstrap is *narrower* than the cohort-level one, which is a
  resolution limit and not reassurance, and is reported as such.
- No genuine bootstrap predictive interval is evaluated anywhere in the paper; the arm
  released as `bootstrap_pi` is the empirical quantiles of the $K$ estimates, its inner
  resample being provably vacuous. Key Point 5's claim is narrowed and the gap declared.

**Results that moved in the paper's favour, also reported.** With the baseline pairs out,
93.9% of observed differences fall below the detectable difference (was 86%) and **0 of 270
comparisons survive BH** (was 27 of 312 — 19 of those 27 were baseline comparisons).

**Structural fix.** This was the third round in which a wrong number had no registered
claim behind it. `audit_claims.py` now gates **per number**, not per section: every decimal
in Results prose must match a registered claim or sit on a reasoned exemption list. 59 new
claims were registered and 31 exemptions recorded. Two limitations are documented in the
script: integers are not scanned, and the exemption list is itself an allowlist.

Gates after round 3: **297/297 claims** (was 228), **0** consistency problems, **41/41**
package numbers, **78 tests** (was 74), **52/52 references verified**.

## Open issues carried forward

1. **Length is now the largest desk-rejection risk, and round 3 made it worse.** Body
   5666 → 8457 → 7892 → 9668 → 9248 → **10422** words, which is now *outside* the
   comparator IQR for this journal (median 8774, IQR 6829-9391) where 9248 was inside it.
   Round 3's fixes added about 1480 words and three compression passes took 310 back out;
   the algebra and the correction record went to the supplement rather than the body. The journal's article types and word limits could not be read (see
   `reviews/journal_profile.md` §1); against the most restrictive plausible limit this is
   far over. No result was cut to hit an unverified limit — that is an author decision,
   and the editable margin is documented in `SUBMISSION_CHECKLIST.md`.
2. **`FILE_MANIFEST.md` is stale.** A direct walk gives 501 files / 90.1 MB against the
   stated 358 / 44.8 MB. No committed script regenerates it, and `check_package_docs.py`
   compares the audit to the manifest's own number rather than to disk — self-consistent
   and unverified, the same defect class as F1.10.
3. **The systematic search failed once and may fail again.** The round-2 finding was two
   searches away and the search in `research_record/10_systematic_search.md` did not reach
   it, because every query used the omics literature's vocabulary. The queries now carry
   the clinical-prediction and benchmarking literatures' terms too and limitation (viii)
   says plainly that this failure mode has already occurred.
4. **AI-use disclosure still missing.** The journal follows the ISCB LLM policy and
   requires disclosure in the cover letter and in Methods or Acknowledgements. Reviewer #9
   will check this.
