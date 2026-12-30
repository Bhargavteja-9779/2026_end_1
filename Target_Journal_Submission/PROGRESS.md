# Review process — progress

Ten AI-assisted internal review rounds against the profile in `reviews/journal_profile.md`.
These are internal reviews, not peer review, and not reports from *Briefings in
Bioinformatics*.

| Round | Reviewer | Findings | Recommendation | Review | Response | Status |
|---|---|---|---|---|---|---|
| 1 | #1 Methodology and significance | 14 (6 major, 7 moderate, 1 minor) | major revision | `reviews/review_01.md` | `reviews/response_01.md` | **done** |
| 2 | #2 Novelty and prior work | — | — | — | — | pending |
| 3 | #3 Statistics, splits, leakage, baselines | — | — | — | — | pending |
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

## Open issues carried forward

1. **Length is now the largest desk-rejection risk.** Body 5666 → 8457 → compressed to
   7892 words. The journal's article types and word limits could not be read (see
   `reviews/journal_profile.md` §1); against the most restrictive plausible limit this is
   far over. No result was cut to hit an unverified limit — that is an author decision,
   and the editable margin is documented in `SUBMISSION_CHECKLIST.md`.
2. **`FILE_MANIFEST.md` is stale.** A direct walk gives 501 files / 90.1 MB against the
   stated 358 / 44.8 MB. No committed script regenerates it, and `check_package_docs.py`
   compares the audit to the manifest's own number rather than to disk — self-consistent
   and unverified, the same defect class as F1.10.
3. **AI-use disclosure still missing.** The journal follows the ISCB LLM policy and
   requires disclosure in the cover letter and in Methods or Acknowledgements. Reviewer #9
   will check this.
