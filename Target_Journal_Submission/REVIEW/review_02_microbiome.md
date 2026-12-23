# Review round 2 — Reviewer #2, microbiome / meta-analysis domain expert

**Angle.** The data themselves: how cohorts were harmonised, how labels were defined, which
studies were pooled, and whether any reported finding is an artefact of a processing choice
rather than a property of the protocol.

**Overall.** The statistical argument is not my area and I take it as read. My concern is
narrower and more dangerous for the paper: **if the between-cohort heterogeneity being
measured is manufactured by the authors' own harmonisation, the paper measures its own
pipeline.** That must be settled before anything else.

---

## R2.1 (MAJOR) The union feature space creates structural zeros that could be the whole effect

**Finding.** Cohorts within a task are aligned on the **union** of genera. I checked what
that costs: in each of the five 16S tasks, a median of **34% to 50% of the columns are
entirely zero in any given cohort** (range 0.11 to 0.77 across cohorts), and the "core" set
observed in every cohort is only 52–88 genera out of 244–352.

A structural zero is ambiguous. The genus may be truly absent from that population, or it
may be unobservable with that study's primer region, OTU-calling pipeline or depth. Under
the union, a model trained on cohorts where a genus is always zero meets a cohort where it
is informative, and vice versa. That is a mechanism which would generate apparent
between-cohort heterogeneity **out of nothing biological**. If it is the dominant
mechanism, the paper's central quantity is an artefact of its own harmonisation step.

**Severity.** Major if true — it would undercut §3.2 and therefore §3.3 and §4.

**Fix applied: a new sensitivity arm, not a paragraph of reassurance.** E7 now runs a
`feature_space` arm — union (default) versus the **core** set of genera observed in every
cohort of the task — across all six tasks and both probe families
(`_core_features` in `experiments/e7_robustness.py`).

**Result — the concern is not borne out, and the direction is the opposite of the worry:**

| | median $\hat\tau$ | median noise share | median $I^2$ |
|---|---|---|---|
| union (default) | 0.0141 | 0.949 | 0.107 |
| core only | **0.0340** | **0.748** | 0.323 |

Restricting to the core set *raises* the estimated heterogeneity and *lowers* the noise
share. The union representation is therefore not manufacturing heterogeneity; if anything
it understates it.

**What is reported.** §3.7 now carries this arm with the honest qualification that the
direction is not uniform per task–family (CRC/logistic 0.0141 → 0.000; Crohn's/logistic
0.000 → 0.035; 5 of 12 zero under both), and that we do **not** claim the core set is the
better representation. The claim made is exactly the one the arm tests.

---

## R2.2 (MODERATE) The HIV result needs an attribution, or it reads as a pipeline bug

**Finding.** Reporting that every model family transfers below chance on a task invites the
reading that something is broken. Without an explanation the result is a liability.

**Checked.** The behaviour is consistent across all seven non-trivial families, all three
held-out cohorts, and all seeds — only 4 of 69 fold evaluations exceed 0.5, with the lowest
at 0.222 — while the same code gives sensible transfer on five other tasks. That pattern is
not consistent with a coding error.

**Fix applied.** §3.10 now states the likely mechanism with its source: in these cohorts
sexual preference rather than HIV status is the dominant correlate of gut microbiome
composition (Noguera-Julian et al. 2016), so a classifier trained on cohorts with one
population composition can invert in a cohort with another. The numbers quoted were also
corrected — the earlier draft carried 0.349 and 0.306 from a single-seed run; the current
multi-seed values are 0.345 and 0.222.

**Deliberately not done.** We do not re-stratify the HIV cohorts by MSM status. The
metadata needed is not published uniformly across the three cohorts, and doing it badly
would be worse than citing the source that did it properly.

---

## R2.3 (MODERATE) Pooling a known-weak task alongside strong ones

**Finding.** The obesity task is well known to separate poorly from gut microbiome data.
Including it alongside CRC, where signal is strong, risks a referee reading the corpus as
cherry-picked in either direction.

**Assessment — no change, with reasons stated.** Including it is the correct choice *for
this paper*, because the paper is about the inference applied to LOCO output and needs the
heterogeneity regime to vary. The obesity task supplies one end of the range
($I^2 = 0.858$, noise share 0.340) and CRC/16S the other ($I^2 \approx 0$, noise share
1.000). A corpus of only strong-signal tasks would make the decomposition look more uniform
than it is. §2 states the selection criteria, which were fixed before any result was seen,
and §3.2 reports every task rather than a summary.

---

## R2.4 (MINOR) Genus-level collapsing at RDP bootstrap 0.5

**Finding.** A bootstrap confidence of 0.5 is permissive for genus assignment; 0.8 is the
more common choice.

**Assessment.** 0.5 is the threshold used by the source dataset's own processing
(Duvallet et al.), and changing it would mean re-deriving taxonomy from raw sequences,
which is outside this paper's scope and would make our cohorts no longer the published
ones. The value is recorded in §2 and in the code. The feature-space arm (R2.1) is the
relevant robustness check, since a permissive threshold's main risk is exactly the spurious
cross-cohort feature mismatch that arm tests. Recorded as a stated processing choice, not
as a hidden one.

---

## R2.5 (MINOR) Within-cohort batch structure is unassessed

**Finding.** Sequencing-run or plate identifiers would let the authors check whether
"between-cohort" variance is partly within-cohort batch variance.

**Assessment.** Correct, and not fixable from these data: run identifiers are not published
consistently across the source studies. Already recorded as limitation (vi) in §4. Left as
a stated limitation rather than papered over.

---

## Verdict for this round

One major concern tested with a new experiment and resolved in the paper's favour (R2.1),
one finding given a sourced mechanism and its numbers corrected (R2.2), three choices
examined and retained with reasons recorded (R2.3–R2.5). The feature-space arm is a real
addition to the paper, not a rebuttal letter.
