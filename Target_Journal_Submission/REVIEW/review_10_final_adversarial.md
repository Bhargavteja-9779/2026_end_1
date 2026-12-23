# Review round 10 — final adversarial pass

**Angle.** Nine rounds have fixed what they were looking for. This round looks for what
*none* of them was looking for: internal inconsistency, numbers that disagree between
sections, orphaned objects, residual overclaims, and the quiet drift that accumulates when
a manuscript is edited nine times.

**Method.** Mechanical where possible. Reading a manuscript for consistency does not work;
a reviewer gets tired and a number two sections apart is never compared. So this round
built a checker.

---

## R10.1 (MAJOR) Five references were defined but never cited

**Finding.** `cawley2010overfitting`, `dietterich1998`, `gibbons2018batch`, `nadeau2003`
and `varoquaux2018` were in `references.json` but appeared nowhere in the manuscript text.
Uncited references are padding, and referees read them as padding.

**Fix applied — cited where each genuinely belongs, not appended to a list.** Dietterich
and Nadeau & Bengio now sit in §1 as the lineage of "what does cross-validated error mean
and how do you test with it", and Varoquaux as the small-sample error-bar result that
prefigures §3.6's underpowering conclusion. Cawley & Talbot justifies the nested selection
loop in §2, exactly where selection bias is the risk. Gibbons et al. supports limitation
(vii), that some of what we attribute to between-cohort heterogeneity may be within-cohort
batch effect. Each load-bearing; none decorative.

---

## R10.2 (MODERATE) A consistency checker that was itself wrong

**Finding.** The first version of the citation check reported `milanese2019motus2` as
uncited when it plainly is cited in §2. The key-matching pattern required citation keys to
end in letters, and that key ends in a digit.

**Why this matters more than it looks.** A false "uncited" verdict invites deleting a
reference that is actually used — the same failure mode as the citation-verifier bug found
in round 6, arrived at independently. Two separate tools in this project defaulted to a
verdict that destroys correct work.

**Fix applied.** The pattern now allows alphanumeric tails, with a comment recording the
failure. The ad-hoc checks were promoted into `scripts/check_consistency.py`, a committed
tool that writes `manuscript/consistency_audit.md`, so this is re-runnable rather than a
one-off I happened to do today. It also caught a second bug in my own first pass: a `Table
(\d+)` pattern that missed "Tables 6–7" and wrongly reported two tables as orphaned.

---

## R10.3 Checks run, with no defect found

**Structure (all mechanical, all now in `check_consistency.py`):**
- Citation keys used ⊆ defined: **clean**; defined ⊆ used: **clean after R10.1**.
- Figures cited vs generated: 13 of 13 both ways, **no orphans**.
- Tables cited vs generated: 9 of 9 both ways, **no orphans**.
- Figure callout order: strictly ascending 1…13.

**Arithmetic stated in the text, recomputed:**
- "720 LOCO folds", "6 tasks", "8 model families", "30 cohorts", "552 evaluations per
  procedure": all exact.
- "five diseases and two sequencing technologies": CRC, obesity, Crohn's, *C. difficile*,
  HIV across 16S and shotgun — correct.

**Numbers not previously covered by the audit, spot-checked against the result files:**
- The whole of §3.2's per-task table (τ̂, $I^2$, noise share, CI and PI widths for all six
  tasks) — every value exact.
- §3.9's Bray–Curtis correlations (ncpi −0.3091, naive_pi −0.2657) — exact.
- These are now **pinned as audit claims** rather than left spot-checked, taking the
  claim-evidence audit from 73 to **81 claims, all verified**.

**Residual overclaim scan.** Searched for `always`, `never`, `all`, `every`, `proves`,
`demonstrates that`, `first to`, `novel`, `state-of-the-art`, `significantly better`,
`clearly`. Nine matches, all literally true and verified statements of scope ("all six
tasks", "every cohort", "all 552 intervals"). **No instance of "novel", "first to" or
"state-of-the-art" survives anywhere in the manuscript** — which is the right outcome after
round 6.

---

## R10.4 The honest ledger of what remains wrong or unverified

Not defects to fix, but things a reader is entitled to know, and all of them are already
stated in the manuscript:

1. **The journal's author guidelines have never been read.** `academic.oup.com` returned
   HTTP 403 to every automated request across four attempts. Article type, word limit,
   abstract limit, reference style and figure limits are all **unverified**. (AE.1 — the
   top risk, needs a human.)
2. **Steyerberg et al. 2019 was read only in part** (~first third). Claims about what it
   does *not* contain are correspondingly hedged in limitation (viii).
3. **Two JMLR references cannot be machine-verified** — no DOI, not in PubMed — and are
   flagged for human confirmation rather than silently passed.
4. **The misspecification arms test feature-level, not AUROC-level, non-normality** (§3.3,
   limitation (x)).
5. **The real-data coverage design needs $K \ge 4$**, so the two three-cohort tasks — where
   the problem is worst — contribute to the decomposition but not to the coverage analysis.
6. **No systematic literature review was performed.** The four novelty absences in §1 are
   "searched for and not found", not proofs of absence.
7. **The corpus is gut microbiome only.**

---

## Verdict

One real defect (five uncited references) and one bug in my own checking tool. Nothing else
survived. Every quantitative claim in the manuscript — 81 of them — is recomputed from
machine-written result files, the 13 figures and 9 tables are all cited in ascending order,
and the seven open items above are disclosed in the paper rather than hidden.

The manuscript is internally consistent. The remaining risk is external: the venue
question, which no amount of reviewing here can settle.
