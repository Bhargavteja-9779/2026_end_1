# Round 12 — the second assay, and two defects it exposed

This round set out to close the last substantive risk: that every result came from gut
microbiome data. It closed it. It also uncovered two defects in the released artefact,
one of which had corrupted published numbers. Both are reported here because they were
real, not because they were found comfortably.

---

## R12.1 The corpus is no longer one assay (RISK 4 — now closed)

Six whole-blood microarray cohorts for active tuberculosis, from GEO: GSE37250
(Malawi, South Africa), GSE39939 (Kenya), GSE39940 (Malawi, South Africa) and GSE83456
(UK), all on Illumina HumanHT-12 V4.0, 47 231 probes shared by all six, $n$ = 157–300.
Dense continuous expression instead of sparse compositional counts; country and age group
instead of sequencing protocol as the reason cohorts differ.

**The label risk was the reason this was previously declined, so it was attacked directly.**
Labels are not parsed from prose: each series carries a curated disease-state field, and
the mapping from its values to case/control is an explicit allowlist in the code. An
unlisted value raises and the build fails, rather than the sample being dropped. The
resulting case counts reconcile **exactly** with the counts GEO holds for all four series
(537/195, 157/79, 334/111, 202/92).

GSE42834 was downloaded, inspected and **excluded before any model was fitted**: it mixes
sorted cell populations (CD4, CD8, CD14, CD15) with whole blood and carries a treatment
time course. That costs 356 samples and is stated in the manuscript.

Probe selection is the other leakage trap, and it is handled in the pipeline: the
variance ranking is fitted on training cohorts only (`VarianceTopK`), with a unit test
that the ranking sees training rows and not test rows.

**Result.** The task is harder and *more* heterogeneous than the microbiome tasks —
median $\hat\tau$ 0.0605 against 0.0306, $I^2$ 0.856, noise share 0.216. Over 138
held-out-cohort evaluations the ordering of the six procedures is unchanged, the
confidence interval again under-covers (0.783 at nominal 95%), and the random-effects
interval is again *exactly* identical with and without HKSJ. One honest caveat, stated in
the paper: the CI under-covers *less* badly here than on 16S (0.783 vs 0.611).

## R12.2 (SERIOUS) The published power analysis used one seed of five

Re-running everything revealed that E6 reads whatever prediction files E1 has left on
disk, and when it was last run only the seed-0 files existed. It did not fail or warn. It
analysed **168 model-family pairs instead of 312** and reported that as the analysis.

Corrected, the conclusion is **stronger**: the share of observed between-family
differences below the difference detectable at their own cohort count rises from 75% to
**86%**, and the median absolute difference falls from 0.048 to 0.031.

A stale, partial input that yields a plausible number is exactly the failure this paper
is about, and the code had it. E6 now counts the prediction files E1 should have written
and **aborts** if any is missing.

## R12.3 (SERIOUS) Four decimal places destroyed the published variances

`save_table` wrote every result file with `float_format="%.4f"`. That is ample for an
AUROC and destructive for a DeLong variance of order $10^{-3}$: **97% of the 720 LOCO
variances were left with two significant figures or fewer, and 40 were written as exactly
0.0000.** A reader recomputing $\hat\tau^2$ from the released per-fold file would have
divided by zero — in a paper arguing that people should recompute these quantities.

It also propagated: experiments that read another experiment's CSV consumed the rounded
values. Recomputed at full precision the measured $\tau_d$ moves from 0.0219 to
**0.0178**, and every power quantity derived from it moves with it. Those numbers were
wrong and are corrected.

`save_table` now writes `%.10g` — significant figures, not decimal places — and **every
experiment was re-run from scratch**.

## R12.4 A silent crash the re-run also caught

Threading the new variance-selection argument through `run_loco` missed the inner
hyperparameter-selection signature. Every nested experiment died with a `TypeError`;
the test suite passed, because every test used `nested=False`. E1 and E7 failed loudly in
the first full re-run, which is how it was found. A regression test now exercises
`nested=True` with the argument set.

## R12.5 An unstated Python floor

The pinned stack cannot install on Python 3.11 — numpy 2.5.3 publishes no wheel for it —
so `requirements.txt` had a floor nobody had written down. It now says **requires Python
>= 3.12**, and the analysis is verified on 3.12 as well as 3.13.

---

## What this round did not close

**RISK 2** (the distinction is not new) and **RISK 5** (small $K$ makes $\hat\tau$ noisy)
are unchanged. The first is prior art and the second is the paper's own argument.
**RISK 4 is closed but not dissolved**: two assays is not many, six cohorts give wide
cluster-bootstrap intervals, and both corpora are case–control. Limitation (iv) now says
that instead of saying the corpus is microbiome-only.

## Gates after this round

**106/106 claims** verified against fully recomputed results · **0** consistency problems ·
**56** tests, none skipped · **41/41** citations verified · **0** render problems over
30 pages · two Python interpreters, two library sets.
