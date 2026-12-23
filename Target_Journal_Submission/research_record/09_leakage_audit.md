# Phase 8 — Data-leakage audit

Every path by which information could flow from a held-out cohort into the model evaluated
on it, with the check that closes it and the test that enforces the check. Checks marked
**enforced by test** are verified automatically by `code/tests/test_reproducibility.py`; a
regression breaks the test suite rather than going unnoticed.

---

## L1. The held-out cohort's samples appearing in training

**Risk.** The most basic failure: the evaluated cohort contributes rows to the training
matrix.

**Check.** The LOCO engine builds the training matrix by concatenating every cohort except
the held-out one, and records `n`, `n_train_samples` and `n_train_cohorts` per fold.

**Enforced by test.** `test_held_out_cohort_is_absent_from_training` asserts for every
fold that `r.n` equals the held-out cohort's own size, that `r.n_train_samples` equals the
task total minus that size, and that `r.n_train_cohorts == K − 1`. Any row of the held-out
cohort reaching training breaks these identities arithmetically.

## L2. The same subject appearing in two cohorts

**Risk.** Cohort-level splitting is only meaningful if cohorts are disjoint at the subject
level; a sample shared between two source studies would be in training and test at once.

**Check.** Sample identifiers are compared across all cohorts of a task.

**Enforced by test.** `test_no_sample_appears_in_two_cohorts` asserts, for `crc_16s`,
`ob_16s` and `wirbel_crc_species`, that no raw sample id recurs across cohorts and that no
id is duplicated within a cohort.

**Residual risk, stated.** Identity is checked at the level of the identifiers the sources
publish. If two source studies independently sequenced the same individual under different
identifiers, no check here would detect it. No evidence of such overlap was found, and
none is claimed to have been ruled out.

## L3. Preprocessing fitted on all data

**Risk.** The classic leak: a filter, transform or scaler fitted on the pooled matrix
before splitting, so test-set statistics inform the training representation.

**Check.** Every stateful step lives inside a scikit-learn `Pipeline` that is cloned and
fitted per fold: `filter → transform → scale → clf`. Nothing is fitted outside it. In
particular the **prevalence filter is fitted on training samples only**, so which features
survive is a function of the training cohorts alone.

**Enforced by two tests.**
- `test_pipeline_contains_all_fitted_steps` asserts the pipeline's steps are exactly
  `["filter", "transform", "scale", "clf"]`, so no fitted step can be moved outside.
- `test_preprocessing_is_fitted_on_training_data_only` fits `PrevalenceFilter` on a
  training block, records `support_`, then transforms a deliberately very different test
  block and asserts `support_` is unchanged — i.e. `transform` does not refit.

**Note on row-wise transforms.** `log`, CLR and within-sample rank act per sample, so a
row's output cannot depend on any other row. This is not assumed; it is verified by
`test_row_wise_transforms_cannot_leak`, which checks that transforming a row inside the
full matrix gives the same values as transforming that row alone.

## L4. Hyperparameter selection seeing the held-out cohort

**Risk.** Selecting hyperparameters by performance on the evaluated cohort — the most
common subtle leak in nested-CV code.

**Check.** Selection is an **inner leave-one-cohort-out over the training cohorts only**.
The held-out cohort is removed before `_inner_select` is called and is never passed to it.
When fewer than three training cohorts are available an inner cohort split is impossible
and pipeline defaults are used; this is recorded per fold rather than silently filled in.

**Note on the `MAX_INNER_FOLDS = 4` cap.** To control run time, at most four inner cohorts
are scored, drawn deterministically from the seed. This changes how thoroughly
hyperparameters are selected; it does **not** change which cohorts are eligible. The
held-out cohort is not in the candidate pool at all, so the leakage guarantee is unaffected
by the cap. This is stated in the function's docstring and in
`07_experiment_design.md` §6.9.

## L5. Feature harmonisation using the held-out cohort

**Risk.** Aligning cohorts to a shared feature space is a global operation, performed
before splitting.

**Check and honest assessment.** Harmonisation aligns all cohorts of a task to the
**union** of observed features. This is global, and it is reported as such. It is benign
for a specific reason: the union is determined by *which feature names exist*, not by any
label or outcome, and a feature absent from a cohort is set to zero. No value, label or
distributional statistic from the held-out cohort influences the training representation —
only the column ordering, which is shared by construction.

**What would not have been benign**, and was therefore avoided: using the *intersection*
of features (which would let the held-out cohort delete columns from training), or any
prevalence/variance filter computed on the pooled matrix (see L3).

## L6. Selecting the seed, model or transform after seeing results

**Risk.** Post-hoc selection dressed as a design choice.

**Check.**
- Seeds `[0, 1, 2, 3, 4]` are declared in `config/default.yaml`, with the comment that they
  "are never changed after inspecting results".
- Multi-seed averaging is restricted to `random_forest`, and that restriction rests on a
  measurement (`test_deterministic_models_are_seed_invariant` asserts bitwise-identical
  fold AUROCs across seeds 0 and 11 for every other family;
  `test_stochastic_model_does_vary_with_seed` asserts random forest does vary). The
  restriction is therefore a fact about the estimators, not a choice about which numbers to
  report.
- `transform: log` is the pre-specified default; the alternatives are reported as a
  robustness sweep (E7), not as candidates to pick a winner from.
- All three $\tau^2$ estimators are reported, with Paule–Mandel pre-specified as primary.

## L7. Non-determinism masquerading as a result

**Risk.** An unseeded component making a reported number unreproducible.

**Enforced by test.** `test_loco_is_exactly_repeatable` runs the same LOCO configuration
twice and asserts the fold AUROCs are exactly equal.

## L8. Temporal or batch structure inside a cohort

**Risk.** Within-cohort structure (sequencing run, collection date) could make a single
cohort's AUROC optimistic.

**Assessment, stated rather than solved.** This audit concerns cross-cohort leakage. Within
a cohort the held-out AUROC is computed on samples the model never saw, so there is no
leak in the LOCO sense. Residual within-cohort batch structure would inflate or deflate an
individual cohort's AUROC, which contributes to the between-cohort heterogeneity this
paper measures rather than invalidating it. The source datasets do not publish sequencing
run identifiers consistently, so this cannot be checked and is not claimed to have been.

---

## Summary

| Path | Status | Enforced by |
|---|---|---|
| L1 held-out samples in training | Closed | `test_held_out_cohort_is_absent_from_training` |
| L2 subject overlap across cohorts | Closed at identifier level; residual risk stated | `test_no_sample_appears_in_two_cohorts` |
| L3 preprocessing fitted on all data | Closed | `test_preprocessing_is_fitted_on_training_data_only`, `test_pipeline_contains_all_fitted_steps`, `test_row_wise_transforms_cannot_leak` |
| L4 hyperparameters seeing test cohort | Closed | Engine construction; documented cap does not affect eligibility |
| L5 harmonisation | Global but label-free; union not intersection | Design, documented |
| L6 post-hoc selection | Closed | Config declaration + `test_deterministic_models_are_seed_invariant`, `test_stochastic_model_does_vary_with_seed`, `test_seeds_for_restricts_only_deterministic_models` |
| L7 non-determinism | Closed | `test_loco_is_exactly_repeatable` |
| L8 within-cohort batch structure | Not checkable from the published data; stated as a limitation | — |
