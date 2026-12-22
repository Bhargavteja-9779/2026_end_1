# Progress checkpoint (resume state)

If this session is interrupted (usage limit, timeout), resume from here. All state is
on disk; nothing needs re-deriving from conversation.

Branch: `claude/nifty-davinci-h04mko`

## Decisions already locked (do not redo)

**Target journal: Briefings in Bioinformatics (OUP).** IF 7.3 (2025), Q1 in both JCR
categories (Biochem Res Methods 4/85; Math & Comp Biol 6/67), median submission→final
decision 8 days, fully OA since Jan 2024, online ISSN 1477-4054. Submission-to-acceptance
is NOT published by OUP and is recorded as unverified. Full records in
`Target_Journal_Submission/journal_selection/`.

**Topic.** Inference for *grouped / leave-one-cohort-out (LOCO)* cross-validation in
multi-cohort omics machine learning: what LOCO estimates, how much of the observed
cross-cohort spread is heterogeneity vs sampling noise, whether next-cohort intervals
are calibrated, and how underpowered cross-cohort method comparisons are.
Anchor gap: Bates, Hastie & Tibshirani (JASA) solved inference for i.i.d. CV; nobody
has done the analogous analysis for the grouped protocol that omics now recommends.

**Data (downloaded, md5-verified, cached in `data/processed/`).**
- MicrobiomeHD, Zenodo 10.5281/zenodo.1146764, CC BY-NC 4.0. 16S genus level.
  Tasks: crc_16s (K=5), ob_16s (K=6), ibd_16s (K=4), cdi_16s (K=3), hiv_16s (K=3).
- Wirbel et al. 2019, Zenodo 10.5281/zenodo.3517209, CC BY 4.0. Shotgun mOTUs2 species,
  wirbel_crc_species (K=9). KEGG profiles also downloaded (optional feature-space check).
- 30 cohorts total, n = 20–644, prevalence 0.30–0.90.

## Findings so far (evidence-backed; do NOT overwrite with assumptions)

1. **Pilot simulation refuted the original hypothesis.** Naive LOCO t-intervals were
   roughly calibrated or conservative, not anticonservative. The paper does NOT claim
   undercoverage of the naive prediction interval.
2. **Real data: heterogeneity dominates sampling noise.** CDI/logreg: τ=0.187,
   I²=0.87, noise share ≈ 9%. Consequence: CI-for-the-mean is not a next-cohort
   statement.
3. **At K=3–9 honest next-cohort intervals are near-uninformative** (often spanning
   most of [0,1] after clipping).
4. **Percentile bootstrap over cohorts is anticonservative** at small K — it cannot
   exceed the observed range.
5. **Train-size (deployment) bias is real at small K**: at K=3 the LOCO mean sat
   ~0.04–0.05 AUROC below the deployed model's true next-cohort performance; the gap
   closed by K=5.
6. **HKSJ is algebraically redundant under Paule–Mandel** (PM sets Σw(θ−μ)²=k−1, so
   the HKSJ SE equals the inverse-variance SE exactly). Verified numerically and in a
   unit test. Reported honestly as a non-component, not claimed as a contribution.
7. **Only `random_forest` is seed-dependent**; every other model family reproduces its
   LOCO AUROCs bitwise across seeds (unit-tested). Multi-seed runs are restricted to it.
8. Wirbel species: 7727 features → 698 survive the 5% prevalence filter.

## Code state

`Target_Journal_Submission/code/` — all written and importable:
- `src/evaluation/metrics.py` (AUROC validated to 1e-12 vs sklearn; DeLong variance and
  covariance; bootstrap; Hanley–McNeil)
- `src/evaluation/loco.py` (LOCO engine, pooled-CV contrast, cohort learning curve,
  `estimate_deployment_delta`)
- `src/statistics/{decomposition,intervals,comparison,power}.py`
- `src/simulation/generator.py` (hierarchical simulator with known ground truth)
- `src/{data,preprocessing,models,training,visualization}/`
- `experiments/e1,e2,e3,e4,e5,e6,e7,e9,e10`, `run_all.py`, `config/default.yaml`
- `tests/` — 26 statistics tests pass; reproducibility/leakage tests added.

## Remaining work

- [ ] Finish full E1, then run E2–E10 (`python run_all.py --mode full --skip-build`)
- [ ] Figures + tables from result files only
- [ ] Manuscript (BiB format) → claim-evidence audit → citation audit
- [ ] 10 adversarial review rounds with real fixes and re-runs
- [ ] Consistency + reproducibility audits, DOCX + cover letter, rejection-risk report
