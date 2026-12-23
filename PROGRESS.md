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
2. **Real data: the heterogeneity/noise mix varies enormously BY TASK — superseding the
   earlier CDI-only impression that heterogeneity always dominates.** Full E2 run
   (Paule–Mandel, seed 0, 7 model families per task), median over families:

   | Task | K | median τ | median I² | median noise share | families with Q p<0.05 |
   |---|---|---|---|---|---|
   | cdi_16s | 3 | 0.146 | 0.887 | 0.111 | 7/7 |
   | ob_16s | 6 | 0.088 | 0.858 | 0.369 | 7/7 |
   | wirbel_crc_species | 9 | 0.062 | 0.586 | 0.418 | 5/7 |
   | crc_16s | 5 | 0.000 | 0.000 | 1.000 | 1/7 |
   | hiv_16s | 3 | 0.000 | 0.000 | 1.000 | 2/7 |
   | ibd_16s | 4 | 0.000 | 0.000 | 1.000 | 0/7 |

   So in 3 of 6 tasks the entire observed cross-cohort spread is consistent with
   within-cohort sampling noise, and in 1 of 6 it is ~89% heterogeneity. **This is the
   paper's strongest point:** a reader cannot tell which case they are in from a reported
   "mean ± SD across cohorts".
   **Essential caveat, must not be dropped:** Cochran's Q has very low power at k=3–5, so
   τ̂=0 means "not distinguishable from zero at this K", NOT "homogeneous". That caveat
   strengthens rather than weakens the argument and must be stated wherever τ̂=0 appears.
   Honest prediction intervals are 1.2–3.5× wider than the usual CI for the mean
   (`pi_over_ci_width`).
3. **At K=3–9 honest next-cohort intervals are near-uninformative** (often spanning
   most of [0,1] after clipping).
3b. **E3 real-data coverage (264 next-cohort evaluations, nominal 95%) — headline result.**

   | Procedure | Coverage | Wilson 95% | Mean width |
   |---|---|---|---|
   | Naive CI for the mean | **0.663** | 0.604–0.717 | 0.195 |
   | Cohort percentile bootstrap | **0.667** | 0.608–0.721 | 0.201 |
   | Random-effects PI | 0.909 | 0.868–0.938 | 0.453 |
   | Random-effects PI (HKSJ) | 0.909 | 0.868–0.938 | 0.453 |
   | Naive t prediction interval | 0.966 | 0.937–0.982 | 0.464 |
   | NCPI (proposed) | 0.970 | 0.941–0.985 | 0.598 |

   Two consequences that MUST survive into the manuscript:
   - **The CI for the mean degrades as K grows**: 0.864 (k=3) → 0.691 (4) → 0.621 (5) →
     0.586 (k=8). More cohorts make it a *worse* next-cohort statement. This is the
     mechanism made visible and is the strongest single piece of evidence for C1.
   - **The proposed NCPI does NOT beat the naive t prediction interval** (+0.4pp coverage
     for +29% width; Wilson intervals overlap). The recommendation is therefore the SIMPLE
     t prediction interval, and NCPI is reported as a procedure that failed to improve on
     it. Do not re-frame NCPI as a win.
   - `re_pi` and `re_pi_hksj` are identical to machine precision (max width difference
     exactly 0.0 over 264 intervals), confirming the Paule–Mandel/HKSJ identity on real
     data.
   - E3 skips cdi_16s and hiv_16s: a nested cohort hold-out needs K>=4.
4. **Percentile bootstrap over cohorts is anticonservative** at small K — it cannot
   exceed the observed range.
4b. **E4 simulation (59 994 intervals, KNOWN ground truth) agrees with E3 and sharpens it.**
   Coverage of the TRUE next-cohort performance of the deployed model:

   | Procedure | K=3 | K=5 | K=8 | K=12 |
   |---|---|---|---|---|
   | Naive CI for the mean | 0.864 | 0.823 | 0.779 | **0.762** |
   | Cohort percentile bootstrap | **0.542** | 0.806 | 0.924 | 0.981 |
   | Naive t prediction interval | 0.956 | 0.988 | 0.992 | 0.999 |
   | Random-effects PI (= HKSJ) | 1.000 | 0.934 | 0.888 | 0.882 |
   | NCPI (proposed) | 1.000 | 1.000 | 0.998 | 0.999 |

   Coverage of the OBSERVED next-cohort estimate (stricter, and what a practitioner
   actually sees) — naive CI collapses to **0.455** at K=12; naive t PI holds at
   0.921–0.938; NCPI 0.943–1.000.

   Coverage of the naive CI falls monotonically with heterogeneity: 0.921 (homogeneous) →
   0.877 (mild) → 0.768 (moderate) → 0.706 (strong).

   Widths at K=3: naive_ci 0.271, naive_pi 0.499, re_pi 0.797, **ncpi 0.967** (i.e. nearly
   all of [0,1]). By K=12 naive_pi (0.273) and ncpi (0.272) coincide — NCPI's extra width
   is concentrated exactly where K is smallest.

5. **Train-size (deployment) bias quantified in simulation (mean LOCO minus true θ):**
   −0.0245 (K=3), −0.0082 (K=5), −0.0045 (K=8), −0.0015 (K=12). The log-linear
   extrapolation recovers it well at K≥5 (`delta_used` 0.0100 vs true 0.0082 at K=5;
   0.0041 vs 0.0045 at K=8; 0.0020 vs 0.0015 at K=12) but is **not estimable at K=3**,
   which is where the bias is largest. Report that limitation, do not round it off.

5a. (Earlier pilot subset, superseded by the figures above but consistent in direction)
   at K=3 the LOCO mean sat
   ~0.04–0.05 AUROC below the deployed model's true next-cohort performance; the gap
   closed by K=5.
6. **HKSJ is algebraically redundant under Paule–Mandel** (PM sets Σw(θ−μ)²=k−1, so
   the HKSJ SE equals the inverse-variance SE exactly). Verified numerically and in a
   unit test. Reported honestly as a non-component, not claimed as a contribution.
7. **CORRECTED — four families are seed-dependent, not one.** The earlier
   "only random_forest" measurement was invalidated by the speed patches themselves
   (GBM `early_stopping=True` draws a random validation split; saga `tol=1e-3` stops the
   solvers converging to a common point). Re-measured on crc_16s over seeds {0,1,2,11},
   as max per-fold AUROC spread / SD of the mean:
   random_forest 0.0886/0.0132, gradient_boost 0.0611/0.0124, elasticnet 0.0010/0.0001,
   logreg_l1 0.0007/0.0000; logreg_l2, svm_rbf, knn, prevalence all exactly 0.
   `STOCHASTIC_MODELS = {random_forest, gradient_boost, elasticnet, logreg_l1}`, E1 is
   144 jobs, and tests assert the claim in BOTH directions plus the magnitudes.
   **Reportable finding:** seed noise within one learner (up to 0.089) exceeds the
   median difference *between* learners (0.048).
8. Wirbel species: 7727 features → 698 survive the 5% prevalence filter.
9. **HIV transfers BELOW chance for every model family.** Full E1: hiv_16s LOCO AUROC
   0.349–0.446 (mean over folds) for all seven non-trivial families; per-fold values reach
   0.306. The inversion is consistent across families and across all three held-out
   cohorts, so it is not noise. Candidate explanation to pursue in the error analysis
   (E9): Noguera-Julian et al. showed that MSM status rather than HIV status drives
   microbiome differences in these cohorts, so a model trained on cohorts with one
   population composition can rank cases below controls in a cohort with another. Must be
   reported prominently, not dropped.
10. **Full E1 completed**: 360 LOCO fold rows + 360 pooled rows, 16.5 min wall clock on 4
    cores. 0 NaN AUROCs. 36 folds have DeLong variance exactly 0 (30 = prevalence
    baseline at AUROC 0.5; 6 = near-perfect separation on cdi at AUROC 0.9938–1.0); these
    hit `VAR_FLOOR` and pass through the decomposition rather than being dropped.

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
