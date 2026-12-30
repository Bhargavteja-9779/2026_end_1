# Review 3 — Statistics, data splits, leakage and baseline fairness

> AI-assisted internal review. Not a referee report from *Briefings in Bioinformatics*.
> Reviewer #3 had read-only tools plus code execution, saw no other review, and did not
> read `REVIEW/`.

## Summary

I audited the pipeline code rather than its description, and recomputed the quoted values against `results/*.csv` by hand wherever a median or count was cheap to reproduce.

**The leakage audit comes back clean.** `VarianceTopK`, `PrevalenceFilter`, the transforms and the scaler are all fit/transform pairs inside a `sklearn` `Pipeline` (`code/src/preprocessing/transforms.py`, `code/src/models/zoo.py:93-100`); the held-out cohort is removed before any fit in both the outer LOCO loop (`code/src/evaluation/loco.py:111-123`) and the nested hold-out design (`code/experiments/e3_coverage_real.py:69-89`); inner hyperparameter selection draws its folds only from `train_cohorts` (`loco.py:63-101`); the `s2_new` plug-ins in `re_pi_tau_fixed` and `ncpi` use the median of the *inner* variances only; the union-of-genera alignment and the GPL10558 probe intersection use feature identities, not values, and the padded columns are dropped by the prevalence filter before they reach a model. I checked all of these specifically and found no path by which the held-out cohort influences preprocessing, selection or thresholds. I also confirmed the HKSJ algebra, the Paule–Mandel solver, the REML restricted likelihood, the Sun–Xu DeLong components and the Higgins–Thompson–Spiegelhalter $t_{k-2}$ reference are each correct and on the right scale, and that Tables 3, 11 and 14 reproduce exactly.

What does not hold up is narrower and fixable, but some of it is load-bearing. Three findings matter most: (i) §3.7's robustness paragraph prints five numbers that contradict `results/e7_robustness.csv` **and** the paper's own supplement, including a conclusion §S2.2 explicitly retracts; (ii) the §3.6 conclusion that the random-effects test is "unusable at small $K$" is an artefact of one `max()` call in `decomposition.py:182`, not a property of the test; (iii) the recommended interval's degeneracy is reported only at $K$=3, while the paper's own result file shows it is worse at $K$=5 and $K$=8.

**Yardstick.** Measured against this journal's accepted comparators the inferential ambition here is far above norm: [PMC11070729](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11070729/) compares methods with one-sided paired $t$-tests on per-fold F1 means, reports uncertainty as "the F1-macro mean and F1-macro standard deviation" and applies no multiple-testing correction or interval of any kind; [PMC12710473](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12710473/) reports "the median of metric performances (±SD) across iterations" with no intervals, no correction and a two-dataset test set. That is exactly the practice this manuscript audits, and it audits it correctly. The consequence for review is that the paper must be held to the standard it sets for others, and F3.1, F3.3 and F3.4 are places where it is not.

## Findings

### F3.1 [major] §3.7's robustness numbers contradict the result file and the paper's own supplement, and restate a retracted conclusion

**Location:** §3.7, lines 704-708; against `results/e7_robustness.csv`, supplementary.md §S2.2 and §S2.5.

**Evidence:** §3.7 states: "the rank transform gives a higher median $\hat\tau$ (0.058) than log (0.029) or CLR (0.034); the prevalence filter moves it from 0.087 unfiltered to 0.000 at 20%"; and "restricting to the core set present everywhere *raises* $\hat\tau$ (0.0141 → 0.0340)". Recomputed from `results/e7_robustness.csv` on the subset the audit script itself defines (`audit_claims.py:182-195`), 12 task–model configurations per arm:

| arm | §3.7 prints | median $\hat\tau$ in the file | §S2.2/§S2.5 prints |
|---|---|---|---|
| rank transform | 0.058 | **0.045** | 0.045 |
| CLR transform | 0.034 | **0.022** | 0.022 |
| prevalence filter off | 0.087 | **0.065** | 0.065 |
| prevalence filter 20% | **0.000** | **0.067** | 0.067 |
| union feature space | 0.0141 | **0.0290** | 0.029 |
| subsample to n=50, noise share | 0.987 | — | 0.975 |

The 0.0141 is not a median at all: it is the single value in row 3 of the file. The audit script registers the correct value — `("3.7: union-feature-space median tau is 0.0290", 0.0290, ...)` — so the paper's own gate disagrees with its own Results text. Worse, §S2.2 states of the 20% filter: "An earlier version of this table reported the 20% filter as $\hat\tau = 0.000$ and concluded that heterogeneity was 'no longer detectable'. **That was wrong.**" §3.7 still prints 0.000 and still tells that story. §S2.5 likewise says the core-vs-union gap "is smaller than an earlier version of this section reported", while §3.7 prints the larger, superseded gap. None of these six numbers is a registered claim.

**Fix:** Replace the §3.7 sentences with the de-duplicated values: rank 0.045, log 0.029, CLR 0.022; prevalence filter 0.065 (off), 0.029 (5%), 0.067 (20%), stating the relationship is non-monotone rather than that heterogeneity vanishes; harmonisation 0.029 → 0.034; subsample noise share 0.975. Register all six as claims. Delete the retracted "0.000 at 20%" reading entirely.

### F3.2 [major] The §3.6 verdict on the random-effects test is produced by a variance floor, not by the test

**Location:** §3.6, lines 680-691; `code/src/statistics/decomposition.py:176,182`; `power.py:23-29`; `comparison.py:125-140`.

**Evidence:** §3.6 concludes "The random-effects test is severely conservative exactly where it is most needed: its type-I error is **0.000 at $K=3$** ... A test that essentially never rejects where the real questions live is not a conservative choice; it is an uninformative one", and makes the paired $t$ primary on that basis. In the simulator every cohort is given the *same* within-cohort variance, `var_diff = np.full(k, s2_d)`. Under equal weights the HKSJ standard error reduces algebraically to the ordinary paired-$t$ standard error: $\mathrm{SE}^2_{\mathrm{HKSJ}} = \sum w(\hat d_g-\mu)^2 / [(k-1)\sum w] = s^2_d{}'/k$, and the pooled $\mu$ equals the unweighted mean. Both tests use $t_{k-1}$. So in this simulation the two tests differ by **exactly one thing**: `se_mu_hksj=max(hksj, se_mu)` in `decomposition.py:182`, which floors the standard error at the inverse-variance value. At $K$=3 with $\tau_d=0.0178$ and $s^2_d=0.00232$, $\hat\tau^2$ truncates to 0 whenever the sample variance falls below $s^2_d$ — roughly 58% of null draws, and overwhelmingly in exactly those draws where the paired $t$ rejects — and the floored test then needs $|\bar d| > 4.303\sqrt{0.00232/3} = 0.120$ against a null SD of 0.030, a four-sigma event. That is the whole of the 0.000. The monotone recovery (0.000 → 0.013 → 0.039 → 0.045 at $K$ = 3, 8, 30, 50, verified in `e6_power_grid.csv`) is the floor binding less often as the sample variance concentrates above $s_d^2$ — the exact signature. Without the `max()`, the "random-effects HKSJ test" in this design *is* the paired $t$-test. Note also that under Paule–Mandel the paper's own §3.5 identity makes the HKSJ correction inert, so the arm labelled "random-effects HKSJ test" is not HKSJ-adjusted at all except through that floor.

**Fix:** State the mechanism explicitly in §3.6 and re-run `simulate_power` with the unfloored Knapp–Hartung standard error as a third arm, reporting both. If the unfloored arm tracks the paired $t$, the conclusion must change from "the random-effects test is unusable at small $K$" to "the ad hoc floor on the HKSJ standard error, not the random-effects model, destroys power at small $K$". Rename the arm in Tables 6-7 so it does not claim an adjustment §3.5 proves inert.

### F3.3 [major] The recommended interval's degeneracy is reported only at K=3, and is worse at K=5 and K=8

**Location:** §3.3 lines 464-472, line 566; §4 "The recipe, in full"; against `results/e3_coverage_summary.csv` row 4.

**Evidence:** The paper states the reading rule itself: "An interval truncated at 0 or 1 cannot fail on the truncated side, so coverage cannot be read without the truncation rate." It then reports the recommended `naive_pi`'s truncation only at $K$=3. Row 4 gives the full profile:

| $K$ | 3 | 4 | 5 | 8 |
|---|---|---|---|---|
| `naive_pi` truncated at a bound | 0.2717 | 0.0261 | 0.2319 | **0.3092** |
| `naive_pi` wider than 0.5 | 0.4674 | 0.2087 | **0.8406** | 0.0000 |

Truncation is **not** monotone in $K$ and is highest at the *largest* cohort count (30.9% at $K$=8), because the shotgun AUROCs sit near 0.8 and the upper bound reaches 1. At $K$=5 the interval is wider than 0.5 in 84.1% of cases. By the paper's own rule, the headline 0.969 cannot be read without these numbers, and the claim that the problem is confined to $K\lesssim4$ is contradicted by the file. Separately, §4's recipe prints $\bar\theta \pm t_{K-1}s\sqrt{1+1/K}$ with no instruction to truncate at $[0,1]$, whereas every evaluated interval used `bounded=True`, so the widths in Table 3 are not the widths a reader following the recipe obtains.

**Fix:** Add truncation and wide rates per $K$ for every procedure to Table 3 (the columns exist), replace "Below about four cohorts" with the measured statement, and either make `naive_pi_logit` — clip rate 0.000 at every $K$ — the default recommendation, or state in §4 that the AUROC scale requires truncation and the logit form avoids it.

### F3.4 [major] §3.9's correlations and §3.10's Spearman treat dependent evaluations as independent, include the excluded baseline, and are uncorrected

**Location:** §3.9 lines 744-750; §3.10 lines 760-763; `e9_error_analysis.py:47,64-80`; `results/e9_miss_correlates.csv`.

**Evidence:** §3.9 reports point-biserial correlations of −0.309 ($p < 10^{-4}$) and −0.266 ($p < 10^{-4}$). Two defects, both of which the paper elsewhere forbids:

1. **n = 576, not 552.** `e9_error_analysis.py:47` reads `e3_coverage_real.csv` whole and never filters `model != "prevalence"` for the correlation loop (it does so only for the hardest-cohort table). The 24 baseline rows are inside every correlation, contradicting §3.1 ("excluded from every performance summary, decomposition and coverage figure in this paper").
2. **The p-values assume 576 independent trials while the predictor is constant within a cohort.** `bray_curtis_to_rest` is a cohort-level covariate, so there are 24 distinct predictor values each repeated 23-24 times. §2 commits the paper to the opposite treatment. At the honest unit, 24 cohorts, $r = -0.309$ is $p \approx 0.14$; nothing like $3\times10^{-14}$.

The same applies to §3.10's "Spearman −0.778, $p < 10^{-100}$" over 690 folds nested in 30 cohorts and 6 tasks. Additionally the 54 point-biserial tests carry no BH correction although BH is applied to the 312 comparisons in §3.6 — and two sit just inside 0.05 (0.0287, 0.0394), so correction would change their status.

**Fix:** Add the baseline filter. Aggregate coverage to the cohort level (24 rows) before correlating, or compute the p-value by a cluster permutation over cohorts, and report the cohort count next to $r$. Apply BH across the 54 tests. Either drop the $p<10^{-100}$ or recompute it on the 36 task–family pairs that are the paired unit named in that sentence.

### F3.5 [major] The paired t-test's nominal level is established under independence that §3.3 shows is violated, and the BH family mixes seed replicates with baseline pairs

**Location:** §3.6 lines 672-682; §2 "Comparison and power"; `power.py:23-29`; `e6_power_design.py:63,93-97`.

**Evidence:** §3.6 makes the paired $t$ primary "because it is the one that holds its nominal level", with type-I error 0.041–0.051. But `_synthetic` draws $k$ **independent** cohort differences. §3.3 of the same paper establishes the opposite for LOCO: "LOCO folds share training cohorts, so the fold estimates are positively dependent and the naive $t$ standard error is biased downward [bates2024cv]". The same downward bias applies to the paired $t$ over LOCO fold differences, so the simulated 0.041-0.051 cannot be carried to the 312 real comparisons, which is exactly where it is used. Secondly, the BH family is built over every row of `e6_observed_effects.csv` = 28 model pairs × 6 tasks × seeds; seed replicates of the same pair in the same task are repeats of one hypothesis, inflating $m$ and breaking BH's basis with near-duplicate tests. Thirdly, `combinations(sorted(preds), 2)` includes the prevalence baseline: 42 rows with `mean_diff` around 0.204 and raw $p$ of order $10^{-4}$. So "median absolute difference 0.031" and "86% fall below the detectable difference" are computed over a set including 42 comparisons against a constant predictor.

**Fix:** (a) State in §3.6 that type-I calibration is established under independent cohort differences and that LOCO dependence makes the real-data paired $t$ anticonservative, so the MDEs are if anything optimistic. (b) Aggregate seeds within (task, pair) before BH, or report $m$ as the number of distinct hypotheses. (c) Exclude the 42 prevalence pairs and re-report the median absolute difference, the 86% figure and the 27/312 count over the 270 genuine family pairs.

### F3.6 [moderate] "Noise share" is computed by two different formulas, so the §3.13 replication comparison is not like-for-like

**Location:** §3.2 lines 386-388 and §3.13 line 826; `decomposition.py:186` versus `:210`; `e13_transcriptome_replication.py:163`.

**Evidence:** §3.2 defines the statistic as "$\bar s^2/(\hat\tau^2 + \bar s^2)$" = `noise_fraction_of_implied`. But §3.13's "noise share **0.216**" is the median of `fe.noise_share`, which is `mean_s2 / observed_variance` — a different estimator. The proof is in the file: the `svm_rbf` row has `noise_share = 1.003050729`, impossible for a bounded ratio. Recomputing the §3.2 formula gives ~0.205. The comparison is quoted in a sentence whose whole point is that it is computed "the same way". The direction favours the paper, so the conclusion survives, but the number as printed does not follow from the definition given.

**Fix:** Change `e13_transcriptome_replication.py:163` to write `noise_fraction_of_implied`, re-run E13, update §3.13 and the abstract. Alternatively rename `RandomEffects.noise_share` to `noise_share_of_observed`.

### F3.7 [moderate] The "cohort percentile bootstrap" arm is not a bootstrap, and its failure is a property of the implementation

**Location:** §2 "Inference procedures"; §3.3 lines 515-517; §3.13 line 840; `intervals.py:196-208`.

**Evidence:**

```python
for b in range(n_boot):
    idx = rng.integers(0, k, k)
    draws[b] = rng.choice(theta[idx])
```

Each element of `theta[idx]` is marginally uniform on $\{\theta_1,\dots,\theta_k\}$, so `rng.choice(theta[idx])` is *exactly* uniform on the $k$ observed estimates: the inner resample is provably vacuous. The procedure is a Monte-Carlo approximation to the empirical distribution of the $k$ estimates — at $k$=3 it returns $[\min\theta,\max\theta]$ — not a bootstrap of any statistic. §3.3's explanation is correct for *this* estimator but is offered as a structural property of the percentile bootstrap over cohorts, which a bootstrap-$t$ or a bootstrap of the predictive quantity does not share. §3.13's "the cohort bootstrap is worst here, at 0.667" and Key Point 5 are therefore conclusions about a straw comparator.

**Fix:** Either delete the inner resample and describe the arm honestly as "the empirical quantiles of the $K$ per-cohort estimates", or add a genuine bootstrap predictive interval as a tenth arm. Do not describe the anticonservatism as a property of bootstrapping in general.

### F3.8 [moderate] The cluster bootstrap resamples cohorts but not tasks, although intervals within a task share most of their inputs

**Location:** §2 lines 327-330; §3.3 lines 434-437; §S1; `intervals.py:361-396`.

**Evidence:** The justification is cohort-level replication only. But the 24 clusters are nested in only four tasks with $K \ge 4$, and in the nested design the interval for cohort $j$ is built from LOCO within all cohorts except $j$, so two cohorts of the same task share $K-2$ of their inner estimates and the same disease, assay and heterogeneity. Resampling cohorts independently still overstates precision; the honest upper bound on independent information is four tasks. The paper acknowledges the task confound for the $K$ trend but not for the intervals. In E13 the same routine runs with `n_clusters = 6`, where four of nine arms return `coverage_hi = 1` exactly.

**Fix:** Report a second interval with the **task** as the resampling unit alongside the cohort-level one for Table 3. For E13, say a 6-cluster percentile bootstrap cannot resolve the upper tail and give the interval as descriptive only.

### F3.9 [moderate] The abstract and Key Points quote the secondary test's design numbers — the error §3.6 says it fixed

**Location:** Abstract lines 42-44; §3.6 lines 661-670; `results/e6_design.csv`.

**Evidence:** §3.6 says "The submitted version printed only the second row without naming its test. We report both, with the paired $t$-test as primary". The abstract then prints "0.175 AUROC at three cohorts and 0.060 at nine ... 54 cohorts". The paired-$t$ (primary) values are **0.170**, **0.055** and **53**; 0.175/0.060/54 are the `random_effects_hksj` rows. So the abstract still prints the second row without naming its test, for a test §3.6 and §4 tell readers not to use.

**Fix:** Change the abstract to 0.170, 0.055 and 53 and name the paired $t$; or print both with their tests named.

### F3.10 [moderate] MDE and required-K are first-crossing Monte-Carlo estimates with no error bar, and the τ_d sensitivity in the result file is never reported

**Location:** §3.6 lines 657-670; `power.py:112-126, 81-109`; `results/e6_design.csv`.

**Evidence:** `minimum_detectable_effect` walks a 0.005 grid and returns the *first* $\mu$ whose Monte-Carlo power reaches 0.80, with `n_sim` = 1000. At power 0.8 the Monte-Carlo SE is 0.013, so first-crossing is biased downward by construction, and the MDEs are printed to three decimals with no interval. `cohorts_required` has the same structure. Separately, `e6_design.csv` contains the whole $\tau_d \in \{0.0178, 0.02, 0.05, 0.10\}$ sweep, and the conclusion moves a long way across it: required cohorts for a 0.02 difference are 53, 55, **95** and **251**; the MDE at $K$=3 is 0.170, 0.170, 0.225 and not reached by 0.300. None appears in the manuscript. And $\tau_d = 0.0178$ is itself a median of zero-truncated estimates the paper elsewhere calls badly determined.

**Fix:** Report the Monte-Carlo tolerance on each MDE (or raise `n_sim` and interpolate rather than taking the first crossing), and add the $\tau_d$ sweep, noting the required cohort count ranges 53-251. State that the truncation biases the MDEs downward, i.e. the underpowering claim is conservative.

### F3.11 [minor] "Identical tuning budgets" is not what the code does

**Location:** §2 "Protocol"; `zoo.py:32-41`; `loco.py:60,81-84`.

**Evidence:** `GRIDS` gives 5 points to each logistic regression, 6 to elastic net, 4 to random forest, 4 to gradient boosting, 3 to the RBF-SVM (with `gamma` fixed), 3 to kNN and 0 to the baseline. And `MAX_INNER_FOLDS = 4` caps inner selection at four training cohorts, so on the nine-cohort task selection sees less than half the available inner folds. Neither choice advantages the recommended procedure, but the claim as written is false.

**Fix:** Change to "grids of three to six configurations per family, selected by an inner LOCO loop over at most four training cohorts" and give the grid sizes in the supplement.

### F3.12 [minor] Two preprocessing steps are fitted on the held-out cohort itself

**Location:** §2 "Protocol"; `code/src/data/tb_transcriptome.py:198-206`.

**Evidence:** The per-cohort log2 scale detection (`logged = bool(np.nanmax(X) > 100)`) and the NaN fill with that cohort's own probe median are computed from each cohort's own values, including the held-out one. Both are label-free, deployment-realisable and arguably the *right* choice (the comment says a cross-cohort imputation "cannot be imputed from other cohorts without leaking across them"), so this is not leakage in any sense that affects a result. But the blanket statement in §2 is not literally true.

**Fix:** Add a half-sentence to §2 or §S0.3 naming the two cohort-local, label-free steps and why they are applied that way.

### F3.13 [minor] Two unqualified claims that the files qualify

**Location:** §3.2 line 394; §3.3 lines 528-531.

**Evidence:** (a) "Where $\hat\tau > 0$ and $Q$ is significant, there is evidence of genuine between-cohort heterogeneity" — the 42 $Q$ tests carry no multiplicity control, while §3.6 applies BH to 312 comparisons. (b) "The confidence interval under-covers $\mu$ as well, mildly and at every $K$: 0.883, 0.896, 0.891 and 0.918" — these are means over the five normal settings; within that average the homogeneous and mild cells at $K$=12 are 0.940 and 0.944, at nominal within Monte-Carlo error ($n$=500, SE 0.013). The shortfall is concentrated in the heterogeneous settings, which is interesting and is not said.

**Fix:** (a) Add BH across the 42 $Q$ tests, or say the p-values are descriptive and uncorrected. (b) Qualify to "under-covers $\mu$ on average at every $K$ (0.88-0.92), with the shortfall concentrated in the moderate and strong settings", and attach the Monte-Carlo SE.

## What I checked and found correct

- **The HKSJ identity is correctly stated and correctly bounded.** Paule–Mandel solves $\sum w_g(\hat\theta_g-\mu)^2 = k-1$, so $\mathrm{SE}^2_{\mathrm{HKSJ}} = 1/\sum w$. The parenthetical is right about *why* the identity is exact rather than one-sided: when $\hat\tau^2$ truncates to 0 the PM equation is not solved and the raw HKSJ SE is *smaller*, and `max(hksj, se_mu)` (the Röver modified form) restores equality. The scope is correct — only the standard error is varied, and the $t_{k-2}$ reference is the HTS one for both arms. The 8 identical pairs and the 0 maximum width difference over 552 real intervals both check out. (The one consequence the paper does *not* draw from its own identity is F3.2.)
- **DeLong.** `_structural_components` is the Sun–Xu midrank formulation with `ddof=1`; the covariance uses matched components on the same samples; `var_diff = v_A + v_B - 2cov` with a documented fall-back to the independence bound only when non-positive. Degenerate cohorts return `nan` for $m<2$ or $n<2$ and are filtered by `isfinite` downstream; single-class held-out cohorts are skipped before any fit; the constant baseline's zero variance is floored at `VAR_FLOOR` and the baseline excluded from every coverage and decomposition summary — the one place it is *not* excluded is E9 and E6, which is F3.4 and F3.5.
- **τ̂ = 0 handling.** Honest and consistent in §3.2, §3.12 and limitation (xi). The recommended interval genuinely never forms $\hat\tau^2$, so the headline recommendation does not depend on the $\tau^2$ estimator — I checked this and it is true.
- **Small-k arms.** The conclusions do not rest on them: the $K$=3 tasks are excluded from the real-data coverage design by construction, the $K$-trend claim is carried by E15 and E4, and §3.13's six-cohort corpus is explicitly not claimed as precise.
- **Numbers that reproduce exactly.** Table 3 (all nine rows, coverages, cluster intervals, widths, clip rates, miss splits); the per-$K$ row 0.848/0.687/0.572/0.488; Table 14's full grid; the 19 procedures × 552 = 10 488 and the 8 inert HKSJ pairs; the simulation means; the type-I series; the 720/690/69/23 fold accounting.

## Recommendation

**Major revision.**

The statistical core of this paper is sound and, by the standard of this journal's accepted comparators, unusually careful: where PMC11070729 compares methods with uncorrected one-sided paired $t$-tests on fold means and PMC12710473 reports median ± SD with no interval at all, this manuscript separates estimands, implements DeLong and Paule–Mandel correctly, proves its own HKSJ component inert, and clusters its coverage intervals on the right unit in the analyses that carry the argument. I found no leakage: the held-out cohort reaches no filter, no variance ranking, no hyperparameter and no threshold, and I checked each path in the code rather than in the prose. The headline claims all reproduce from the result files. What stops this from being a minor revision is that three supporting statements are wrong in ways a referee cannot wave through: a Results paragraph (§3.7) whose five printed numbers contradict both the result file and the paper's own supplement, including a conclusion the supplement formally retracts; a §3.6 verdict that is an artefact of a single variance floor the paper never identifies and whose inertness it elsewhere proves; and a recommendation whose degeneracy is reported at $K$=3 while the same file shows it is worse at $K$=5 and $K$=8. Add the F3.4 and F3.5 dependence lapses — p-values on clustered evaluations, and a BH family containing seed replicates and the baseline the paper says it excludes everywhere — and the pattern is a paper that applies its own standard rigorously to the procedures it audits and less rigorously to the sentences it writes about them. All of it is fixable from data already in the repository, with no new experiment and no new seed; F3.2 needs one extra Monte-Carlo sweep with one `max()` removed.
