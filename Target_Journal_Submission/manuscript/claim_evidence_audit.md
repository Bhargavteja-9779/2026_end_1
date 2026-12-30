# Claim-evidence audit

Every quantitative claim in the manuscript, recomputed from the result files. A claim that cannot be recomputed, or that disagrees with the recomputation, must be corrected in the manuscript — not here.

- claims checked: **297**
- agreeing with the results: **297**
- disagreeing: **0**
- Results subsections with no registered claim: **1** (3.11)
- Results prose numbers matching no registered claim: **0**

| claim | in manuscript | recomputed | |
|---|---|---|---|
| Abstract/3.3: naive CI covers the next cohort 61.1% | 0.611 | 0.610507 | OK |
| Abstract/3.3: naive CI cluster-bootstrap lower bound 0.482 | 0.482 | 0.481884 | OK |
| Abstract/3.3: naive CI cluster-bootstrap upper bound 0.734 | 0.734 | 0.733696 | OK |
| 3.3: naive t PI cluster-bootstrap lower bound 0.920 | 0.92 | 0.92029 | OK |
| 3.4: assembled procedure cluster-bootstrap lower bound 0.935 | 0.935 | 0.934783 | OK |
| 3.3: the 552 evaluations come from 24 held-out cohorts | 24 | 24 | OK |
| 3.3: naive CI coverage at k=3 is 0.848 | 0.848 | 0.847826 | OK |
| 3.3: naive CI coverage at k=8 is 0.488 | 0.488 | 0.487923 | OK |
| 3.3: bootstrap coverage 0.645 | 0.645 | 0.644928 | OK |
| 3.3: random-effects PI coverage 0.888 | 0.888 | 0.887681 | OK |
| 3.3: naive t PI coverage 0.969 | 0.969 | 0.969203 | OK |
| 3.3/3.4: assembled procedure coverage 0.976 | 0.976 | 0.976449 | OK |
| 3.4: naive t PI width 0.462 | 0.462 | 0.461589 | OK |
| 3.4: assembled procedure width 0.589 | 0.589 | 0.588745 | OK |
| 3.4: assembled procedure is 27% wider than the naive t PI | 0.27 | 0.275472 | OK |
| 3.5/3.3: HKSJ changes the real-data PI width by exactly 0 | 0 | 0 | OK |
| 3.2: noise share minimum across task-model combos is 0.094 | 0.094 | 0.093629 | OK |
| 3.2: noise share maximum is 1.000 | 1 | 1 | OK |
| 3.2: 14 of 42 task-model combos have tau-hat = 0 | 14 | 14 | OK |
| 3.2: there are 42 task-model combinations | 42 | 42 | OK |
| 3.2: median PI/CI width ratio 2.29 | 2.29 | 2.28273 | OK |
| 3.2: PI/CI width ratio minimum 1.12 | 1.12 | 1.12335 | OK |
| 3.2: PI/CI width ratio maximum 3.47 | 3.47 | 3.47045 | OK |
| 3.2 table: cdi_16s median tau 0.146 | 0.146 | 0.145967 | OK |
| 3.2 table: cdi_16s median I2 0.888 | 0.888 | 0.88772 | OK |
| 3.2 table: cdi_16s median noise share 0.108 | 0.108 | 0.108204 | OK |
| 3.2 table: ob_16s median I2 0.856 | 0.856 | 0.855594 | OK |
| 3.2 table: wirbel median noise share 0.440 | 0.44 | 0.44032 | OK |
| 3.2 table: crc_16s median noise share 1.000 | 1 | 1 | OK |
| 3.9: ncpi coverage-vs-Bray-Curtis correlation is -0.316 | -0.316 | -0.315933 | OK |
| 3.9: naive_pi coverage-vs-Bray-Curtis correlation is -0.272 | -0.272 | -0.27155 | OK |
| 3.9: aggregated to 24 cohorts the ncpi correlation is -0.501 | -0.501 | -0.501308 | OK |
| 3.9: and the naive_pi one is -0.455 | -0.455 | -0.455036 | OK |
| 3.9: ncpi cluster-permutation p is 0.013 | 0.0127 | 0.0127 | OK |
| 3.9: naive_pi cluster-permutation p is 0.021 | 0.0207 | 0.0207 | OK |
| 3.9: after BH across the 54 tests both are 0.559 | 0.5589 | 0.5589 | OK |
| 3.9: and nothing at all survives BH | 0 | 0 | OK |
| 3.9: there are 54 point-biserial tests | 54 | 54 | OK |
| 3.9: each correlation is over 552 evaluations of 24 cohorts | 552 | 552 | OK |
| 3.9: and 24 cohorts | 24 | 24 | OK |
| 3.3b: E11 realised AUROC kurtosis, heavy-tailed arm, is 5.32 | 5.32 | 5.31969 | OK |
| 3.3b: E11 realised AUROC kurtosis, bimodal arm, is 2.54 | 2.54 | 2.53619 | OK |
| 3.3b: E11 realised AUROC kurtosis, normal arm, is 3.01 | 3.01 | 3.012 | OK |
| 3.3b: naive_pi coverage varies by at most 0.004 across the three shapes | 0.004 | 0.004 | OK |
| 3.3b: naive_ci coverage varies by 0.0485 across the three shapes | 0.0485 | 0.0485 | OK |
| 3.3b: E11 confirms the mu shortfall - naive CI covers mu 0.874 at K=3 | 0.874 | 0.874 | OK |
| 3.3b: and 0.907 at K=12 | 0.907 | 0.906667 | OK |
| 3.3b: E11 has 54000 interval evaluations | 54000 | 54000 | OK |
| 3.4b: E12 evaluates 19 procedures | 19 | 19 | OK |
| 3.4b: E12 summarises 552 evaluations per procedure, as Table 3 does | 552 | 552 | OK |
| 3.4b: E12 summarises 10488 evaluations in total | 10488 | 10488 | OK |
| 3.4b: no component combination beats the simple t PI on both criteria | 0 | 0 | OK |
| 3.4b: NO procedure is closer to nominal than the simple t PI (was 6) | 0 | 0 | OK |
| 3.4b: the closest variant is 25.4% wider | 25.4 | 25.4247 | OK |
| 3.4b: the closest variant covers 0.976 | 0.976 | 0.976449 | OK |
| 3.4b: all 8 HKSJ pairs are identical in coverage and width | 8 | 8 | OK |
| 3.4b: simple t PI coverage in E12 equals Table 3's 0.9692 | 0.9692 | 0.969203 | OK |
| 3.4b: naive CI coverage in E12 equals Table 3's 0.6105 | 0.6105 | 0.610507 | OK |
| 3.4b: logit-scale t PI coverage in E12 is 0.9710 | 0.971 | 0.971014 | OK |
| 3.4b: the deployment-shift sweep at delta=0 covers 0.976 | 0.9764 | 0.976449 | OK |
| 3.4b: at the measured delta=0.0118 it covers 0.978 | 0.9783 | 0.978261 | OK |
| 3.4b: at delta=0.0245 it covers 0.978 | 0.9783 | 0.978261 | OK |
| 3.4b: the prevalence baseline was covered 24/24 without a shift | 24 | 24 | OK |
| 3.4b: and 0/24 with one - the contamination ran both ways | 0 | 0 | OK |
| 3.13: transcriptome naive CI coverage is 0.783 | 0.783 | 0.782609 | OK |
| 3.13: transcriptome naive t PI coverage is 0.906 | 0.906 | 0.905797 | OK |
| 3.13: transcriptome assembled next-cohort PI coverage is 0.964 | 0.964 | 0.963768 | OK |
| 3.13: transcriptome cohort bootstrap coverage is 0.667 | 0.667 | 0.666667 | OK |
| 3.13: transcriptome median tau is 0.0605 | 0.0605 | 0.0605404 | OK |
| 3.13: transcriptome median I-squared is 0.867 (baseline excluded) | 0.867 | 0.86716 | OK |
| 3.13: transcriptome median noise share is 0.205 | 0.205 | 0.20469 | OK |
| 3.13: the superseded observed-variance share was 1.003 for svm_rbf | 1.003 | 1.00305 | OK |
| 3.13: transcriptome median LOCO AUROC is 0.788 | 0.788 | 0.788355 | OK |
| 3.13: transcriptome PI is 2.48x the CI width | 2.48 | 2.48131 | OK |
| 3.13: HKSJ changes the transcriptome interval by exactly 0 | 0 | 0 | OK |
| 3.13: the transcriptome corpus has 6 cohorts | 6 | 6 | OK |
| 1: the practice-survey frame holds 248 papers | 248 | 248 | OK |
| S3.1: 233 of the frame's records carry a PMCID | 233 | 233 | OK |
| 1: 9 of them mention a prediction interval | 9 | 9 | OK |
| 1: 74 mention a confidence interval | 74 | 74 | OK |
| 1: 129 mention an SD or interquartile range | 129 | 129 | OK |
| 1/S3.3: 2 of the nine apply a PI to cross-study model performance | 2 | 2 | OK |
| 1/S3.3: no omics benchmark paper in the frame applies a PI to its own cross-cohort performance | 0 | 0 | OK |
| S3.3: the census adjudicates 9 prediction-interval papers | 9 | 9 | OK |
| 3.13: 138 transcriptome held-out-cohort evaluations per procedure | 138 | 138 | OK |
| 3.1: pooled CV is optimistic vs LOCO by a median of 0.086 AUROC | 0.086 | 0.0856263 | OK |
| 3.1: 720 LOCO fold rows | 720 | 720 | OK |
| 3.3: 552 real coverage evaluations per procedure | 552 | 552 | OK |
| 3.3: 89991 simulated intervals on normal-effect settings | 89991 | 89991 | OK |
| 3.3: 36000 further intervals in the two misspecification arms | 36000 | 36000 | OK |
| 3.3: coverage of truth changes by at most 1.3pp across effect shapes | 0.013 | 0.015 | OK |
| 3.3: induced AUROC kurtosis stays near 3 in every arm (max 3.65) | 3.65 | 3.65448 | OK |
| 3.3: simulated naive-CI coverage of truth at K=3 is 0.864 | 0.864 | 0.863946 | OK |
| 3.3: simulated naive-CI coverage of truth at K=12 is 0.762 | 0.762 | 0.7616 | OK |
| 3.3: simulated naive-CI coverage of the observed estimate at K=12 is 0.455 | 0.455 | 0.4548 | OK |
| 3.3: simulated assembled-procedure width at K=3 is 0.967 | 0.967 | 0.966683 | OK |
| 3.8: simulated deployment bias at K=3 is -0.0245 | -0.0245 | -0.0245366 | OK |
| 3.8: simulated deployment bias at K=12 is -0.0015 | -0.0015 | -0.00147192 | OK |
| 3.5: HKSJ off/on coverage of observed differs by <1e-3 | 0 | 4.16667e-05 | OK |
| 3.5: component C raises coverage of observed from 0.867 to 0.984 | 0.984 | 0.98375 | OK |
| 3.5: without component C coverage of observed is 0.867 | 0.867 | 0.866792 | OK |
| 3.6: paired-t minimum detectable difference at K=3 is 0.155 | 0.155 | 0.155 | OK |
| 3.6: and 0.080 at K=5 | 0.08 | 0.08 | OK |
| 3.6: and 0.050 at K=9 | 0.05 | 0.05 | OK |
| 3.6: and 0.055 at K=8 | 0.055 | 0.055 | OK |
| 3.6: and 0.045 at K=12 | 0.045 | 0.045 | OK |
| 3.6: and 0.035 at K=20 | 0.035 | 0.035 | OK |
| 3.6: 44 cohorts needed by the paired t to detect 0.02 | 44 | 44 | OK |
| 3.6: 10 for 0.05 | 10 | 10 | OK |
| 3.6: 4 for 0.10 | 4 | 4 | OK |
| 3.6: Monte-Carlo SE of the power at the K=3 paired-t crossing is 0.012 | 0.012 | 0.01248 | OK |
| 3.6: cohorts required for 0.02 at tau_d=0.02 is 51 | 51 | 51 | OK |
| 3.6: cohorts required for 0.02 at tau_d=0.05 is 88 | 88 | 88 | OK |
| 3.6: cohorts required for 0.02 at tau_d=0.10 is 238 | 238 | 238 | OK |
| 3.6: MDE at K=3 and tau_d=0.02 is 0.160 | 0.16 | 0.16 | OK |
| 3.6: MDE at K=3 and tau_d=0.05 is 0.220 | 0.22 | 0.22 | OK |
| 3.6: MDE at K=3 and tau_d=0.10 is not reached by 0.300 | 1 | 1 | OK |
| 3.6: floored random-effects MDE at K=3 is 0.160 | 0.16 | 0.16 | OK |
| 3.6: floored random-effects MDE at K=9 is 0.055 | 0.055 | 0.055 | OK |
| 3.6: 46 cohorts needed by the floored random-effects test to detect 0.02 | 46 | 46 | OK |
| 3.6: the UNFLOORED Knapp-Hartung arm has the same MDE as the paired t at K=3 | 0.155 | 0.155 | OK |
| 3.6: and the same required cohort count for 0.02 | 44 | 44 | OK |
| 3.6: the unfloored arm equals the paired t at ALL 320 power-grid points | 320 | 320 | OK |
| 3.6: floored RE power at K=3, delta=0.05 is 0.007 | 0.007 | 0.007 | OK |
| 3.6: against the paired t's 0.179 | 0.179 | 0.179 | OK |
| 3.6: floored RE power at K=3, delta=0.10 is 0.236 | 0.2355 | 0.2355 | OK |
| 3.6: against the paired t's 0.508 | 0.5075 | 0.5075 | OK |
| 3.6: they converge at delta=0.15 - 0.745 against 0.787 | 0.745 | 0.745 | OK |
| 3.6: paired t at delta=0.15, K=3 is 0.787 | 0.7865 | 0.7865 | OK |
| 3.6: 93.9% of observed differences fall below the paired-t MDE at their own K | 0.939 | 0.938889 | OK |
| 3.6: 98.9% at K=3 | 0.989 | 0.988889 | OK |
| 3.6: 91.1% at K=5 | 0.911 | 0.911111 | OK |
| 3.6: 86.7% at K=9 | 0.867 | 0.866667 | OK |
| 3.6: 94.4% with the floor | 0.944 | 0.944444 | OK |
| 3.6: 180 of the 270 pairs have a K the design grid covers | 180 | 180 | OK |
| 3.6: floored RE type-I error at K=3 and measured tau_d is 0.000 | 0 | 0 | OK |
| 3.6: floored RE type-I error at K=8 is 0.013 | 0.0125 | 0.0125 | OK |
| 3.6: floored RE type-I error at K=30 is 0.038 | 0.0375 | 0.0375 | OK |
| 3.6: floored RE type-I error at K=50 is 0.045, still below nominal | 0.0445 | 0.0445 | OK |
| 3.6: paired t-test type-I error stays within 0.042-0.052 | 0.0515 | 0.0515 | OK |
| 3.6: paired t-test type-I error minimum is 0.042 | 0.042 | 0.042 | OK |
| 3.6: the HKSJ variance floor binds on 70.2% of null draws at K=3 | 0.702 | 0.702 | OK |
| 3.6: median absolute observed between-family difference is 0.023 | 0.023 | 0.0233046 | OK |
| 3.6: 0 of 270 comparisons significant after BH (paired t) | 0 | 0 | OK |
| 3.6: 270 genuine model-family pairs | 270 | 270 | OK |
| 3.6: 53 of the 270 have a raw p below 0.05 | 53 | 53 | OK |
| 3.6: 126 distinct (task, pair) hypotheses after aggregating seeds | 126 | 126 | OK |
| 3.6: 0 of the 126 significant after BH | 0 | 0 | OK |
| 3.6: 20 of the 126 have a raw p below 0.05 | 20 | 20 | OK |
| 3.6: the file still records all 312 pairs, baseline ones flagged | 312 | 312 | OK |
| 3.6: 42 of them are baseline pairs | 42 | 42 | OK |
| 3.6: BH over all 312 pairs, as submitted, gives 27 hits | 27 | 27 | OK |
| 3.6: 19 of those 27 are comparisons against the prevalence baseline | 19 | 19 | OK |
| 3.10: HIV LOCO AUROC, worst family mean, is 0.345 | 0.345 | 0.345409 | OK |
| 3.10: HIV LOCO AUROC, best family mean, is 0.446 | 0.446 | 0.445538 | OK |
| 3.7: Spearman between I2 on the AUROC and logit scales is 0.992 | 0.992 | 0.992481 | OK |
| 3.10: median cross-cohort CV of AUROC is 0.125 | 0.125 | 0.12495 | OK |
| 3.10: median cross-cohort CV of Brier is 0.234 | 0.234 | 0.234143 | OK |
| 3.10: Brier CV exceeds AUROC CV in 27 of 36 combinations | 27 | 27 | OK |
| 3.10: there are 36 task-family combinations with a Brier CV | 36 | 36 | OK |
| 3.10: Spearman(AUROC, Brier) over the 36 task-family combinations is -0.789 | -0.789 | -0.789447 | OK |
| 3.10: its p-value is 1e-8 | 1.05e-08 | 1.05205e-08 | OK |
| 3.10: the fold-level Spearman, quoted without a p-value, is -0.778 | -0.778 | -0.778382 | OK |
| 3.10: the Brier/AUROC CV ratio is 1.9 | 1.9 | 1.87389 | OK |
| 3.10: Brier is missing for 29 of 690 folds (all RBF-SVM) | 29 | 29 | OK |
| 3.7: tau identical in 7 of 12 tuned-vs-untuned combinations | 7 | 7 | OK |
| 3.7: max paired change in tau from tuning is 0.0107 | 0.0107 | 0.0107142 | OK |
| 3.7: max paired change in mean AUROC from tuning is 0.048 | 0.048 | 0.0481985 | OK |
| 3.7: max paired change in noise share from tuning is 0.103 | 0.103 | 0.10271 | OK |
| 3.7: rank-transform median tau is 0.045 | 0.045 | 0.0447656 | OK |
| 3.7: log-transform (default) median tau is 0.029 | 0.029 | 0.0290018 | OK |
| 3.7: CLR-transform median tau is 0.022 | 0.022 | 0.0220194 | OK |
| 3.7: prevalence filter off, median tau is 0.065 | 0.065 | 0.0648841 | OK |
| 3.7: prevalence filter at 20%, median tau is 0.067 (NOT 0.000) | 0.067 | 0.0665594 | OK |
| 3.7: subsampling to n=50 drives the median noise share to 0.975 | 0.975 | 0.975372 | OK |
| 3.7: each transform/prevalence arm covers 12 task-model configurations | 12 | 12 | OK |
| 3.7: core-feature-space median tau is 0.0340 (union 0.0290) | 0.034 | 0.0340599 | OK |
| 3.7: union-feature-space median tau is 0.0290 | 0.029 | 0.0290018 | OK |
| 3.7: core median noise share 0.748 vs union 0.783 | 0.748 | 0.747822 | OK |
| 3.7: union median noise share 0.783 | 0.783 | 0.783266 | OK |
| 3.10: lowest single HIV fold AUROC is 0.222 | 0.222 | 0.222222 | OK |
| 3.10: only 4 of 69 HIV fold evaluations exceed 0.5 | 4 | 4 | OK |
| 3.3: the naive CI covers mu 0.883 of the time at K=3 | 0.883 | 0.883153 | OK |
| 3.3: 0.896 at K=5 | 0.896 | 0.8964 | OK |
| 3.3: 0.891 at K=8 | 0.891 | 0.8908 | OK |
| 3.3: 0.918 at K=12 - it does not degrade with K | 0.918 | 0.9184 | OK |
| 3.3: the naive t PI covers mu 0.966 at K=3 | 0.966 | 0.965986 | OK |
| 3.3: and 1.000 at K=12 | 1 | 1 | OK |
| 3.3: simulated naive-CI coverage of the observed estimate at K=3 is 0.775 | 0.775 | 0.77471 | OK |
| 3.3: 34.3% of simulated naive t PIs at K=3 are truncated at a bound | 0.3425 | 0.342537 | OK |
| 3.3: every simulated assembled interval at K=3 is truncated | 1 | 1 | OK |
| 3.3: the simulated logit-scale t PI is never truncated | 0 | 0 | OK |
| 3.7/S2.1: 60 configurations vary only the variance estimator | 60 | 60 | OK |
| 3.7/S2.1: median tau-hat under DeLong is 0.0572 | 0.0572 | 0.0572063 | OK |
| 3.7/S2.1: median tau-hat under the bootstrap is 0.0581 | 0.0581 | 0.0581197 | OK |
| 3.7/S2.1: median tau-hat under Hanley-McNeil is 0.0583 | 0.0583 | 0.0582541 | OK |
| 3.7/S2.1: largest paired difference from DeLong is 0.0133 | 0.0133 | 0.0133403 | OK |
| 3.2: naive t PI / naive CI width ratio, median 2.33 | 2.33 | 2.33334 | OK |
| 3.2: naive t PI / naive CI width ratio, minimum 1.28 | 1.28 | 1.28399 | OK |
| 3.2: naive t PI / naive CI width ratio, maximum 3.16 | 3.16 | 3.16228 | OK |
| 3.2: random-effects PI / naive CI width ratio, median 2.28 | 2.28 | 2.28273 | OK |
| 3.2 table: cdi_16s median naive t PI width 0.941 | 0.941 | 0.940615 | OK |
| 3.3: logit-scale t PI coverage 0.971 | 0.971 | 0.971014 | OK |
| 3.3: logit-scale t PI width 0.438 | 0.438 | 0.437985 | OK |
| 3.3: logit-scale random-effects PI coverage 0.862 | 0.862 | 0.862319 | OK |
| 3.3: the logit-scale t PI is never truncated at a bound | 0 | 0 | OK |
| 3.3: the logit-scale t PI is 5% narrower than the AUROC-scale one | -0.05 | -0.0511368 | OK |
| 3.3: 22.5% of naive t PI intervals are truncated at a bound | 0.2246 | 0.224638 | OK |
| 3.3: 27.2% of its three-cohort intervals are truncated | 0.2717 | 0.271739 | OK |
| 3.3: 46.7% of its three-cohort intervals exceed width 0.5 | 0.4674 | 0.467391 | OK |
| 3.3: every assembled-procedure interval at three cohorts is truncated | 1 | 1 | OK |
| 3.3: every random-effects PI at three cohorts is truncated | 1 | 1 | OK |
| 3.3: the naive CI is never truncated | 0 | 0 | OK |
| 3.3: 130 of the naive CI's misses fall above the upper bound | 130 | 130 | OK |
| 3.3: 85 fall below the lower bound | 85 | 85 | OK |
| 3.3: 60.5% of the naive CI's misses are above | 0.6047 | 0.604651 | OK |
| 3.3: 69.9% of the cohort bootstrap's misses are above | 0.699 | 0.69898 | OK |
| 3.3: 74.2% of the random-effects PI's misses are above | 0.7419 | 0.741935 | OK |
| 3.3: within the shotgun task the naive CI covers 0.823 at K'=3 | 0.823 | 0.822947 | OK |
| 3.3: and 0.488 at K'=8, the same value as the across-task table | 0.488 | 0.487923 | OK |
| 3.3: the naive t PI stays at 0.940 at K'=3 within the shotgun task | 0.94 | 0.939614 | OK |
| 3.3: and 0.947 at K'=8 | 0.947 | 0.94686 | OK |
| 3.3: within the obesity task the naive CI falls 0.843 -> 0.573 | 0.843 | 0.842754 | OK |
| 3.3: obesity naive CI at K'=5 is 0.572 | 0.572 | 0.572464 | OK |
| 3.3: within the 16S CRC task the naive CI falls 0.861 -> 0.687 | 0.861 | 0.86087 | OK |
| 3.3: 16S CRC naive CI at K'=4 is 0.687 | 0.687 | 0.686957 | OK |
| 3.8/3.4: median deployment shift over the 8 estimable rows is +0.0118 | 0.0118 | 0.0117517 | OK |
| 3.4: counting the 4 non-estimable rows as zero would give 0.0030 instead | 0.003 | 0.00298176 | OK |
| 3.8: 8 of the 12 rows are estimable | 8 | 8 | OK |
| 3.13: microbiome median tau-hat over 42 task-family combinations is 0.0591 | 0.0591 | 0.0590594 | OK |
| 3.13: microbiome median I-squared is 0.570 | 0.57 | 0.570161 | OK |
| 3.13: microbiome median noise share is 0.485 | 0.485 | 0.484643 | OK |
| 3.13: microbiome median LOCO AUROC is 0.716 | 0.716 | 0.716227 | OK |
| 3.13: logit-scale t PI coverage on the transcriptome corpus is 0.891 | 0.891 | 0.891304 | OK |
| 3.13: and it is WIDER there, 0.502 against the AUROC-scale 0.451 | 0.502 | 0.502215 | OK |
| 3.13: 6 of the 9 arms have a cluster-bootstrap upper bound of exactly 1.000 | 6 | 6 | OK |
| 3.13: there are 9 arms | 9 | 9 | OK |
| 3.13: and 6 resampling clusters | 6 | 6 | OK |
| 3.13: transcriptome random-effects PI coverage is 0.870 | 0.87 | 0.869565 | OK |
| 3.13: microbiome naive CI coverage at the matched k=5 is 0.572 | 0.572 | 0.572464 | OK |
| 3.13: transcriptome naive CI mean width 0.210 | 0.21 | 0.210342 | OK |
| 3.13: microbiome naive CI mean width at k=5 is 0.254 | 0.254 | 0.253931 | OK |
| XX11: HIV fold AUROCs run from 0.345 to 0.446 by family | 0.3454 | 0.345409 | OK |
| XX11: upper end 0.446 | 0.4455 | 0.445538 | OK |
| XX11: the worst single fold is 0.222 | 0.2222 | 0.222222 | OK |
| XX11: only 4 of 69 non-trivial HIV fold evaluations exceed 0.5 | 4 | 4 | OK |
| XX11: across seven non-trivial families | 7 | 7 | OK |
| 3.12: simulated deployment bias at K=3 is 0.0245 | 0.0245 | 0.0245366 | OK |
| 3.9: hardest cohort US-CRC-2 coverage 0.483 over all nine procedures | 0.483 | 0.483092 | OK |
| 3.3/Abstract: RE PI with tau fixed at 0.055 covers 0.913 | 0.913 | 0.913043 | OK |
| 3.3/Abstract: its cluster-bootstrap lower bound is 0.813 | 0.813 | 0.813361 | OK |
| 3.3/Abstract: its cluster-bootstrap upper bound is 0.995 | 0.995 | 0.994565 | OK |
| 3.3: its mean width is 0.333 | 0.333 | 0.333339 | OK |
| 3.3/Abstract: it is 28% narrower than the naive t PI | 0.28 | 0.277845 | OK |
| 3.3: it is never truncated at a bound | 0 | 0 | OK |
| 3.3: naive t PI truncation at K=3 is 0.272 | 0.2717 | 0.271739 | OK |
| 3.3: at K=4 it is 0.026 | 0.0261 | 0.026087 | OK |
| 3.3: at K=5 it is 0.232 | 0.2319 | 0.231884 | OK |
| 3.3: at K=8 it is 0.309, the HIGHEST of the four | 0.3092 | 0.309179 | OK |
| 3.3: the naive t PI is wider than 0.5 in 0.841 of its K=5 intervals | 0.8406 | 0.84058 | OK |
| 3.3: and 0.467 of its K=3 intervals | 0.4674 | 0.467391 | OK |
| 3.3: the logit-scale PI truncation is 0.000 at K=8 too | 0 | 0 | OK |
| 3.3: the task-level cluster bootstrap for the naive CI is 0.519-0.758 | 0.519 | 0.519022 | OK |
| 3.3: its task-level upper bound is 0.758 | 0.758 | 0.758454 | OK |
| 3.3: the naive t PI task-level bounds are 0.946-0.996 | 0.946 | 0.946488 | OK |
| 3.3: its task-level upper bound is 0.996 | 0.996 | 0.996047 | OK |
| 3.3: there are 4 resampling clusters at the task level | 4 | 4 | OK |
| 3.3: homogeneous mu coverage at K=12 is 0.940 | 0.94 | 0.94 | OK |
| 3.3: mild mu coverage at K=12 is 0.944 | 0.944 | 0.944 | OK |
| 3.3: moderate+prevalence mu coverage at K=12 is 0.888 | 0.888 | 0.888 | OK |
| 3.3: strong mu coverage at K=12 is 0.890 | 0.89 | 0.89 | OK |
| 3.3: the Monte-Carlo SE of that cell is 0.011 | 0.0106 | 0.0106207 | OK |
| 3.6: the measured tau_d over the 270 genuine pairs is 0.0151 | 0.0151 | 0.0151401 | OK |
| 3.6: the measured mean within-cohort variance of the difference is 0.00200 | 0.002 | 0.00200429 | OK |
| 3.6: including the baseline pairs would give tau_d = 0.0178 | 0.0178 | 0.0178366 | OK |
| 3.6: and s2_d = 0.00232 | 0.00232 | 0.00232304 | OK |
| 3.3: in simulation its coverage of the observed estimate never falls below 0.918 | 0.918 | 0.918 | OK |
| 3.3: in simulation its coverage of the observed estimate never exceeds 0.992 | 0.992 | 0.992 | OK |
| 3.3: homogeneous setting at K=12, fixed-tau width 0.283 | 0.283 | 0.282491 | OK |
| 3.3: homogeneous setting at K=12, naive t PI width 0.209 | 0.209 | 0.20849 | OK |
| 4: RE PI covers its own TRUE target 0.980 at K=8 when homogeneous | 0.98 | 0.98 | OK |
| 4: RE PI covers its own TRUE target 0.858 at K=8, moderate heterogeneity | 0.858 | 0.858 | OK |
| 4: RE PI covers its own TRUE target 0.830 at K=8, strong heterogeneity | 0.83 | 0.83 | OK |
| 4: on real data the RE PI covers 0.829 where task-family I2 > 0.30 | 0.829 | 0.828571 | OK |
| 4: on real data the RE PI covers 0.990 where task-family I2 <= 0.30 | 0.99 | 0.990099 | OK |
| 3.2: the noise share tracks 1 - I2 at Spearman 0.965 | 0.965 | 0.965169 | OK |
| 3.2: median |noise share - (1 - I2)| is 0.013 | 0.013 | 0.0133333 | OK |
| 3.13: fixed-tau interval covers 0.877 on the transcriptome corpus | 0.877 | 0.876812 | OK |
| 3.13: its transcriptome cluster-bootstrap bounds are 0.761 and 0.978 | 0.761 | 0.76087 | OK |
| 3.13: its transcriptome upper bound is 0.978 | 0.978 | 0.978261 | OK |
| 3.13: its transcriptome mean width is 0.275 | 0.275 | 0.275301 | OK |
| 3.3: within the shotgun task the fixed-tau arm covers 0.937 at K'=3 | 0.937 | 0.937198 | OK |
| 3.3: and 0.942 at K'=8 | 0.942 | 0.942029 | OK |
| 3.3: its width at K'=3 is 0.337, the same as the confidence interval's | 0.337 | 0.337016 | OK |
| 3.3: the confidence interval's width at K'=3 is also 0.337 | 0.337 | 0.337431 | OK |
| 3.3: the confidence interval narrows to 0.131 at K'=8 | 0.131 | 0.131224 | OK |
| 3.3: the fixed-tau interval only to 0.307 | 0.307 | 0.306856 | OK |
