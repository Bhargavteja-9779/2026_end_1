# Claim-evidence audit

Every quantitative claim in the manuscript, recomputed from the result files. A claim that cannot be recomputed, or that disagrees with the recomputation, must be corrected in the manuscript — not here.

- claims checked: **94**
- agreeing with the results: **94**
- disagreeing: **0**

| claim | in manuscript | recomputed | |
|---|---|---|---|
| Abstract/3.3: naive CI covers the next cohort 61.1% | 0.611 | 0.610507 | OK |
| Abstract/3.3: naive CI cluster-bootstrap lower bound 0.482 | 0.482 | 0.4819 | OK |
| Abstract/3.3: naive CI cluster-bootstrap upper bound 0.734 | 0.734 | 0.7337 | OK |
| 3.3: naive t PI cluster-bootstrap lower bound 0.920 | 0.92 | 0.9203 | OK |
| 3.4: assembled procedure cluster-bootstrap lower bound 0.935 | 0.935 | 0.9348 | OK |
| 3.3: the 552 evaluations come from 24 held-out cohorts | 24 | 24 | OK |
| 3.3: naive CI coverage at k=3 is 0.848 | 0.848 | 0.847826 | OK |
| 3.3: naive CI coverage at k=8 is 0.488 | 0.488 | 0.487923 | OK |
| 3.3: bootstrap coverage 0.645 | 0.645 | 0.644928 | OK |
| 3.3: random-effects PI coverage 0.888 | 0.888 | 0.887681 | OK |
| 3.3: naive t PI coverage 0.969 | 0.969 | 0.969203 | OK |
| 3.3/3.4: assembled procedure coverage 0.976 | 0.976 | 0.976449 | OK |
| 3.4: naive t PI width 0.462 | 0.462 | 0.46159 | OK |
| 3.4: assembled procedure width 0.589 | 0.589 | 0.588745 | OK |
| 3.4: assembled procedure is 27% wider than the naive t PI | 0.27 | 0.275473 | OK |
| 3.5/3.3: HKSJ changes the real-data PI width by exactly 0 | 0 | 0 | OK |
| 3.2: noise share minimum across task-model combos is 0.094 | 0.094 | 0.0939 | OK |
| 3.2: noise share maximum is 1.000 | 1 | 1 | OK |
| 3.2: 14 of 42 task-model combos have tau-hat = 0 | 14 | 14 | OK |
| 3.2: there are 42 task-model combinations | 42 | 42 | OK |
| 3.2: median PI/CI width ratio 2.29 | 2.29 | 2.28507 | OK |
| 3.2: PI/CI width ratio minimum 1.12 | 1.12 | 1.12044 | OK |
| 3.2: PI/CI width ratio maximum 3.49 | 3.49 | 3.4914 | OK |
| 3.2 table: cdi_16s median tau 0.146 | 0.146 | 0.14592 | OK |
| 3.2 table: cdi_16s median I2 0.886 | 0.886 | 0.88634 | OK |
| 3.2 table: cdi_16s median noise share 0.108 | 0.108 | 0.108 | OK |
| 3.2 table: ob_16s median I2 0.858 | 0.858 | 0.8577 | OK |
| 3.2 table: wirbel median noise share 0.437 | 0.437 | 0.4368 | OK |
| 3.2 table: crc_16s median noise share 1.000 | 1 | 1 | OK |
| 3.9: ncpi coverage-vs-Bray-Curtis correlation is -0.309 | -0.309 | -0.3091 | OK |
| 3.9: naive_pi coverage-vs-Bray-Curtis correlation is -0.266 | -0.266 | -0.2657 | OK |
| 3.3b: E11 realised AUROC kurtosis, heavy-tailed arm, is 5.32 | 5.32 | 5.3197 | OK |
| 3.3b: E11 realised AUROC kurtosis, bimodal arm, is 2.54 | 2.54 | 2.5362 | OK |
| 3.3b: E11 realised AUROC kurtosis, normal arm, is 3.01 | 3.01 | 3.012 | OK |
| 3.3b: naive_pi coverage varies by at most 0.004 across the three shapes | 0.004 | 0.004 | OK |
| 3.3b: naive_ci coverage varies by 0.0485 across the three shapes | 0.0485 | 0.0485 | OK |
| 3.3b: E11 has 36000 interval evaluations | 36000 | 36000 | OK |
| 3.4b: E12 evaluates 18 procedures | 18 | 18 | OK |
| 3.4b: E12 has 10368 evaluations over 24 held-out cohorts | 10368 | 10368 | OK |
| 3.4b: no component combination beats the simple t PI on both criteria | 0 | 0 | OK |
| 3.4b: six variants are closer to nominal than the simple t PI | 6 | 6 | OK |
| 3.4b: the closest variant is 43% wider | 43 | 42.5588 | OK |
| 3.4b: simple t PI coverage in E12 is 0.9705 | 0.9705 | 0.970486 | OK |
| 3.4b: naive CI coverage in E12 is 0.6267 | 0.6267 | 0.626736 | OK |
| 3.1: pooled CV is optimistic vs LOCO by a median of 0.086 AUROC | 0.086 | 0.0856 | OK |
| 3.1: 720 LOCO fold rows | 720 | 720 | OK |
| 3.3: 552 real coverage evaluations per procedure | 552 | 552 | OK |
| 3.3: 59994 simulated intervals on normal-effect settings | 59994 | 59994 | OK |
| 3.3: 24000 further intervals in the two misspecification arms | 24000 | 24000 | OK |
| 3.3: coverage of truth changes by at most 1.3pp across effect shapes | 0.013 | 0.015 | OK |
| 3.3: induced AUROC kurtosis stays near 3 in every arm (max 3.65) | 3.65 | 3.65462 | OK |
| 3.3: simulated naive-CI coverage of truth at K=3 is 0.864 | 0.864 | 0.863946 | OK |
| 3.3: simulated naive-CI coverage of truth at K=12 is 0.762 | 0.762 | 0.7616 | OK |
| 3.3: simulated naive-CI coverage of the observed estimate at K=12 is 0.455 | 0.455 | 0.4548 | OK |
| 3.3: simulated assembled-procedure width at K=3 is 0.967 | 0.967 | 0.966682 | OK |
| 3.8: simulated deployment bias at K=3 is -0.0245 | -0.0245 | -0.0245361 | OK |
| 3.8: simulated deployment bias at K=12 is -0.0015 | -0.0015 | -0.00147156 | OK |
| 3.5: HKSJ off/on coverage of observed differs by <1e-3 | 0 | 4.16667e-05 | OK |
| 3.5: component C raises coverage of observed from 0.867 to 0.984 | 0.984 | 0.98375 | OK |
| 3.5: without component C coverage of observed is 0.867 | 0.867 | 0.866792 | OK |
| 3.6: minimum detectable difference at K=3 is 0.195 | 0.195 | 0.195 | OK |
| 3.6: minimum detectable difference at K=9 is 0.065 | 0.065 | 0.065 | OK |
| 3.6: 69 cohorts needed to detect a 0.02 AUROC difference | 69 | 69 | OK |
| 3.6: 13 cohorts needed for 0.05 | 13 | 13 | OK |
| 3.6: 6 cohorts needed for 0.10 | 6 | 6 | OK |
| 3.6: 75% of observed differences fall below the MDE at their own K | 0.75 | 0.75 | OK |
| 3.6: RE test type-I error at K=3 and measured tau_d is 0.000 | 0 | 0 | OK |
| 3.6: RE test type-I error at K=30 is 0.041 | 0.041 | 0.0405 | OK |
| 3.6: RE test type-I error at K=50 is 0.044, still below nominal | 0.044 | 0.044 | OK |
| 3.6: paired t-test type-I error stays within 0.040-0.052 | 0.052 | 0.052 | OK |
| 3.6: paired t-test type-I error minimum is 0.040 | 0.04 | 0.0395 | OK |
| 3.6: median absolute observed between-family difference is 0.048 | 0.048 | 0.04815 | OK |
| 3.6: 23 of 168 comparisons significant after BH (paired t) | 23 | 23 | OK |
| 3.6: 168 model-family pairs | 168 | 168 | OK |
| 3.10: HIV LOCO AUROC, worst family mean, is 0.345 | 0.345 | 0.345407 | OK |
| 3.10: HIV LOCO AUROC, best family mean, is 0.446 | 0.446 | 0.445533 | OK |
| 3.7: Spearman between I2 on the AUROC and logit scales is 0.992 | 0.992 | 0.992481 | OK |
| 3.10: median cross-cohort CV of AUROC is 0.125 | 0.125 | 0.124953 | OK |
| 3.10: median cross-cohort CV of Brier is 0.234 | 0.234 | 0.234172 | OK |
| 3.10: Brier CV exceeds AUROC CV in 27 of 36 combinations | 27 | 27 | OK |
| 3.10: there are 36 task-family combinations with a Brier CV | 36 | 36 | OK |
| 3.10: Spearman(AUROC, Brier) across folds is -0.778 | -0.778 | -0.778401 | OK |
| 3.10: Brier is missing for 29 of 690 folds (all RBF-SVM) | 29 | 29 | OK |
| 3.7: tau identical in 7 of 12 tuned-vs-untuned combinations | 7 | 7 | OK |
| 3.7: max paired change in tau from tuning is 0.0107 | 0.0107 | 0.0107 | OK |
| 3.7: max paired change in mean AUROC from tuning is 0.048 | 0.048 | 0.0482 | OK |
| 3.7: max paired change in noise share from tuning is 0.103 | 0.103 | 0.1027 | OK |
| 3.7: core-feature-space median tau is 0.0340 (union 0.0141) | 0.034 | 0.03405 | OK |
| 3.7: union-feature-space median tau is 0.0141 | 0.0141 | 0.0141 | OK |
| 3.7: core median noise share 0.748 vs union 0.949 | 0.748 | 0.74785 | OK |
| 3.7: union median noise share 0.949 | 0.949 | 0.9494 | OK |
| 3.10: lowest single HIV fold AUROC is 0.222 | 0.222 | 0.2222 | OK |
| 3.10: only 4 of 69 HIV fold evaluations exceed 0.5 | 4 | 4 | OK |
| 3.9: hardest cohort US-CRC-2 coverage 0.435 | 0.435 | 0.4348 | OK |
