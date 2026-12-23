**Table 3. Coverage of the realised next-cohort AUROC on real benchmarks under the nested cohort hold-out design (nominal 95%).**

| Procedure                   | Target   |   Evaluations |   Coverage | Wilson 95% CI   |   Mean width |   Median width |
|:----------------------------|:---------|--------------:|-----------:|:----------------|-------------:|---------------:|
| Naive CI for the mean       | OBSERVED |           552 |      0.611 | [0.57, 0.65]    |        0.195 |          0.172 |
| Cohort percentile bootstrap | OBSERVED |           552 |      0.645 | [0.60, 0.68]    |        0.192 |          0.195 |
| Random-effects PI (HKSJ)    | TRUE     |           552 |      0.888 | [0.86, 0.91]    |        0.437 |          0.376 |
| Random-effects PI           | TRUE     |           552 |      0.888 | [0.86, 0.91]    |        0.437 |          0.376 |
| Naive t prediction interval | OBSERVED |           552 |      0.969 | [0.95, 0.98]    |        0.462 |          0.435 |
| Next-cohort PI (proposed)   | OBSERVED |           552 |      0.976 | [0.96, 0.99]    |        0.589 |          0.526 |
