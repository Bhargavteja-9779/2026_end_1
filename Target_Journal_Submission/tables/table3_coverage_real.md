**Table 3. Coverage of the realised next-cohort AUROC on real benchmarks under the nested cohort hold-out design (nominal 95%). The confidence interval is a cluster bootstrap resampling held-out cohorts, because the repeated evaluations of one cohort across model families and seeds are not independent.**

| Procedure                                   | Target   |   Evaluations |   Held-out cohorts |   Coverage | 95% cluster bootstrap CI   |   Mean width |   Median width |
|:--------------------------------------------|:---------|--------------:|-------------------:|-----------:|:---------------------------|-------------:|---------------:|
| Naive CI for the mean                       | OBSERVED |           552 |                 24 |      0.611 | [0.48, 0.73]               |        0.195 |          0.172 |
| Cohort percentile bootstrap                 | OBSERVED |           552 |                 24 |      0.645 | [0.53, 0.76]               |        0.192 |          0.195 |
| Random-effects PI, logit scale              | TRUE     |           552 |                 24 |      0.862 | [0.75, 0.95]               |        0.417 |          0.373 |
| Random-effects PI                           | TRUE     |           552 |                 24 |      0.888 | [0.80, 0.96]               |        0.437 |          0.376 |
| Random-effects PI (HKSJ)                    | TRUE     |           552 |                 24 |      0.888 | [0.80, 0.96]               |        0.437 |          0.376 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     | OBSERVED |           552 |                 24 |      0.913 | [0.81, 0.99]               |        0.333 |          0.328 |
| Naive t prediction interval                 | OBSERVED |           552 |                 24 |      0.969 | [0.92, 1.00]               |        0.462 |          0.435 |
| Naive t PI, logit scale                     | OBSERVED |           552 |                 24 |      0.971 | [0.94, 0.99]               |        0.438 |          0.421 |
| Next-cohort PI (assembled; not recommended) | OBSERVED |           552 |                 24 |      0.976 | [0.93, 1.00]               |        0.589 |          0.526 |
