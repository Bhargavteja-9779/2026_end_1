**Table 9. Train-size (deployment) bias of leave-one-cohort-out. LOCO fits on K-1 cohorts; the deployed model fits on all K. delta is the extrapolated one-step gain under a log-linear cohort learning curve, shown with the fitted slope and the measured means at m = K-2 and m = K-1 that it is extrapolated from. Tasks with K < 4 are reported as not estimable rather than given a value.**

| task                         | model                  |   K |   mu_K_minus_2 |   mu_K_minus_1 |   slope |   delta | note               |
|:-----------------------------|:-----------------------|----:|---------------:|---------------:|--------:|--------:|:-------------------|
| Colorectal cancer (16S)      | L2 logistic regression |   5 |          0.663 |          0.694 |   0.105 |   0.023 |                    |
| Colorectal cancer (16S)      | Random forest          |   5 |          0.735 |          0.750 |   0.055 |   0.012 |                    |
| Obesity (16S)                | L2 logistic regression |   6 |          0.622 |          0.643 |   0.093 |   0.017 |                    |
| Obesity (16S)                | Random forest          |   6 |          0.661 |          0.644 |  -0.076 |  -0.014 |                    |
| Crohn's disease (16S)        | L2 logistic regression |   4 |          0.689 |          0.748 |   0.145 |   0.042 |                    |
| Crohn's disease (16S)        | Random forest          |   4 |          0.707 |          0.723 |   0.039 |   0.011 |                    |
| C. difficile infection (16S) | L2 logistic regression |   3 |        nan     |        nan     | nan     |   0.000 | K<4: not estimable |
| C. difficile infection (16S) | Random forest          |   3 |        nan     |        nan     | nan     |   0.000 | K<4: not estimable |
| HIV (16S)                    | L2 logistic regression |   3 |        nan     |        nan     | nan     |   0.000 | K<4: not estimable |
| HIV (16S)                    | Random forest          |   3 |        nan     |        nan     | nan     |   0.000 | K<4: not estimable |
| Colorectal cancer (shotgun)  | L2 logistic regression |   9 |          0.735 |          0.733 |  -0.009 |  -0.001 |                    |
| Colorectal cancer (shotgun)  | Random forest          |   9 |          0.804 |          0.811 |   0.051 |   0.006 |                    |
