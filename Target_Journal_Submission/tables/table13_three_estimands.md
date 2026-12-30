**Table 13. Coverage of all three estimands in simulation, over the five normal-effect settings, nominal 95%. mu is the mean true AUROC over the population of cohorts for a model trained on K-1 cohorts - the quantity a confidence interval for the mean actually targets - estimated within each (setting, K) cell from one fresh-cohort oracle draw per replicate. theta_K+1 is the deployed model's true performance in the next cohort and theta-hat_K+1 is what that cohort would report at its own finite size. 'Truncated at a bound' is the fraction of intervals clipped at 0 or 1, which cannot fail on the clipped side.**

| Procedure                                   |   K |   Coverage of mu |   Coverage of theta_K+1 (true) |   Coverage of theta-hat_K+1 (observed) |   Mean width |   Truncated at a bound |
|:--------------------------------------------|----:|-----------------:|-------------------------------:|---------------------------------------:|-------------:|-----------------------:|
| Cohort percentile bootstrap                 |   3 |            0.587 |                          0.542 |                                  0.440 |        0.104 |                  0.000 |
| Cohort percentile bootstrap                 |   5 |            0.872 |                          0.806 |                                  0.630 |        0.144 |                  0.000 |
| Cohort percentile bootstrap                 |   8 |            0.975 |                          0.924 |                                  0.737 |        0.176 |                  0.000 |
| Cohort percentile bootstrap                 |  12 |            0.998 |                          0.981 |                                  0.832 |        0.203 |                  0.000 |
| Naive CI for the mean                       |   3 |            0.883 |                          0.864 |                                  0.775 |        0.271 |                  0.020 |
| Naive CI for the mean                       |   5 |            0.896 |                          0.823 |                                  0.654 |        0.144 |                  0.000 |
| Naive CI for the mean                       |   8 |            0.891 |                          0.779 |                                  0.510 |        0.099 |                  0.000 |
| Naive CI for the mean                       |  12 |            0.918 |                          0.762 |                                  0.455 |        0.076 |                  0.000 |
| Naive t PI, logit scale                     |   3 |            0.968 |                          0.955 |                                  0.916 |        0.475 |                  0.000 |
| Naive t PI, logit scale                     |   5 |            0.992 |                          0.987 |                                  0.931 |        0.343 |                  0.000 |
| Naive t PI, logit scale                     |   8 |            0.999 |                          0.992 |                                  0.920 |        0.296 |                  0.000 |
| Naive t PI, logit scale                     |  12 |            1.000 |                          0.999 |                                  0.934 |        0.275 |                  0.000 |
| Naive t prediction interval                 |   3 |            0.966 |                          0.956 |                                  0.921 |        0.499 |                  0.343 |
| Naive t prediction interval                 |   5 |            0.992 |                          0.988 |                                  0.938 |        0.350 |                  0.083 |
| Naive t prediction interval                 |   8 |            0.999 |                          0.992 |                                  0.928 |        0.296 |                  0.020 |
| Naive t prediction interval                 |  12 |            1.000 |                          0.999 |                                  0.933 |        0.273 |                  0.001 |
| Next-cohort PI (assembled; not recommended) |   3 |            1.000 |                          1.000 |                                  1.000 |        0.967 |                  1.000 |
| Next-cohort PI (assembled; not recommended) |   5 |            1.000 |                          1.000 |                                  0.987 |        0.425 |                  0.186 |
| Next-cohort PI (assembled; not recommended) |   8 |            1.000 |                          0.998 |                                  0.958 |        0.311 |                  0.027 |
| Next-cohort PI (assembled; not recommended) |  12 |            1.000 |                          0.999 |                                  0.943 |        0.272 |                  0.002 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     |   3 |            0.997 |                          0.988 |                                  0.955 |        0.358 |                  0.001 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     |   5 |            1.000 |                          0.998 |                                  0.973 |        0.329 |                  0.003 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     |   8 |            1.000 |                          0.999 |                                  0.967 |        0.311 |                  0.002 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     |  12 |            1.000 |                          1.000 |                                  0.970 |        0.303 |                  0.001 |
| Random-effects PI                           |   3 |            1.000 |                          1.000 |                                  1.000 |        0.797 |                  0.851 |
| Random-effects PI                           |   5 |            0.967 |                          0.934 |                                  0.818 |        0.247 |                  0.056 |
| Random-effects PI                           |   8 |            0.947 |                          0.888 |                                  0.682 |        0.172 |                  0.004 |
| Random-effects PI                           |  12 |            0.948 |                          0.882 |                                  0.652 |        0.144 |                  0.000 |
| Random-effects PI (HKSJ)                    |   3 |            1.000 |                          1.000 |                                  1.000 |        0.797 |                  0.851 |
| Random-effects PI (HKSJ)                    |   5 |            0.967 |                          0.934 |                                  0.818 |        0.247 |                  0.056 |
| Random-effects PI (HKSJ)                    |   8 |            0.947 |                          0.888 |                                  0.682 |        0.172 |                  0.004 |
| Random-effects PI (HKSJ)                    |  12 |            0.948 |                          0.882 |                                  0.652 |        0.144 |                  0.000 |
| Random-effects PI, logit scale              |   3 |            1.000 |                          1.000 |                                  0.998 |        0.751 |                  0.001 |
| Random-effects PI, logit scale              |   5 |            0.976 |                          0.931 |                                  0.796 |        0.235 |                  0.000 |
| Random-effects PI, logit scale              |   8 |            0.955 |                          0.880 |                                  0.662 |        0.162 |                  0.000 |
| Random-effects PI, logit scale              |  12 |            0.957 |                          0.873 |                                  0.615 |        0.134 |                  0.000 |
