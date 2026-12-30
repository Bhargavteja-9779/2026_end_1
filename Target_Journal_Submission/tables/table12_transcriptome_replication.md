**Table 12. The coverage comparison of Table 3, repeated on six whole-blood tuberculosis microarray cohorts (GPL10558, 47231 probes, n = 157-300, four countries; 138 evaluations). Dense continuous expression replaces sparse compositional counts and country replaces sequencing protocol as the reason cohorts differ. The ordering of the four next-cohort procedures is unchanged and the confidence interval again under-covers, but the two weakest procedures exchange places: the cohort bootstrap is worst here and second-worst on the microbiome corpus. The random-effects interval is again identical with and without HKSJ. The finding is a property of multi-cohort evaluation, not of 16S data.**

| Procedure                                   | Target   | Coverage (95% cluster CI)   |   Mean width |
|:--------------------------------------------|:---------|:----------------------------|-------------:|
| Next-cohort PI (assembled; not recommended) | observed | 0.964 (0.906-1.000)         |        0.493 |
| Naive t prediction interval                 | observed | 0.906 (0.804-1.000)         |        0.451 |
| Random-effects PI, logit scale              | true     | 0.891 (0.717-1.000)         |        0.524 |
| Naive t PI, logit scale                     | observed | 0.891 (0.717-1.000)         |        0.502 |
| RE PI, tau fixed at 0.055 (van Leeuwen)     | observed | 0.877 (0.761-0.978)         |        0.275 |
| Random-effects PI                           | true     | 0.870 (0.696-1.000)         |        0.462 |
| Random-effects PI (HKSJ)                    | true     | 0.870 (0.696-1.000)         |        0.462 |
| Naive CI for the mean                       | observed | 0.783 (0.601-0.920)         |        0.210 |
| Empirical quantiles of the K estimates      | observed | 0.667 (0.449-0.870)         |        0.208 |
