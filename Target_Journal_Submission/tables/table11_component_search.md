**Table 11. Every combination of the four components, against the simple t prediction interval and its logit-scale counterpart, on the nested cohort hold-out design (552 evaluations per procedure, 24 held-out cohorts; the prevalence baseline is excluded from every coverage summary here exactly as it is in Table 3, because its zero-width interval at 0.5 is covered by construction). A combination counts as beating the simple interval only if its coverage is closer to nominal AND it is not wider; the rule was fixed before the run. None does. The pairs differing only in the HKSJ switch are identical, as the algebra in section 3.5 requires. 'Target' records which estimand a variant's construction aims at: variants without the sampling-variance switch omit the new cohort's own sampling variance by design and are therefore not calibrated for the measured AUROC this design scores against.**

| Procedure                       | Target   | Coverage (95% cluster CI)   |   Mean width | Beats simple t PI   |
|:--------------------------------|:---------|:----------------------------|-------------:|:--------------------|
| Naive t prediction interval     | observed | 0.969 (0.922-1.000)         |        0.462 | no                  |
| Naive t PI, logit scale         | observed | 0.971 (0.938-0.995)         |        0.438 | no                  |
| variant[hksj]                   | true     | 0.976 (0.935-1.000)         |        0.579 | no                  |
| variant[noise+hksj+s2new]       | observed | 0.976 (0.935-1.000)         |        0.589 | no                  |
| variant[noise+s2new]            | observed | 0.976 (0.935-1.000)         |        0.589 | no                  |
| variant[none]                   | true     | 0.976 (0.935-1.000)         |        0.579 | no                  |
| variant[noise+hksj+s2new+delta] | observed | 0.978 (0.937-1.000)         |        0.585 | no                  |
| variant[noise+s2new+delta]      | observed | 0.978 (0.937-1.000)         |        0.585 | no                  |
| variant[hksj+delta]             | true     | 0.980 (0.940-1.000)         |        0.574 | no                  |
| variant[hksj+s2new]             | observed | 0.980 (0.940-1.000)         |        0.660 | no                  |
| variant[hksj+s2new+delta]       | observed | 0.980 (0.940-1.000)         |        0.653 | no                  |
| variant[delta]                  | true     | 0.980 (0.940-1.000)         |        0.574 | no                  |
| variant[s2new+delta]            | observed | 0.980 (0.940-1.000)         |        0.653 | no                  |
| variant[s2new]                  | observed | 0.980 (0.940-1.000)         |        0.660 | no                  |
| variant[noise+hksj+delta]       | true     | 0.899 (0.806-0.975)         |        0.434 | no                  |
| variant[noise+delta]            | true     | 0.899 (0.806-0.975)         |        0.434 | no                  |
| variant[noise+hksj]             | true     | 0.888 (0.801-0.960)         |        0.437 | no                  |
| variant[noise]                  | true     | 0.888 (0.801-0.960)         |        0.437 | no                  |
| Naive CI for the mean           | observed | 0.611 (0.482-0.730)         |        0.195 | no                  |
