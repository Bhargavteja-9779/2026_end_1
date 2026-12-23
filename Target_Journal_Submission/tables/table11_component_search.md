**Table 11. Every combination of the four components, against the simple t prediction interval, on the nested cohort hold-out design (10368 evaluations, 24 held-out cohorts). A combination counts as beating the simple interval only if its coverage is closer to nominal AND it is not wider; the rule was fixed before the run. None does. The eight pairs differing only in the HKSJ switch are identical, as the algebra in section 3.5 requires.**

| Procedure                       | Coverage (95% cluster CI)   |   Mean width | Beats simple t PI   |
|:--------------------------------|:----------------------------|-------------:|:--------------------|
| variant[hksj+s2new+delta]       | 0.939 (0.901-0.958)         |        0.631 | no                  |
| variant[s2new+delta]            | 0.939 (0.901-0.958)         |        0.631 | no                  |
| variant[delta]                  | 0.938 (0.898-0.958)         |        0.554 | no                  |
| variant[hksj+delta]             | 0.938 (0.898-0.958)         |        0.554 | no                  |
| variant[noise+s2new+delta]      | 0.936 (0.896-0.958)         |        0.563 | no                  |
| variant[noise+hksj+s2new+delta] | 0.936 (0.896-0.958)         |        0.563 | no                  |
| Naive t prediction interval     | 0.970 (0.924-1.000)         |        0.442 | no                  |
| variant[hksj]                   | 0.977 (0.938-1.000)         |        0.555 | no                  |
| variant[none]                   | 0.977 (0.938-1.000)         |        0.555 | no                  |
| variant[noise+hksj+s2new]       | 0.977 (0.938-1.000)         |        0.564 | no                  |
| variant[noise+s2new]            | 0.977 (0.938-1.000)         |        0.564 | no                  |
| variant[hksj+s2new]             | 0.981 (0.943-1.000)         |        0.632 | no                  |
| variant[s2new]                  | 0.981 (0.943-1.000)         |        0.632 | no                  |
| variant[noise+hksj]             | 0.892 (0.809-0.962)         |        0.418 | no                  |
| variant[noise]                  | 0.892 (0.809-0.962)         |        0.418 | no                  |
| variant[noise+delta]            | 0.861 (0.780-0.927)         |        0.418 | no                  |
| variant[noise+hksj+delta]       | 0.861 (0.780-0.927)         |        0.418 | no                  |
| Naive CI for the mean           | 0.627 (0.505-0.741)         |        0.187 | no                  |
