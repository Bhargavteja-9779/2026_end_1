**Table 14. Coverage of the realised next-cohort AUROC against the number of cohort estimates the interval was built from, WITHIN a single task. The four columns of the section 3.3 trend table are four different tasks, because the E3 design fixes the available cohort count at K-1 per task; here the task, the assay, the feature space, the model, the seed and the target are all held fixed and only K' varies, by taking random subsets of the inner LOCO estimates E3 already computed. No model is refitted, so the deployed model the interval is judged against is the same at every K'; what is measured is the interval's cohort-count dependence at fixed data, which is the mechanism the paper claims.**

| Task                        | Procedure                                   |   K'=3 |    K'=4 |    K'=5 |    K'=6 |    K'=7 |    K'=8 |
|:----------------------------|:--------------------------------------------|-------:|--------:|--------:|--------:|--------:|--------:|
| Colorectal cancer (16S)     | Cohort percentile bootstrap                 |  0.440 |   0.522 | nan     | nan     | nan     | nan     |
| Colorectal cancer (16S)     | Naive CI for the mean                       |  0.861 |   0.687 | nan     | nan     | nan     | nan     |
| Colorectal cancer (16S)     | Naive t PI, logit scale                     |  0.967 |   0.983 | nan     | nan     | nan     | nan     |
| Colorectal cancer (16S)     | Naive t prediction interval                 |  0.965 |   0.991 | nan     | nan     | nan     | nan     |
| Colorectal cancer (16S)     | Next-cohort PI (assembled; not recommended) |  1.000 |   1.000 | nan     | nan     | nan     | nan     |
| Colorectal cancer (shotgun) | Cohort percentile bootstrap                 |  0.464 |   0.571 |   0.624 |   0.663 |   0.700 |   0.729 |
| Colorectal cancer (shotgun) | Naive CI for the mean                       |  0.823 |   0.734 |   0.640 |   0.570 |   0.540 |   0.488 |
| Colorectal cancer (shotgun) | Naive t PI, logit scale                     |  0.950 |   0.956 |   0.956 |   0.959 |   0.964 |   0.966 |
| Colorectal cancer (shotgun) | Naive t prediction interval                 |  0.940 |   0.942 |   0.938 |   0.936 |   0.946 |   0.947 |
| Colorectal cancer (shotgun) | Next-cohort PI (assembled; not recommended) |  1.000 |   0.981 |   0.950 |   0.935 |   0.938 |   0.942 |
| Crohn's disease (16S)       | Cohort percentile bootstrap                 |  0.565 | nan     | nan     | nan     | nan     | nan     |
| Crohn's disease (16S)       | Naive CI for the mean                       |  0.848 | nan     | nan     | nan     | nan     | nan     |
| Crohn's disease (16S)       | Naive t PI, logit scale                     |  0.935 | nan     | nan     | nan     | nan     | nan     |
| Crohn's disease (16S)       | Naive t prediction interval                 |  0.946 | nan     | nan     | nan     | nan     | nan     |
| Crohn's disease (16S)       | Next-cohort PI (assembled; not recommended) |  1.000 | nan     | nan     | nan     | nan     | nan     |
| Obesity (16S)               | Cohort percentile bootstrap                 |  0.512 |   0.614 |   0.674 | nan     | nan     | nan     |
| Obesity (16S)               | Naive CI for the mean                       |  0.843 |   0.705 |   0.572 | nan     | nan     | nan     |
| Obesity (16S)               | Naive t PI, logit scale                     |  0.919 |   0.947 |   0.993 | nan     | nan     | nan     |
| Obesity (16S)               | Naive t prediction interval                 |  0.924 |   0.959 |   1.000 | nan     | nan     | nan     |
| Obesity (16S)               | Next-cohort PI (assembled; not recommended) |  1.000 |   1.000 |   0.993 | nan     | nan     | nan     |
