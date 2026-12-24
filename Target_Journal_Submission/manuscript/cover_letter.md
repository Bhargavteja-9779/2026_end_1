# Cover letter

**To the Editors**

*Briefings in Bioinformatics*

Dear Editors,

Please consider the enclosed manuscript, "What does leave-one-cohort-out cross-validation
estimate? An inferential audit of the multi-cohort omics evaluation protocol", for
publication in *Briefings in Bioinformatics*.

**What the paper does.** Leave-one-cohort-out (LOCO) cross-validation has become the
default way to show that an omics classifier generalises. Its output is a handful of
per-cohort AUROCs, and the field summarises them with the statistics of ordinary
cross-validation: a mean, a standard deviation, a confidence interval, a paired test.
Those statistics answer a question about the *average* cohort. Readers almost always want
the answer to a different question: how will this model do on the *next* cohort? We audit
what the protocol actually delivers, on 30 public cohorts spanning five diseases and two
sequencing technologies, and in a hierarchical simulator with known ground truth.

**What we are not claiming.** The distinction between a confidence interval for a mean and
a prediction interval for a new study is not ours. The clinical-prediction-model literature
has made it for a decade and already prescribes the remedy. We say so on the first page.
Our contribution is empirical: we measure how these procedures behave at the cohort counts
that multi-cohort omics studies actually have, which is three to nine, and that evidence
did not exist.

We also measured whether that distinction has reached this literature, rather than
asserting it had not. In a reproducible Europe PMC frame of 234 open-access multi-cohort
omics machine-learning papers whose Methods name a grouped cross-validation protocol, 67
mention a confidence interval and only 6 mention a prediction interval. We read all six:
every one applies it to a gene-level effect size or a hazard ratio — three with
random-effects pooling, heterogeneity statistics and Hartung–Knapp intervals — and none
to the cross-cohort performance reported in the same paper. The machinery is already in
these papers; it is not pointed at the benchmark.

**The main findings are negative, and we think that is the point.** A confidence interval
for the mean contains the next cohort's performance 61.1% of the time at a nominal 95%, and
it gets *worse* as cohorts accumulate — 84.8% at three cohorts, 48.8% at eight — because it
narrows towards the mean while next-cohort uncertainty does not. Cross-cohort method
comparison turns out to be severely underpowered: at the heterogeneity we measure, 80% power
needs a difference of 0.175 AUROC at three cohorts, and 86% of the differences we observe
fall below the minimum detectable effect at their own cohort count. We also built a more
elaborate interval that conditions on the new cohort, and report that it does **not** beat a
plain *t* prediction interval — 0.7 percentage points of coverage for 27% more width. The
recommendation we end on is therefore the simplest procedure we tested, not the most
sophisticated one.

**A replication on a second assay.** Because every result above comes from gut microbiome
cohorts, we repeated the central comparison on six whole-blood tuberculosis microarray
cohorts from four countries — dense expression instead of sparse compositional counts,
country instead of sequencing protocol as the batch. The ordering of the six procedures is
unchanged and the confidence interval again under-covers. The finding is a property of
multi-cohort evaluation, not of 16S data.

**Why this journal.** The paper is a methodological audit of a protocol this readership uses
and recommends, and its conclusion is a change to practice rather than a new algorithm. It
reports negative and null results explicitly, including one for a method of our own.

**Reproducibility.** Every quantitative statement in the manuscript is recomputed from
machine-written result files by a script included with the submission; it verifies 106 of
106 claims and exits non-zero on any mismatch. All data are public: the two Zenodo corpora
are version-pinned by DOI and MD5, and the GEO series are pinned by recorded SHA-256. The
complete code, a `--mode quick` smoke run and a 56-test suite are included, and the
analysis has been reproduced on two Python interpreters and two library sets.

**Declarations.** The work is a secondary analysis of public, de-identified data and required
no new ethical approval. The authors declare no competing interests. The manuscript is not
under consideration elsewhere.

Thank you for your consideration.

Yours sincerely,

*(The authors)*
