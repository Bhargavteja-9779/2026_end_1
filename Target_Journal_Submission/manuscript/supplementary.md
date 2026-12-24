# Supplementary Material

*Companion to "A statistical audit of leave-one-cohort-out evaluation in multi-cohort
omics machine learning".* Every number here is produced by the released code and is
covered by the same claim audit as the main text.

## S0 Data provenance, in full

### S0.1 MicrobiomeHD (16S, genus level)

DOI `10.5281/zenodo.1146764`, CC BY-NC 4.0 [duvallet2017]. All 35 archive files were
verified against the repository's published MD5 manifest. OTUs were collapsed to genus
with the RDP classifier at bootstrap confidence 0.5 [wang2007rdp]; samples with fewer than
100 assigned reads were dropped; counts were converted to relative abundance.

Ambiguous or off-task disease labels were excluded **before any model was fitted**. The
list is fixed in `src/data/registry.py` and reproduced here:

| label | why excluded |
|---|---|
| `nonCRC` | adenoma or non-cancer colonoscopy finding: neither case nor control |
| `nonCDI` | diarrhoea without *C. difficile* infection |
| `postFMT_CDI` | post-transplant, not a baseline disease state |
| `OW` | overweight: an intermediate BMI category |
| `IBDundef` | undefined IBD subtype |
| `nonNASH-OB` | obese without NASH |
| `PSA`, `CIRR`, `MHE` | a different disease from the task label |

Two MicrobiomeHD studies (`ob_wu`, `ob_zeevi`) carry no usable DiseaseState values and are
absent from every task.

### S0.2 Wirbel et al. (shotgun, mOTUs2)

DOI `10.5281/zenodo.3517209`, CC BY 4.0 [wirbel2019; milanese2019motus2]. Supplies a
nine-cohort colorectal cancer task at species level and a second feature space (KEGG
modules) used to check that the conclusions are not specific to taxonomic features.

### S0.3 Whole-blood tuberculosis microarrays

Four GEO series [barrett2013geo], all on Illumina HumanHT-12 V4.0 (GPL10558):

| series | n | source |
|---|---|---|
| GSE37250 | 537 | Kaforou et al., Malawi and South Africa, adults [kaforou2013tb] |
| GSE39939 | 157 | Anderson et al., Kenya, children [anderson2014childhood] |
| GSE39940 | 334 | Anderson et al., South Africa and Malawi, children [anderson2014childhood] |
| GSE83456 | 202 | Blankley et al., UK, pulmonary and extrapulmonary [blankley2016signature] |

Holding the platform fixed removes probe-to-gene mapping, the largest source of silent
error in cross-study transcriptomics. A cohort is a (series, country) pair, because two
series recruited at two sites each and the site is the batch that matters; this gives six
cohorts of n = 157–300, with HIV prevalence from 0 to 52%.

**Label allowlist.** Every sample is labelled from the curated disease-state field GEO
holds for it. A value not on this list raises and the build fails; it is never silently
dropped.

| curated value | label |
|---|---|
| active tuberculosis | case |
| active tuberculosis (culture confirmed) | case |
| active tuberculosis (culture negative) | case |
| PTB, EPTB | case |
| latent TB infection | control |
| other disease; other disease (IGRA +) | control |
| HC (healthy control) | control |
| Sarcoid | control |

Culture-negative clinically-diagnosed patients are cases because they have active TB; the
clinical question these cohorts were collected to answer is whether a patient presenting
for investigation has it. The reconstructed case counts reconcile exactly with GEO's own
totals: 537/195, 157/79, 334/111, 202/92.

**Exclusion.** GSE42834 (356 samples) was downloaded, inspected and excluded **before any
model was fitted**: it mixes sorted cell populations (CD4, CD8, CD14, CD15) with whole
blood, carries a treatment time course, and holds its disease state in an unnamed
characteristics field. Any of the three could produce a quietly wrong or non-comparable
label.

**Processing.** Intensities were brought to a log2 scale per cohort (two of the four series
are deposited on a raw scale, two already logged); probes missing in a cohort were filled
with that cohort's own probe median, never across cohorts. GEO publishes no checksums, so
the downloader records the SHA-256 of each file it fetched — this pins what was used
without being able to confirm it against the source, which is weaker than the Zenodo
corpora and is stated as such.

## S1 Cluster bootstrap against a Wilson interval

Coverage in §3.3 is summarised with a bootstrap that resamples **held-out cohorts**, not
individual evaluations. The 552 evaluations are 24 held-out cohorts each scored once per
(model family, seed), so the coverage indicators within a cohort are not independent
trials: whether an interval contains a cohort's AUROC is driven far more by the cohort
than by which family produced the score.

Treating all 552 as independent, as a Wilson interval does, understates the uncertainty
by roughly a factor of three. For the naive confidence interval the Wilson interval is
0.569–0.650 (width 0.081) against the cluster bootstrap's 0.482–0.734 (width 0.252). The
point estimate is the same; only the stated precision differs, and the Wilson version is
the one that is wrong. The cluster bootstrap is used throughout the paper.

## S2 Robustness, in full (E7)

### S2.1 Variance estimator

Across the 60 configurations in which every other setting is held fixed and only the
within-cohort variance estimator changes, median $\hat\tau$ is 0.0572 under DeLong,
0.0581 under the bootstrap and 0.0583 under Hanley–McNeil, and the largest paired
difference from DeLong in any single configuration is 0.0133. The choice does not matter.

(The comparison is paired and de-duplicated: E7 records the default configuration once per
arm family, so a median taken over the raw table would weight the default four times.)

### S2.2 Choices that change the data

These move the decomposition, as they should:

All rows are on the AUROC scale under the primary $\tau^2$ estimator, with every other
setting held at its default, and de-duplicated. $k$ is the number of task–model
configurations the arm covers.

| choice | $\hat\tau$ | $I^2$ | $k$ | note |
|---|---|---|---|---|
| log transform | 0.029 | 0.26 | 12 | the default |
| CLR transform | 0.022 | 0.20 | 12 | |
| rank transform | 0.045 | 0.41 | 12 | within-sample ranks discard magnitude |
| prevalence filter off | 0.065 | 0.66 | 12 | |
| prevalence filter 5% | 0.029 | 0.26 | 12 | the default — the same arm as the first row |
| prevalence filter 20% | 0.067 | 0.63 | 12 | |
| subsample all cohorts to $n=50$ | 0.011 | 0.04 | 6 | noise share 0.975 |

Two things are worth stating plainly.

**The prevalence filter is not monotone.** The 5% default gives the *lowest* heterogeneity
of the three thresholds; both removing the filter and tightening it to 20% roughly double
$\hat\tau$. Dropping rare genera removes cohort-specific noise, but dropping too many also
removes the shared signal that makes cohorts comparable, and what is left differs more
between them. We did not predict this and do not have a mechanism for it beyond that
sketch; it is reported because it is what the arm shows.

**An earlier version of this table reported the 20% filter as $\hat\tau = 0.000$ and
concluded that heterogeneity was "no longer detectable".** That was wrong. The arm had
been run on a single task–model configuration while the neighbouring arms covered twelve,
and that one fit happened to return a zero estimate. Re-running it across all twelve
reverses the conclusion. The arm is now run at the same width as the others, and the
single-configuration result is recorded here rather than quietly replaced.

**The subsampling row is unchanged and remains the important one:** heterogeneity becomes
undetectable when cohorts are small ($\hat\tau$ 0.011, noise share 0.975), which is a
statement about power, not about the cohorts.

### S2.3 The logit scale

The decomposition is also computed on the variance-stabilised logit scale, which
[snell2018scale] established as keeping the between-study distribution of the c-statistic
closest to normal; we adopt their result rather than re-deriving it. $I^2$, being
scale-free, agrees almost exactly between the two scales (Spearman 0.992 over the 12
task–family combinations; e.g. 0.867 vs 0.872 for *C. difficile* with logistic regression,
0.000 vs 0.000 for Crohn's). $\hat\tau$ itself is **not** comparable across scales — it
is in AUROC units in one case and logit units in the other — so we do not compare it.

### S2.4 Does untuned-model coverage transfer to tuned models?

E3 measures coverage at default hyperparameters while E1 reports tuned models. If tuning
changed the heterogeneity structure, the coverage conclusions would not carry over. We ran
nested selection on and off across all six tasks and both probe families. Paired by
task–family the effect is negligible: $\hat\tau$ is identical in 7 of 12 combinations and
changes by at most 0.0107 (median 0.0000, mean +0.0012); the noise share changes by at most
0.103. Tuning does what it should to the mean — up to +0.048 AUROC, shotgun CRC with
logistic regression — without materially changing how the spread divides.

Comparing *medians* across the pooled arms rather than pairwise would suggest a large
shift, from $\hat\tau$ 0.014 to 0.031. That is an artefact of ties at zero moving which
row the median lands on; the paired comparison is the correct one.

### S2.5 Is the heterogeneity an artefact of harmonisation?

Cohorts are aligned on the **union** of genera, so a median third to half of the columns
are entirely zero in any one cohort (0.34–0.50 across the five 16S tasks). Such a zero is
ambiguous: the genus may be absent, or unobservable given that cohort's primers and depth.
If the padding were manufacturing heterogeneity, restricting to the **core** set of genera
present in every cohort would reduce it.

It does the opposite. On the core set $\hat\tau$ *rises* from 0.029 to 0.034 and the noise
share falls from 0.783 to 0.748 ($k = 12$ task–model configurations on each side).
Removing the ambiguous columns makes the cohorts look **more** different, not less, so the
heterogeneity is not an artefact of padding. The gap is smaller than an earlier version of
this section reported: those figures came from medians that counted the union arm's
default configuration four times, because E7 writes it once per arm family.

## S3 How multi-cohort omics papers report cross-cohort performance

### S3.1 Frame

Europe PMC, open-access, 2019–2026, **Methods section** naming a grouped cross-validation
protocol (`leave-one-dataset-out`, `leave-one-cohort-out`, `leave-one-study-out`,
`cross-study validation`), plus an omics term and a predictive-modelling term. Requiring
the phrase in Methods selects papers that ran the protocol over papers that cite one.
Requiring a modelling term is necessary because "leave-one-study-out" is also standard
meta-analysis jargon for a sensitivity analysis; without it the frame fills with clinical
meta-analyses. The exact query is in `code/scripts/practice_survey.py`.

**Frame size: 234 papers, as indexed on 24 December 2026.** Europe PMC is a live index:
these counts grow as papers are published and as embargoed papers become open access, so
the access date is part of the measurement and is recorded in every row of
`results/e14_practice_census.csv`. Re-running the query later will not reproduce 234; it
should reproduce the *pattern*, and the released files pin what was counted here.

### S3.2 Census

Exact counts, no classification rules — the question is only whether a phrase occurs.

| measure | papers | share |
|---|---|---|
| frame | 234 | 100% |
| mentions "prediction interval" | **6** | **2.6%** |
| mentions "confidence interval" | 67 | 28.6% |
| mentions "standard deviation" or "interquartile" | 120 | 51.3% |

### S3.3 All six prediction-interval papers, read

| paper | what the prediction interval is applied to |
|---|---|
| PMC13585864 | a differential-expression effect size, with $I^2$, $k$ and a leave-one-cohort-out range |
| PMC13693928 | a random-effects hazard ratio whose prediction interval crosses the null |
| PMC13820371 | per-SD hazard ratios, with DerSimonian–Laird pooling and Hartung–Knapp intervals |
| PMC13808996 | pooled Hedges' $g$, as a descriptive prediction interval |
| PMC13301972 | off-target: conformal intervals around individual predictions, in a concrete compressive-strength study that passed the omics keyword filter |
| PMC13604127 | the phrase matched the indexed record but was not locatable in the retrieved body |

None applies a prediction interval to cross-cohort model performance. Three use
random-effects machinery competently and point it at gene-level effects or hazard ratios
while reporting the cross-validation performance beside it as a bare number.

### S3.4 A sampled classification we report but do not rely on

A fixed-seed sample of 60 papers was classified by rule over extracted sentences: 58.3%
point estimate only, 21.7% a confidence interval, 10.0% an SD, IQR or range, 10%
unresolved, **zero** a prediction interval.

The main text does not quote that breakdown, because reading the extracted sentences shows
the rule has substantial false positives. A window wide enough to catch "AUC in LODO
analysis: 0.793, 95% CI: 0.702–0.940" also catches "five-fold out-of-fold predictions,
ROC-AUC confidence intervals obtained from 1000 bootstrap resamples", which is
*within-dataset* cross-validation and a different thing; roughly half the inspected
confidence-interval and SD hits were of that kind. Requiring the metric and the protocol
in one sentence — the first rule tried — failed in the other direction, leaving 43% of a
pilot sample unresolved. The extracted sentences are released in
`results/e14_practice_sentences.csv` so the classification can be checked. The census in
§S3.2 depends on none of it.

### S3.5 What this does not establish

It is a keyword frame over open-access literature, not an expert read of all 234 papers.
A paper reporting a prediction interval only in a figure or a supplementary table, or
without using the phrase, would be missed. That error runs in the direction that favours
our case, which is why it is stated here.

## S4 Reproducing the numbers in this document

`python run_all.py --mode full` regenerates every result file; `python
scripts/audit_claims.py --strict` recomputes all 106 claims in the main text and this
supplement from those files and exits non-zero on any mismatch.
