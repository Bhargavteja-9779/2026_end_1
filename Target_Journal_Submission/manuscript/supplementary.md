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

**Processing, and the two cohort-local steps.** Intensities were brought to a log2 scale
per cohort (two of the four series are deposited on a raw scale, two already logged);
probes missing in a cohort were filled with that cohort's own probe median, never across
cohorts. **Both of these are computed from each cohort's own values, including the
held-out one**, so §2's statement that preprocessing is fitted inside each training fold
only is not literally true of them, and review 3 (F3.12) was right to say so. Both are
label-free and reproducible on a new cohort at deployment time, and neither is computable
across cohorts without leaking between them — a scale detected from the training cohorts
would misread a held-out cohort deposited on the other scale, and a probe absent throughout
a cohort has no within-cohort information to impute from. They are applied this way
deliberately, and named here rather than left to be found.

**Hyperparameter grid sizes (F3.11).** The grids are not of equal size: L2 and L1 logistic
regression 5 points each, elastic net 6, random forest 4, gradient boosting 4, RBF-SVM 3
(with `gamma` fixed at `scale`), $k$-NN 3, prevalence baseline 0. Inner selection is capped
at four training cohorts (`MAX_INNER_FOLDS = 4`), so on the nine-cohort shotgun task it sees
fewer than half the available inner folds. Neither choice favours the procedures this paper
recommends — the procedures are scored on the *same* fold estimates whatever grid produced
them — but "identical tuning budgets", as §2 of the submitted version put it, is false, and
§2 now states the grids and the cap. GEO publishes no checksums, so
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

**The cohort is the more generous of two defensible units (review 3, F3.8).** In the
nested design the interval for cohort $j$ is built from a LOCO pass over all of its task's
other cohorts, so two cohorts of the same task share $K-2$ of the inner estimates as well
as the disease, the assay and the heterogeneity. Resampling cohorts independently therefore
still overstates precision, and the honest upper bound on independent information is the
number of **tasks** — four here. E3 reports that bootstrap too (Table 3, in parentheses).
It comes out *narrower* than the cohort-level one for every procedure, which is a fact
about resolution and not about precision: with four clusters there are few distinct
resamples and the percentile interval cannot reach the tails. It is therefore descriptive,
and neither bound should be used to separate two procedures. The same caution applies with
more force in E13, where there are six clusters and **6 of the 9 arms return an upper bound
of exactly 1.000**.

## S2 Robustness, in full (E7)

### S2.1 Variance estimator

Across the 60 configurations in which every other setting is held fixed and only the
within-cohort variance estimator changes, median $\hat\tau$ is 0.0572 under DeLong,
0.0581 under the bootstrap and 0.0583 under Hanley–McNeil, and the largest paired
difference from DeLong in any single configuration is 0.0133. The choice does not matter.

(The comparison is paired and de-duplicated: E7 records the default configuration once per
arm family, so a median taken over the raw table would weight the default four times.)

**These are now the only figures quoted anywhere.** §3.7 of the main text previously gave
0.0306 (DeLong), 0.0314 (bootstrap) and 0.0317 (Hanley–McNeil) for the same comparison — a
factor-of-two disagreement with this section, with no bridge between them. Those were stale
values from the E7 run that preceded the re-run described in §S2.2, and they had no
registered claim, so the claim audit did not recompute them and did not catch the drift.
The main text now quotes this triple, names the subset it comes from, and all four numbers
(the three medians and the maximum paired difference) are registered claims recomputed from
`results/e7_robustness.csv` on every run. The stale triple had also propagated into §3.13,
where it was used as the microbiome comparator for the transcriptome corpus's median
$\hat\tau$; that comparison has been replaced with a like-for-like one and its conclusion
changes (§3.13).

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

**The logit-scale intervals, added in revision.** Review 1 observed that the manuscript
cited [riley2016external] and [snell2018scale] for the prediction interval while evaluating
only the AUROC-scale form, which neither paper prescribes. Two further arms were added:
`naive_pi_logit`, the $t$ prediction interval formed on the logit scale and back-transformed
with the inverse logit, and `re_pi_logit`, the Higgins–Thompson–Spiegelhalter interval with
the within-cohort DeLong variances carried to the logit scale by the delta method. Both are
in `ALL_PROCEDURES` and are scored by every design in the paper, so they appear in Tables
3, 4, 11, 12, 13, 14 and 15 and in Figures 6, 7 and 14 on the same footing as the rest.

Three things follow, and the third is why the main text does not simply switch.

1. *Calibration.* On the microbiome corpus the logit-scale $t$ PI covers 0.971
   [0.938-0.995] against the AUROC-scale 0.969 [0.920-1.000]; on the transcriptome corpus
   0.891 against 0.906. Neither difference approaches the width of either cluster-bootstrap
   interval. In simulation the two agree to within 0.0084 at every $K$ and for all three
   estimands.
2. *Degeneracy.* The logit-scale interval is **never** truncated, in any design: 0.000
   against 0.225 of the AUROC-scale intervals on real data and 0.000 against 0.343 at $K=3$
   in simulation. This is by construction, not by luck, and it is a real advantage below
   four cohorts, where an AUROC-scale interval can become the whole of $[0,1]$.
3. *Width, which does not replicate.* The logit form is 5% narrower on the microbiome
   corpus (0.438 against 0.462) and 11% **wider** on the transcriptome corpus (0.502 against
   0.451). A back-transformed interval is asymmetric about the point estimate, so whether it
   is narrower depends on where the estimates sit relative to 0.5: the transcriptome corpus
   has a higher median AUROC (0.788 against 0.716), the logit transform stretches more
   there, and the direction flips. We therefore report the scale as a choice that controls
   degeneracy, not one that buys calibration or width in general.

`re_pi_logit` covers 0.862 (microbiome) and 0.891 (transcriptome) against `re_pi`'s 0.888
and 0.870. Both target $\theta_{K+1}$, so these are not competitors to the rows above them
and are marked TRUE in Tables 3 and 12.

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

### S2.6 The HKSJ variance floor, and why §3.6's two arms are one test

Review 3 (F3.2) observed that §3.6's verdict on the random-effects test was produced by a
single `max()` call. It is, and the algebra is short enough to give in full.

`fit_random_effects` returns the *ad hoc corrected* Knapp–Hartung standard error of
[rover2015hksj], $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{KH}},
\mathrm{SE}_{\mathrm{IV}})$, with $\mathrm{SE}^2_{\mathrm{KH}} = \sum_g w_g
(\hat d_g - \mu)^2 / [(k-1)\sum_g w_g]$ and $\mathrm{SE}^2_{\mathrm{IV}} = 1/\sum_g w_g$,
$w_g = 1/(s^2_g + \hat\tau^2)$.

`power._synthetic` gives every cohort the *same* within-cohort variance $s^2_d$, so all
$w_g$ are equal. Then

$$\mathrm{SE}^2_{\mathrm{KH}} = \frac{w\sum_g(\hat d_g-\mu)^2}{(k-1)\,kw}
= \frac{\sum_g(\hat d_g-\mu)^2}{k(k-1)} = \frac{s_d^2}{k},$$

independently of $\hat\tau^2$, and $\mu = \sum w\hat d_g/\sum w = \bar d$. That is exactly
the paired-$t$ standard error and exactly the paired-$t$ centre, and `comparison.paired_t`
and `comparison.random_effects_test` both refer the ratio to $t_{k-1}$. **The unfloored
random-effects test is therefore the paired $t$-test in this design, identically, not
approximately** — two unit tests check the standard error and the p-value, and the
re-run power sweep confirms it at all 320 grid points.

Two regimes follow. Where Paule–Mandel returns $\hat\tau^2 > 0$ it solves
$\sum w(\hat d_g-\mu)^2 = k-1$ exactly, so $\mathrm{SE}^2_{\mathrm{KH}} = 1/\sum w =
\mathrm{SE}^2_{\mathrm{IV}}$ and the floor is a tie — this is the §3.5 identity, and it is
why HKSJ is inert for the interval. Where $\hat\tau^2$ truncates to 0 the equation is not
solved, $\sum w(\hat d_g - \mu)^2 < k-1$, and $\mathrm{SE}_{\mathrm{KH}} <
\mathrm{SE}_{\mathrm{IV}}$: the floor then replaces the *observed* residual spread $s_d^2/k$
with the *assumed* $s^2_d/k$. Truncation happens precisely when $s_d^2 < s^2_d$, which is
when the paired $t$ has its largest statistic, so the floor inflates the standard error
hardest in exactly the draws where the test would reject — by up to two orders of magnitude
at $k$=3. Measured: at $k$=3 and $\tau_d = 0.0151$ the floor binds on **0.702** of null
draws ($\hat\tau^2 = 0$ on 0.600 of them, the solver's tolerance accounting for the rest),
falling to 0.519 at $k$=50, which is the monotone recovery §3.6 reports.

`e6_design.csv` and `e6_power_grid.csv` carry all three arms, and
`power.simulate_power` reports `floor_bind_rate` on every design point.

## S3 How multi-cohort omics papers report cross-cohort performance

### S3.1 Frame

Europe PMC, open-access, 2019–2026, **Methods section** naming a grouped cross-validation
protocol (`leave-one-dataset-out`, `leave-one-cohort-out`, `leave-one-study-out`,
`cross-study validation`, `internal-external cross-validation`), plus an omics term and a
predictive-modelling term. Requiring the phrase in Methods selects papers that ran the
protocol over papers that cite one. Requiring a modelling term is necessary because
"leave-one-study-out" is also standard meta-analysis jargon for a sensitivity analysis;
without it the frame fills with clinical meta-analyses. The exact query is in
`code/scripts/practice_survey.py`.

**`internal-external cross-validation` was added at revision.** It is the
clinical-prediction literature's own name for this protocol, its omission from the first
version of the frame was also what kept that literature out of the novelty searches
(§S3.6), and adding it widens the frame, which is the conservative direction for every
claim the census supports. It added 8 papers and 2 of the prediction-interval papers.

**Frame size: 248 papers, as indexed on 30 December 2026**, of which **233** carry a PMCID
and could therefore be sampled for full text. Both numbers are now recorded in
`results/e14_practice_census.csv`; the released files previously showed 234 in one place
and 220 in another with nothing saying that one was Europe PMC's hit count and the other
the subset with retrievable full text. Europe PMC is a live index: these counts grow as
papers are published and as embargoed papers become open access, so the access date is
part of the measurement and is in every row. Re-running the query later will not reproduce
248; it should reproduce the *pattern*, and the released files pin what was counted here.

### S3.2 Census

Exact counts, no classification rules — the question is only whether a phrase occurs.

| measure | papers | share |
|---|---|---|
| frame | 248 | 100% |
| of those, with a PMCID (the sampling frame) | 233 | 94.0% |
| mentions "prediction interval" | **9** | **3.6%** |
| mentions "confidence interval" | 74 | 29.8% |
| mentions "standard deviation" or "interquartile" | 129 | 52.0% |

### S3.3 All nine prediction-interval papers, read

| paper | what the prediction interval is applied to |
|---|---|
| PMC13585864 | a differential-expression effect size, with $I^2$, $k$ and a leave-one-cohort-out range |
| PMC13693928 | a random-effects hazard ratio whose prediction interval crosses the null |
| PMC13820371 | per-SD hazard ratios, with DerSimonian–Laird pooling and Hartung–Knapp intervals |
| PMC13808996 | pooled Hedges' $g$, as a descriptive prediction interval |
| PMC13898538 | **pooled classifier AUC across published studies**: validated AUCs from four studies pooled on the logit scale, 0.899 (95% CI 0.831–0.942), $\tau^2$ 0.27, $I^2$ 73%, 95% PI 0.40–0.99. A diagnostic-accuracy review of other groups' AUCs, not a grouped run of its own; its "leave-one-study-out" is the meta-analysis sensitivity analysis |
| PMC10478354 | **pooled internal-external cross-validation $c$-statistic**: 0.58 with a prediction interval of 0.56–0.62, plus prediction intervals for the calibration intercept and slope. A clinical IPD meta-analysis of ten trials — the prescription applied to cross-study model performance, in a paper that entered an omics frame on a keyword |
| PMC13301972 | off-target: conformal intervals around individual predictions, in a concrete compressive-strength study that passed the omics keyword filter |
| PMC13604127 | the phrase matched the indexed record but was not locatable in the retrieved body |
| PPR1281300 | full text not retrievable at re-check: Europe PMC's full-text service returned HTTP 500 for every identifier on 30 December 2026, so this preprint is counted as unadjudicated rather than assumed |

**This is a correction.** The submitted version said six papers mentioned a prediction
interval, that **every one** applied it to a gene-level effect size or a hazard ratio, and
that none applied it to cross-cohort performance. Of the six, four did; one was off-target
and one was not locatable, which §S3.3 recorded and §1 did not. With the frame widened and
six days of index growth there are nine, and **two of them do apply a prediction interval
to cross-study model performance**. Neither is a multi-cohort omics benchmark: one pools
AUCs published by other groups, the other is a clinical IPD meta-analysis. The claim that
survives, and the one §1 now makes, is that no paper in this frame applies a prediction
interval to the cross-cohort performance of a grouped run it performed itself — and that
the clinical literature, under the name IECV, already does.

### S3.4 A sampled classification we report but do not rely on

A fixed-seed sample of 60 papers was classified by rule over extracted sentences: 58.3%
point estimate only, 21.7% a confidence interval, 10.0% an SD, IQR or range, 10%
unresolved, **zero** a prediction interval. This sample is the one drawn from the
**24 December 2026 frame of 234 papers** and was not re-drawn when the frame was widened:
the classification needs Europe PMC's full-text service, which returned HTTP 500 for every
identifier on 30 December 2026, and re-running it then would have replaced a measured
classification with 60 rows of "full text not retrievable". The census of §S3.2, which the
main text does rely on, needs only the search index and was re-run.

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

It is a keyword frame over open-access literature, not an expert read of all 248 papers.
A paper reporting a prediction interval only in a figure or a supplementary table, or
without using the phrase, would be missed. That error runs in the direction that favours
our case, which is why it is stated here.

## S3.6 Table S1 — where this paper sits against the prior work

One row per study, five columns: the setting, whether the model is **refitted** for every
held-out unit, which estimand the interval targets, how many interval procedures are
compared, and whether **empirical coverage** of a held-out unit's realised performance is
measured. The last two columns are what the manuscript's remaining claims turn on; the
third is what separates its setting from the closest prior work.

| study | setting | model refitted per held-out unit | target | procedures compared | coverage measured |
|---|---|---|---|---|---|
| [vanleeuwen2025auroc] | 469 cardiovascular prediction models, 1603 published external validations | **no** — published AUCs, no individual patient data; only the meta-analysis is refitted | observed AUC in the next study (and the true AUC) | 5 (fixed-effect, RE/REML, RE with $\tau$ = 0.055, two empirical Bayes) | **yes** — leave-one-study-out, against the number of validations |
| [partlett2017coverage] | simulated random-effects meta-analysis of treatment effects | no model | new study's true effect; pooled mean | conventional, Hartung–Knapp, Sidik–Jonkman, Kenward–Roger | **yes**, in simulation |
| [nagashima2019pi] | random-effects meta-analysis, methodological | no model | new study's true effect | conventional vs confidence-distribution interval | **yes**, in simulation |
| [steyerberg2019heterogeneity] | IPD meta-analysis of prediction models, leave-one-study-out | yes | pooled $c$-statistic; plausible range in a new setting | 1 (reports a CI and a PI side by side) | no |
| [snell2016multivariate; riley2016external; snell2018scale] | external validation of clinical prediction models | n/a (prescriptive) | performance in a new study | 1–2 (scale choice) | no |
| [takada2021iecv] | 225 general practices, heart-failure risk | yes (IECV) | generalizability and between-practice heterogeneity of performance | 8 modelling strategies, not intervals | no |
| [dejong2021clustered] | 20 cohorts / 11 diagnostic studies, IPD | yes (IECV) | average performance and its variability across clusters | predictor-selection strategies, not intervals | no |
| [boulesteix2015framework; boulesteix2017evidence] | real-data method comparison studies, any field | n/a | difference between methods over a population of datasets | hypothesis tests over datasets | no (power, not coverage) |
| [couronne2018benchmark] | 243 OpenML datasets, random forest vs logistic regression | yes (per dataset) | difference between two methods | 2 methods; datasets needed at a given variance | no |
| [bates2024cv] | i.i.d. cross-validation, single dataset | yes (per fold) | average error over training sets of a given size | nested-CV interval vs naive | **yes**, but with no cohort structure |
| [zhang2026crctrustbench] | 15 metagenomic CRC studies, LOSO and LOCO | yes | **per-sample** conformal prediction sets | conformal variants | **yes**, for per-sample sets, not for a cohort-level interval |
| **this paper** | 36 cohorts: 30 microbiome (5 diseases, 2 assays) + 6 blood-transcriptome; and simulation | **yes — refitted for every held-out cohort**, which is what makes estimand 3 and the deployment gap real | all three estimands: $\mu$, $\theta_{K+1}$, $\theta^{\text{full}}_{K+1}$, with the observed/true distinction carried in a Target column | 9 in the main comparison, 19 in the component search | **yes** — for the confidence interval as well as the prediction intervals, and as a function of $K$ within one task |

Two things the table makes visible. The row that measures coverage against the number of
units is [vanleeuwen2025auroc], and it does so for **fixed** models: that is the prior
work this paper is closest to, and §1 says so. No row other than this paper's measures the
coverage of a **confidence interval for the mean** against a held-out unit, which is the
statistic multi-cohort omics actually reports.

## S4 Corrections made in revision

Recorded here rather than absorbed silently, on the same principle as §S2.2 and §3.12. Each
item is a defect an internal methodological review found in the submitted version, the
change made, and whether the conclusion survived.

| No. | Defect | Change | Conclusion |
|---|---|---|---|
| 1 | The §3.3 trend table has exactly one task per cohort-count column, so the real-data trend was perfectly confounded with task — and the task with the most cohorts also had the most heterogeneity. It was labelled "the decisive observation". | The confound is stated under the table; a within-task arm (E15) builds intervals from random subsets of the inner LOCO estimates with task, assay, model, seed and target held fixed; the Abstract and Key Points now attribute the trend to the within-task and simulation arms. | **Survives.** Within the shotgun task the naive CI falls monotonically 0.823 → 0.488 over $K' = 3\ldots8$ while the naive $t$ PI stays flat; the same decline appears in the obesity and 16S CRC tasks. |
| 2 | The estimand the paper says the field targets, $\mu$, was never validated: no result file recorded coverage of it. | $\mu$ is now estimated in E4 and E11 as the grand mean of the true next-cohort AUROC of a $K-1$-cohort model, and every interval is scored against it (Table 13). | **Partly against us.** The naive CI under-covers $\mu$ too, at every $K$ (0.883–0.918 against nominal 0.95), so "right about the population of cohorts" was too generous and the recipe's "or beside" permission is withdrawn. The shortfall does not grow with $K$, unlike the next-cohort one. |
| 3 | Table 3 ranked TRUE-target and OBSERVED-target procedures in one coverage column, and §4 then attributed the random-effects PI's shortfall to its dependence on $\hat\tau^2$. | A Target column in Tables 3, 11 and 12; §4 rewritten to attribute the shortfall to the omitted $s^2_{\text{new}}$ term; §3.5 recasts component C as a choice of estimand. | Unchanged in substance; the mechanism given was wrong. |
| 4 | E12's coverage summary included the prevalence baseline, which E3 excludes. Its zero-width interval at 0.5 against a realised AUROC of exactly 0.5 is covered by construction, so 24 guaranteed successes sat in a 576-row denominator and every width was deflated by 552/576. | `e12_component_search.py` filters the baseline before summarising, as E3 does; a unit test pins the two denominators together. The same contamination in E13's decomposition medians was fixed at the same time. | **REVERSED, in the paper's favour.** The contamination ran in *both* directions: the baseline is covered 24/24 by every shift-free procedure and 0/24 by every shift-on one, so it deflated exactly the six deployment-shift variants. The submitted "six variants do land closer to nominal" becomes **none of nineteen**, and E12's coverages now match Table 3 exactly where they previously disagreed. See §3.4. |
| 5 | "The ordering of the six procedures is unchanged" was contradicted two sentences later by the paper's own numbers. | Replaced with what replicates: the procedures keep their grouping (prediction intervals, then random-effects intervals, then the CI and bootstrap), the CI under-covers again, and the two weakest exchange places. | Claim narrowed. |
| 6 | The minimum-detectable-difference table was computed under the random-effects HKSJ test, which the same section shows never reaches its nominal level, and named no test. The same defect was in `audit_claims.py`, whose `mde`/`required_k` helpers took `.iloc[0]`. | E6 computes the MDE and required cohort count under both tests; the paired $t$ is now the primary column; the audit helpers now require the test as an argument and raise if the lookup is not unique. | **Survives, and was revised again at review 3.** The two arms agree to within 0.005 at every $K$, so no design conclusion turns on the test; but the whole table was recalibrated after the prevalence-baseline pairs were removed from the medians that set $\tau_d$ and $s^2_d$ (row 20), and §3.6's "correspondingly negligible power" was too strong. |
| 7 | The logit-scale prediction interval that [riley2016external] and [snell2018scale] prescribe was absent from the comparison. | Added as `naive_pi_logit` and `re_pi_logit` and evaluated on every design (E3, E4, E11, E12, E13, E15). | Indistinguishable in coverage on both corpora and **never truncated**, which is the real advantage; but 5% narrower on the microbiome corpus and 11% wider on the transcriptome one, so the width advantage does not replicate (§3.3, §S2.3). |
| 8 | The clipping rate of the recommended interval was never reported, and a clipped interval covers on that side by construction. | Truncation and width-above-0.5 rates are recorded per procedure and per cohort count (Table 15) and reported in §3.3. | New limit on the recipe — **restated at review 3 (row 21)**, because the per-$K$ profile shows truncation is *not* monotone in $K$ and is highest at $K$=8, so "below about four cohorts" was wrong. |
| 9 | E12 fixed the deployment shift at the median over all twelve E8 rows, four of which were non-estimable cases written as 0 — so component D was tested at 0.0030 instead of the +0.0118 §3.8 reports. | `estimate_deployment_delta` returns NaN for non-estimable cases; E12 takes the median over the estimable rows; a sensitivity sweep over $\delta \in \{0, 0.0030, 0.0118, 0.0245\}$ is written to `results/e12_delta_sensitivity.csv`. | **Survives, now tested at the right magnitude.** Coverage moves only 0.9764 → 0.9783 across the whole sweep, so component D contributes nothing at any shift the study measures. |
| 10 | §3.7 and §S2.1 gave different values for the same comparison, differing by a factor of two. | The stale main-text triple is replaced by this section's, the subset is named in both places, and all four numbers are now registered claims (see §S2.1). | Corrected. |
| 11 | Three different intervals were called "the PI" in §3.2, and the quoted width penalty belonged to the procedure the paper rejects. | Every width column and ratio names its procedure; the headline ratio is the recommended interval's. | Number changed from 2.28 to 2.33. |
| 12 | §2 described the real-data design as reusing LOCO fold values, omitting the two-level structure that makes it an estimand-3 test. | §2 states the structure and the resulting low centre; §3.3 reports the miss-direction asymmetry it predicts. | Prediction confirmed. |
| 13 | "12 task–family combinations" read as a subset of the 42 rather than a restriction to two of the eight families. | Stated wherever the 12 appears, in Limitations (xii) and in the research record's C5. | Scope narrowed. |
| 14 | Three unexplained denominators (720, 690, 69) for the same fold set. | Defined once on first use in §3.1 and used consistently. | Presentational. |
| 15 | §1 reserved *validation* of the prediction-interval prescription to this paper ("Prescription is not validation, and it is validation that is missing"). [vanleeuwen2025auroc] had already validated it: 469 clinical prediction models, 1603 external validations, leave-one-study-out, five procedures, coverage of the held-out study's **observed** AUC against the number of validations. Our own novelty search could not have retrieved it, because its queries required the omics literature's vocabulary. | The claim is withdrawn. §1, the Abstract, Key Points and §4 now state what that paper established and what is left: the refit-per-fold setting, the confidence interval's coverage, and the per-sample decomposition. Their fixed-$\tau$ procedure is added as a ninth arm (§3.3) and their "use empirical Bayes" conclusion is answered in §4. Table S1 positions every piece of prior work. | **Two of four absences withdrawn.** The three that remain are narrower and are stated as such. No result changed. |
| 16 | §1 claimed novelty for quantifying the **power** of cross-cohort method comparison. That framework is [boulesteix2015framework], applied with a sample-size table by [couronne2018benchmark]. | The absence claim is deleted; §3.6 cites the framework and claims only the measured input ($\tau_d$, now 0.0151 — see row 20) and its consequence. | Claim withdrawn; the section's numbers are unchanged. |
| 17 | The census said six papers mentioned a prediction interval and that **every one** applied it to a gene-level effect size or a hazard ratio — contradicted by the paper's own supplement, which recorded that one was off-target and one was not locatable. The frame also omitted "internal-external cross-validation", the clinical literature's name for this protocol. | The term was added to the frame and the census re-run (248 papers, 9 prediction-interval papers, all re-read); §1 now reports the adjudication the supplement always had. | **Against us, and reported.** Two of the nine *do* apply a prediction interval to cross-study model performance. Neither is an omics benchmark, so the surviving claim is the narrower one in §1 and §S3.3. |
| 18 | §4 attributed the random-effects prediction interval's shortfall **entirely** to estimand mismatch, with no reference to the known coverage problems of $\tau$-estimating prediction intervals [partlett2017coverage]. | §4 reports both mechanisms with the numbers that separate them: in simulation the interval under-covers its own TRUE target (0.858 and 0.830 at $K$ = 8 under moderate and strong heterogeneity), and on real data its shortfall concentrates where $I^2$ > 0.30. | Mechanism narrowed from "entirely" to "dominantly"; the recommendation is unchanged. |

| 19 | §3.7 printed five values for the "choices that change the data" arms that matched neither `results/e7_robustness.csv` nor §S2.2 — including the 20% prevalence filter at $\hat\tau = 0.000$ and the conclusion that heterogeneity was "no longer detectable", which §S2.2 **formally retracts**, and a core-vs-union gap (0.0141 → 0.0340) §S2.5 says is smaller than reported. Not one of the six numbers had a registered claim. | All six replaced with the de-duplicated medians (rank 0.045, log 0.029, CLR 0.022; filter 0.065 off / 0.029 at 5% / 0.067 at 20%; harmonisation 0.029 → 0.034; subsample noise share 0.975) and all six registered. The subsetting rule now lives once in `src/statistics/views.e7_data_arm` and is imported by both the claim audit and this document's gate. `audit_claims.py` gained a **per-number** gate: every decimal in Results prose must match a registered claim or sit on a reasoned exemption list. | **Corrected, and the retracted reading deleted.** The prevalence filter is non-monotone; heterogeneity does not vanish. |
| 20 | E6 built its model-family pairs with `combinations(sorted(preds), 2)`, which included the prevalence baseline §3.1 says is excluded from every summary. 42 of 312 rows were comparisons against a constant predictor, with mean differences around 0.204, and they sat inside the medians that calibrate $\tau_d$ and $s^2_d$ for the entire power analysis, inside the median absolute difference, inside the "86% below the MDE" figure and inside the BH family. | Baseline pairs are kept in the file behind an `is_baseline_pair` flag and filtered from every summary. BH is applied over the genuine pairs, and additionally over the 126 distinct (task, pair) hypotheses obtained by averaging the per-cohort differences across seeds — seed replicates of one pair in one task are repeats of one hypothesis. | **Mixed, and reported both ways.** $\tau_d$ 0.0178 → **0.0151**, $s^2_d$ 0.00232 → **0.00200**, so the design requirement *falls*: 53 → **44** cohorts for a 0.02 difference, MDE at $K$=3 0.170 → **0.155**. But the observed differences are now far more thoroughly below it (86% → **93.9%**) and the significance count collapses from **27 of 312 to 0 of 270** — 19 of those 27 were baseline comparisons. Median absolute difference 0.031 → **0.023**. |
| 21 | §3.3 reported the recommended interval's truncation rate at $K$=3 only, while `e3_coverage_summary.csv` shows it is *worse* at $K$=8, and §4's recipe printed $\bar\theta \pm t s\sqrt{1+1/K}$ with no truncation although every interval evaluated used `bounded=True`. | Table 3 carries truncation and width-above-0.5 rates per $K$ for all nine procedures; §3.3 states the measured, non-monotone profile; §4's recipe truncates to $[0,1]$ and instructs the reader to report the rate or use the logit form. | **Against the recommendation, and kept.** Truncation runs 27.2 / 2.6 / 23.2 / **30.9**% at $K$ = 3/4/5/8 and the interval exceeds width 0.5 in **84.1%** of $K$=5 cases. "Below about four cohorts" was wrong. |
| 22 | §3.6's verdict — type-I error "0.000 at $K$=3", a test that "essentially never rejects" — was attributed to the random-effects model. It is produced by `max(hksj, se_mu)` in `decomposition.py`, the ad hoc HKSJ floor, which at equal within-cohort variances is the *only* difference between the two arms. | The algebra is given in §S2.6 and checked by two unit tests; the power sweep was re-run with a third arm, `random_effects_kh_unfloored`; the arms are renamed in Table 6 and §3.6; `simulate_power` reports `floor_bind_rate`. | **Conclusion changed.** The unfloored arm is identical to the paired $t$ at **all 320 grid points**. §3.6 now says the *floor*, not the model, destroys power at small $K$. The floor binds on 70.2% of null draws at $K$=3. |
| 23 | §3.9's correlations used 576 rows (the excluded baseline included) and p-values that treated 552 evaluations of 24 cohorts as independent trials while the predictor is constant within a cohort; the 54 tests carried no multiplicity control. §3.10 quoted a Spearman over 690 nested folds with $p<10^{-100}$. | E9 filters the baseline, reports the cohort-level correlation beside the fold-level one, obtains p-values by a permutation over cohorts, and applies BH across the 54 tests. §3.10 reports the Spearman on the 36 task–family combinations it names as the paired unit. | **Against us, and kept.** $r$ = −0.316 / −0.272 at the fold level, −0.501 / −0.455 at the cohort level, cluster $p$ = 0.013 / 0.021, and **nothing survives BH** (0.559). Limitation (ix) is requalified. §3.10's Spearman becomes −0.789, $p = 1\times10^{-8}$. |
| 24 | §3.13's "noise share 0.216" was `mean_s2 / observed_variance`, not the §3.2 statistic `mean_s2 / (tau2 + mean_s2)`, in a sentence whose point is that both corpora are computed the same way. One row returned 1.003, which a bounded ratio cannot. | `RandomEffects.noise_share` renamed `noise_share_of_observed`; E13 writes the §3.2 statistic and keeps the other beside it, named. | **Survives, slightly stronger.** 0.216 → **0.205** against the microbiome 0.485. |
| 25 | The arm described in §2 and §3.3 as "a percentile bootstrap over cohorts" is not a bootstrap: its inner resample, `rng.choice(theta[rng.integers(0,k,k)])`, is exactly uniform on the $K$ observed estimates, so the outer resample cancels. §3.3 and Key Point 5 drew a conclusion about bootstrapping from it. | The estimator is unchanged (the arithmetic was never wrong) and a unit test proves the equivalence; §2, §3.3, §3.13, Key Point 5 and Table 3 describe it as "the empirical quantiles of the $K$ per-cohort estimates". Limitation (xv) states that **no genuine bootstrap predictive interval is evaluated in this paper**. | Presentational — but the scope of the Key Point 5 claim is narrowed, and an open comparator is now declared. |
| 26 | Smaller things: the cluster bootstrap resampled cohorts but not tasks although the 24 cohorts sit in 4 tasks (row 21's table now gives both; in E13, 6 of 9 arms return an upper bound of exactly 1.000 and are marked descriptive); MDE and required-$K$ were first-crossing Monte-Carlo estimates with no error bar and the $\tau_d$ sweep in the result file was never reported (both now in §3.6); "identical tuning budgets" in §2 was false (grids are 3–6 points, inner selection is capped at four cohorts; §S0.3); two transcriptome preprocessing steps are cohort-local and the blanket §2 statement did not cover them (§S0.3); the 42 $Q$ tests are uncorrected and now say so; the $\mu$-coverage shortfall is concentrated in the heterogeneous settings, not uniform. | As described. | Each stated; none changes a conclusion. |

## S5 Reproducing the numbers in this document

`python run_all.py --mode full` regenerates every result file; `python
scripts/audit_claims.py --strict` recomputes all 198 claims in the main text and this
supplement from those files and exits non-zero on any mismatch.
