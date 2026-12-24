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
0.570–0.650 (width 0.080) against the cluster bootstrap's 0.482–0.734 (width 0.252). The
point estimate is the same; only the stated precision differs, and the Wilson version is
the one that is wrong. The cluster bootstrap is used throughout the paper.

## S2 Robustness, in full (E7)

### S2.1 Variance estimator

Median $\hat\tau$ is 0.0306 under DeLong, 0.0314 under the bootstrap and 0.0317 under
Hanley–McNeil. The choice does not matter.

### S2.2 Choices that change the data

These move the decomposition, as they should:

| choice | median $\hat\tau$ | note |
|---|---|---|
| log transform | 0.029 | the default |
| CLR transform | 0.034 | |
| rank transform | 0.058 | within-sample ranks discard magnitude |
| prevalence filter off | 0.087 | $I^2 = 0.72$ |
| prevalence filter 5% | 0.031 | the default |
| prevalence filter 20% | 0.000 | heterogeneity no longer detectable |
| subsample all cohorts to $n=50$ | 0.011 | noise share 0.987 |

The last row is the important one: heterogeneity becomes undetectable when cohorts are
small, which is a statement about power, not about the cohorts.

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

It does the opposite. On the core set $\hat\tau$ *rises* from 0.0141 to 0.0340 and the
noise share falls from 0.949 to 0.748. Removing the ambiguous columns makes the cohorts
look **more** different, not less, so the heterogeneity is not an artefact of padding.

## S3 Reproducing the numbers in this document

`python run_all.py --mode full` regenerates every result file; `python
scripts/audit_claims.py --strict` recomputes all 106 claims in the main text and this
supplement from those files and exits non-zero on any mismatch.
