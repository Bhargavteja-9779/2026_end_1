# Phase 7 — Dataset selection and characterisation

## 7.1 Selection criteria, fixed before searching

A dataset collection qualified only if it met all of:

1. **Genuinely multi-cohort** — several independent studies of the same disease, so that
   leave-one-cohort-out is meaningful rather than a relabelled random split.
2. **Public, versioned and citable** with a DOI, so the data-availability statement the
   target journal requires can point at a DOI-issuing repository.
3. **Downloadable and checksum-verifiable from this environment.**
4. **Covering a realistic range of K**, including the small K (3–5) that the paper's
   claims are about.
5. **Per-sample data available**, not just per-study summaries — the DeLong within-cohort
   variance requires per-sample scores.

## 7.2 What was selected

### MicrobiomeHD (16S rRNA, genus level)
- **Source.** Zenodo record 1146764, DOI `10.5281/zenodo.1146764`, licence CC BY-NC 4.0.
- **Integrity.** All 35 files downloaded and MD5-verified against the Zenodo manifest:
  35 files `md5_ok=True`, 0 files `md5_ok=False`.
- **Processing.** De-novo OTUs collapsed to genus using the RDP classifier's bootstrap
  confidence at a ≥0.5 threshold; samples with fewer than 100 assigned reads dropped;
  converted to relative abundance; the fraction of reads assigned at genus level retained
  per cohort as a covariate (`reads_assigned_frac`, range 0.686–0.931).
- **Case/control definition.** Controls are the source's `H` and `nonIBD` labels; cases are
  the per-task disease labels. Ambiguous or off-task labels were excluded **a priori** and
  the exclusions are listed in code (`src/data/registry.py`): `nonCRC`, `nonCDI`,
  `postFMT_CDI`, `OW` (overweight, not obese), `IBDundef`, `nonNASH-OB`, `PSA`, `CIRR`,
  `MHE`. Two studies (`ob_wu`, `ob_zeevi`) were dropped because they carry no usable
  DiseaseState field.

### Wirbel et al. 2019 (shotgun metagenomics, mOTUs2 species level)
- **Source.** Zenodo record 3517209, DOI `10.5281/zenodo.3517209`, licence CC BY 4.0.
- **Files.** `meta_all.tsv` (0.1 MB), `species_profiles_g2_l75_motus2.0.0.tsv` (73.5 MB),
  `KEGG_profiles_crc_meta.tsv` (53.7 MB) — all `md5_ok=True`.
- **Why included.** A second sequencing technology, a second feature granularity
  (species rather than genus), the largest available K (9), and a second feature space
  (KEGG functional profiles) for the E7 robustness check.

### Planned and dropped
`curatedMetagenomicData` was planned as a third source and dropped because R is not
installable in this environment (`apt-cache policy r-base-core` → `Candidate: none`).
Recorded in `06_negative_and_null_results.md` (N-8) rather than silently replaced.

## 7.3 The resulting cohort set

30 cohorts, 6 tasks, 2 technologies, 5 diseases. Per-cohort detail is in
`results/cohort_summary.csv`; the task-level summary is:

| Task | K | Feature space | Features | n per cohort | Case prevalence |
|---|---|---|---|---|---|
| `crc_16s` | 5 | 16S genus | 352 | 43–292 | 0.353–0.500 |
| `ob_16s` | 6 | 16S genus | 259 | 20–644 | 0.300–0.762 |
| `ibd_16s` | 4 | 16S genus | 291 | 47–162 | 0.489–0.901 |
| `cdi_16s` | 3 | 16S genus | 271 | 45–246 | 0.374–0.600 |
| `hiv_16s` | 3 | 16S genus | 244 | 36–348 | 0.583–0.836 |
| `wirbel_crc_species` | 9 | mOTUs2 species | 7 727 | 53–128 | 0.422–0.578 |

Overall: K ∈ {3, 4, 5, 6, 9}; n ∈ [20, 644]; prevalence ∈ [0.2997, 0.9012]. The shotgun
task's 7 727 species reduce to 698 after the 5% prevalence filter.

This spread is deliberate and was fixed before results were seen: the claims concern how
inference behaves as a function of K, cohort size and prevalence imbalance, so the dataset
set has to vary all three. `ibd_16s` and `ob_16s` in particular contribute the extreme
prevalence values (0.90 and 0.30), and `ob_escobar` (n=20) contributes the smallest cohort
in the study.

## 7.4 Harmonisation

Within a task, cohorts are aligned to the **union** of observed genera (or species), with
absent features set to zero. The union rather than the intersection is used because the
intersection across five independently processed 16S studies discards most of the feature
space; the consequence — that a model trained on K−1 cohorts sees features that are
structurally zero in the held-out cohort — is itself part of what makes cross-cohort
transfer hard, and suppressing it with an intersection would make the evaluation easier
than reality.

## 7.5 Known limitations of this data, stated up front

- **16S genus level is coarse.** Species- and strain-level signal is lost. Mitigated by
  the shotgun task, not eliminated.
- **MicrobiomeHD's processing is fixed** by its authors (one pipeline, one OTU-calling
  strategy). Cross-cohort differences therefore include the source's own processing
  decisions. This is representative of real re-analysis practice but is not a controlled
  variable.
- **MicrobiomeHD is CC BY-NC**, which permits this non-commercial research use; the
  licence is recorded in the data-availability statement.
- **Case/control definitions differ across source studies** in ways no harmonisation can
  remove (e.g. adenoma vs carcinoma handling in CRC cohorts). This is a genuine component
  of between-cohort heterogeneity and is discussed rather than corrected away.
- **Two cohorts are small enough that their AUROC is very noisy** (`ob_escobar`, n=20;
  `hiv_dinh`, n=36). They are kept because excluding small cohorts would bias the very
  noise-vs-heterogeneity decomposition the paper is about. Their influence is examined in
  E9 rather than assumed away.
