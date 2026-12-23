# Phase 1 — Candidate research directions

Internal record of the candidate directions generated before any topic was selected.
Each entry states the idea, the reason it was attractive, and the reason it was kept or
dropped. Entries marked **prior-art searched** were taken as far as a literature search;
the others were dropped on reasoning before a search was run, and that is stated as such
rather than dressed up as a search result.

Directions were required to satisfy all of: (i) a methodological rather than purely
applied contribution, (ii) feasible on 4 CPU cores with no GPU, (iii) testable on public
data that this environment can actually download, (iv) within the scope of a
bioinformatics-methods journal.

---

### D1. Conformal prediction for single-cell RNA-seq cell-type annotation
**Attraction.** Cell-type annotation is routinely reported without any abstention or
coverage guarantee; conformal prediction would supply finite-sample validity.
**Outcome — DROPPED. Prior-art searched.** Already published, including in the target
journal's sibling: a 2025 *Bioinformatics* paper (btaf521) applies conformal prediction
to cell-type annotation, and the `scConform` Bioconductor package implements a
hierarchy-aware variant. The idea is not merely anticipated, it is packaged.

### D2. Conformal prediction for antimicrobial-resistance phenotype prediction
**Attraction.** AMR prediction from MALDI-TOF or genomes is clinically consequential and
usually point-valued.
**Outcome — DROPPED. Prior-art searched.** ConformalAMR (Borgwardt group, MALDI-TOF) and
ALPAR (*Bioinformatics*) already occupy this space. A further intended angle —
"population structure confounds AMR prediction" — is already documented in *PLOS Biology*.

### D3. Hierarchical / group-conditional conformal prediction for an unseen group
**Attraction.** The natural formal fix for cross-cohort deployment: guarantee coverage
for a cohort never seen in training.
**Outcome — DROPPED. Prior-art searched.** This is an active statistics literature in its
own right (Dunn et al. 2023 on conformal prediction with hierarchical data; Lee et al.
2026; a 2026 "GHCP" group-hierarchical variant). Re-deriving it for omics would be
application, not contribution.

### D4. Cross-cohort conformal reliability for omics biomarkers
**Attraction.** Narrower, omics-specific version of D3.
**Outcome — DROPPED. Prior-art searched.** An active arXiv preprint (2607.17405) does
cross-cohort conformal reliability on sepsis omics. Too close to claim novelty against.

### D5. A trustworthiness benchmark for colorectal-cancer microbiome classifiers
**Attraction.** Benchmarks are publishable and useful.
**Outcome — DROPPED. Prior-art searched.** "CRC-TrustBench" already exists, and
benchmark papers are a weak fit for a methods contribution claim. Also, a benchmark
answers "which method wins", which is precisely the question this project ends up
arguing is underpowered at realistic K.

### D6. Random-effects pooling of per-cohort AUROCs with HKSJ correction
**Attraction.** Importing a mature meta-analysis tool into ML evaluation.
**Outcome — DROPPED as a standalone contribution. Prior-art searched.** DerSimonian–Laird
plus HKSJ pooling of per-cohort discrimination has been done. Retained as a *baseline
procedure* inside the eventual study rather than as the contribution. (It later turned
out that HKSJ is algebraically redundant under a Paule–Mandel τ² — see
`06_negative_and_null_results.md` — which is reported as a non-component.)

### D7. Batch-effect correction benchmarking for cross-cohort transfer
**Attraction.** Practically important.
**Outcome — DROPPED on reasoning (no search needed).** Dense existing benchmark
literature; also an evaluation-of-preprocessing paper, not a methods paper.

### D8. Federated learning for multi-cohort microbiome models
**Attraction.** Topical.
**Outcome — DROPPED on reasoning.** Infeasible to validate honestly without real
federation partners; a simulated federation adds nothing over pooled training.

### D9. Foundation-model embeddings for microbiome classification
**Attraction.** Fashionable.
**Outcome — DROPPED on reasoning.** Requires GPU; environment has none. Also a
"does a big model help" paper, not a methodological one.

### D10. Causal feature selection for microbiome–disease association
**Attraction.** High ceiling.
**Outcome — DROPPED on reasoning.** Causal identification from observational
case-control cohorts needs assumptions that these datasets cannot support; the honest
version of the paper would be a negative result about identifiability, which is a
different (and much harder) project than it first appears.

### D11. Sample-size / power planning for microbiome biomarker discovery
**Attraction.** Genuinely needed by practitioners.
**Outcome — PARTIALLY RETAINED.** Existing power tools target *per-sample* size for
association testing. The gap that survives is power in the *number of cohorts*, not the
number of samples. Folded into the selected project as one research question (RQ4)
rather than a standalone paper.

### D12. Calibration (not discrimination) transfer across cohorts
**Attraction.** Calibration degrades across sites more than AUROC does, and is
under-reported.
**Outcome — RETAINED AS SECONDARY.** Kept as a secondary outcome inside the selected
project (Brier score and ECE are computed per fold) but not as the headline, because the
headline claim has to be about the inferential protocol, not about one metric.

### D13. What does leave-one-cohort-out cross-validation actually estimate?
**Attraction.** The protocol is now *recommended practice* in multi-cohort omics, yet its
output is reported as if it were an ordinary cross-validation estimate with an ordinary
standard error. Two distinct estimands — the mean over a population of cohorts, and the
performance in the single next cohort — are routinely conflated.
**Outcome — SELECTED.** See `03_gap_analysis.md`. The anchor is explicit: Bates, Hastie &
Tibshirani (JASA) established what i.i.d. cross-validation estimates and how to do
inference on it; no analogous treatment exists for the *grouped* protocol, even though
grouped CV is what the omics field has been told to use.

### D14. Nested cross-validation bias in small-cohort omics
**Attraction.** Known problem, repeatedly rediscovered.
**Outcome — DROPPED.** Well covered for i.i.d. CV (including by the same Bates et al.
line of work). Retained only as a design constraint: all hyperparameter selection in this
project is nested and cohort-aware.

### D15. Reporting-standard audit of multi-cohort omics ML papers
**Attraction.** Easy to execute.
**Outcome — DROPPED on reasoning.** A survey, not a method; and a survey that asserts a
problem without quantifying it is weaker than an experiment that quantifies it.

### D16. Variance decomposition of cross-cohort performance spread
**Attraction.** When a paper reports "AUROC 0.81 ± 0.12 across cohorts", nobody knows how
much of the ±0.12 is genuine between-cohort heterogeneity and how much is finite-sample
noise in each cohort's own AUROC. The two have opposite implications: noise shrinks with
more samples, heterogeneity does not.
**Outcome — SELECTED, merged into D13.** This supplies the quantitative core (RQ2) and a
concrete decision rule for readers.

### D17. Deployment (train-size) bias of leave-one-cohort-out
**Attraction.** LOCO trains on K−1 cohorts but the deployed model trains on all K, so
LOCO is pessimistic by an amount nobody reports.
**Outcome — SELECTED, merged into D13** as RQ5. This direction was initially expected to
be negligible; a pilot showed it is ~0.04–0.05 AUROC at K=3, which is the same order as
the effect sizes papers claim to detect.

---

## Selection

D13 ∪ D16 ∪ D17, with D11 as RQ4 and D12 as a secondary outcome. The merged project is a
single coherent question — *what can and cannot be concluded from a leave-one-cohort-out
evaluation* — with each sub-question mapped to its own experiment.
