# Cross-cohort inference for omics machine learning

Code and experiments for the manuscript *"What does leave-one-cohort-out
cross-validation estimate? Calibrated inference for cross-cohort generalisation of
omics classifiers"*.

Everything the manuscript reports is produced by `run_all.py` and written to
`results/`, `figures/` and `tables/`. No number in the manuscript is typed by hand:
each table and figure is generated from the machine-written CSV/JSON result files.

---

## 1. What this code does

Multi-cohort omics studies increasingly evaluate classifiers by **leave-one-cohort-out
(LOCO)** cross-validation and summarise the result as a mean and a standard deviation
across cohorts. This code asks what that summary actually estimates, and provides a
calibrated alternative:

| Module | Purpose |
|---|---|
| `src/evaluation/metrics.py` | AUROC, its DeLong sampling variance, and the DeLong covariance between two AUROCs measured on the same cohort |
| `src/evaluation/loco.py` | LOCO engine, cohort-ignorant pooled-CV contrast, cohort learning curve, deployment (train-size) correction |
| `src/statistics/decomposition.py` | Splits observed cross-cohort spread into heterogeneity (τ²) and within-cohort sampling noise; DerSimonian–Laird, Paule–Mandel and REML estimators |
| `src/statistics/intervals.py` | Six next-cohort interval procedures, including the proposed one and its ablatable form |
| `src/statistics/comparison.py` | Paired cross-cohort method comparison: paired t, Wilcoxon, sign-flip permutation, random-effects test with correlation-aware variances |
| `src/statistics/power.py` | Monte-Carlo power, minimum detectable effect, cohorts required |
| `src/simulation/generator.py` | Hierarchical cohort simulator with **known** next-cohort ground truth |

## 2. Requirements

Python 3.13, about 4 CPU cores, ~4 GB RAM, ~3 GB disk for the raw data. **No GPU is
needed**; `src/training/runner.py` detects CPU / CUDA / Apple-Silicon MPS and records
what it found, but every experiment here is CPU-only.

```bash
pip install -r requirements.txt
```

or

```bash
conda env create -f environment.yml && conda activate cohort-inference
```

`requirements.txt` is pinned to the exact versions the reported results were produced
with. Two pins matter: **scikit-learn 1.10** changed the `LogisticRegression` API
(`alpha`/`l1_ratio` replace `C`/`penalty`) and deprecated `SVC(probability=True)`; the
code targets that API and will raise `TypeError` on older versions.

## 3. Getting the data

Both datasets are public and are downloaded by scripts; neither is redistributed here.
Both downloaders verify the Zenodo MD5 of every file.

```bash
python scripts/download_microbiomehd.py     # Zenodo 10.5281/zenodo.1146764  (~165 MB)
python scripts/download_wirbel.py           # Zenodo 10.5281/zenodo.3517209  (~128 MB)
```

Then unpack the MicrobiomeHD archives (OTU tables, metadata and RDP taxonomies only):

```bash
cd data/raw/microbiomehd
for f in *_results.tar.gz; do
  tar xzf "$f" -C ../../interim/mhd --wildcards \
    '*/*.otu_table.100.denovo' '*/*.metadata.txt' \
    '*/RDP/RDP_classifications.denovo.txt' '*/README.txt'
done
```

| Dataset | Source | Licence | Used as |
|---|---|---|---|
| MicrobiomeHD | Duvallet et al. 2017, Zenodo 10.5281/zenodo.1146764 | CC BY-NC 4.0 | 16S amplicon, genus level; 5 disease tasks |
| Wirbel et al. CRC meta-analysis | Wirbel et al. 2019, Zenodo 10.5281/zenodo.3517209 | CC BY 4.0 | shotgun mOTUs2 species; 9 CRC cohorts |

MicrobiomeHD is CC BY-**NC**: non-commercial research use only.

## 4. Building the cohort matrices

```bash
python scripts/build_datasets.py            # writes data/processed/*.npz + cohort_summary.csv
```

16S OTUs are study-specific and cannot be compared across cohorts, so counts are
collapsed to **genus** using the shipped RDP assignments at the RDP default bootstrap
confidence of 0.5; the retained read fraction is recorded per cohort. Within a task all
cohorts are aligned to the **union** of genera, so no cohort's features are dropped.
Samples with fewer than 100 reads are removed.

Cohorts are case/control contrasts. Ambiguous intermediate groups (`nonCRC`, `nonCDI`,
`postFMT_CDI`, `OW`, `IBDundef`, `nonNASH-OB`) are excluded **before** any model is
fitted; the exclusions are listed in `src/data/registry.py`.

## 5. Running the study

```bash
python run_all.py --mode quick                 # pipeline check, a few minutes
python run_all.py --mode full                  # the complete study
python run_all.py --mode full --skip-build     # reuse data/processed/
python run_all.py --mode full --stages e2 e3 figures
```

`quick` reduces only the amount of computation (fewer seeds, model families and
simulation replicates). **Every number in the manuscript comes from `--mode full`.**

Stages: `e1` LOCO + pooled contrast · `e2` variance decomposition · `e3` coverage on
real data · `e4` coverage in simulation · `e5` component ablation · `e6` effect sizes,
power and design · `e7` robustness · `e9` error analysis · `e10` cost · `figures`
figures and tables.

Outputs: `results/*.csv`, `results/*.json`, `results/predictions/`,
`results/experiment_logs/`, `figures/*.{pdf,png}`, `tables/*.{csv,md}`.
`results/hardware.json` records the interpreter, library versions and git commit;
`results/run_summary_full.json` records per-stage status and run time, including any
stage that failed.

## 6. Tests

```bash
python -m pytest tests/ -q
```

`tests/test_statistics.py` checks correctness against reference implementations: AUROC
and average precision agree with scikit-learn to 1e-12 (ties included), the DeLong
variance agrees with a 4000-sample stratified bootstrap, the DeLong self-covariance
equals the variance exactly, τ² is ≈0 when the spread is pure noise and recovers a
known τ² when it is not, type-I error sits at the nominal level, and power increases
with the number of cohorts.

`tests/test_reproducibility.py` checks the leakage and reproducibility claims: cohorts
are disjoint, the evaluated cohort never appears in the training matrix (verified by
sample counts), preprocessing does not refit at transform time, row-wise transforms
cannot leak, and every non-stochastic model family reproduces its LOCO AUROCs
**bitwise** across seeds. Tests needing the data skip cleanly if it is absent.

## 7. Reproducing a specific manuscript number

Every table and figure names its source file.

| Manuscript item | Generated from |
|---|---|
| Table 1 cohorts | `results/cohort_summary.csv` |
| Table 2 variance decomposition | `results/e2_decomposition.csv` |
| Table 3 coverage, real data | `results/e3_coverage_real.csv` |
| Table 4 coverage, simulation | `results/e4_coverage_sim_summary.csv` |
| Table 5 ablation | `results/e5_ablation_summary.csv` |
| Tables 6–7 design | `results/e6_design.csv` |
| Table 8 cost | `results/e10_efficiency.csv` |
| Figures 1–12 | `src/visualization/figures.py`, from the files above |

To regenerate every figure and table without recomputing:

```bash
python run_all.py --mode full --skip-build --stages figures
```

## 8. Determinism

All seeds are fixed in `config/default.yaml` before any experiment runs and are never
changed after inspecting results. Only `random_forest` is seed-dependent (checked by
test); multi-seed runs are therefore restricted to it, and the exact seed invariance of
the other families is part of the test suite. Simulation seeds derive deterministically
from the replicate index, so any replicate can be reproduced in isolation.
