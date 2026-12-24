# Reproducibility audit

Everything below was executed, not asserted. Where something was not executed, it says so.

## 1 The pipeline runs end to end from a clean state

| Check | Result |
|---|---|
| `python run_all.py --mode quick` from a clean output tree | **exit 0, 82 s** |
| Outputs it produced | 20 CSVs, 11 figures, 8 tables under `results_quick/`, `figures_quick/`, `tables_quick/` |
| `python run_all.py --mode full --stages figures tables` | **exit 0** - 13 figures, 9 tables |
| Published `results/*.csv` after both runs | **byte-identical** (MD5 over all 21 files) |

Quick mode reduces only the amount of computation - fewer seeds, fewer model families,
fewer simulation replicates. It never changes a statistical procedure. Every number in the
manuscript comes from `--mode full`.

That the two modes write to different directories is not cosmetic. Until round 4 they did
not, and a quick smoke run silently overwrote the published results in place. The
separation is now enforced by code and the isolation is re-verified above by checksum.

## 2 Determinism

| Check | Result |
|---|---|
| `e2_decomposition.csv` re-run | MD5 identical |
| `e5_ablation.csv` re-run | MD5 identical |
| Seed-invariance of deterministic model families | asserted by the test suite, both directions |

The "both directions" matters. The suite asserts that deterministic families *are*
invariant to the seed **and** that the four stochastic families (`random_forest`,
`gradient_boost`, `elasticnet`, `logreg_l1`) *are not*. Only the second half catches the
real bug we hit: speed patches made three families seed-dependent while the code still
declared them deterministic, and a one-directional test passes happily through that.

## 3 Audits, all re-run against the current tree

| Audit | Command | Result |
|---|---|---|
| Claim-evidence | `scripts/audit_claims.py --strict` | **81/81 verified** |
| Internal consistency | `scripts/check_consistency.py --strict` | **0 problems** |
| Test suite | `pytest tests/` | **47 passed, 0 skipped** |
| Citations | `scripts/verify_citations.py` | **35 verified, 0 need attention**, 2 not machine-checkable |

`--strict` exits non-zero on any mismatch, so these are gates and not reports.

"0 skipped" is load-bearing. After the round-4 path refactor the suite reported "30 passed,
13 skipped" and exited 0; the skips were a broken `PROCESSED` path, not an intentional
condition. A non-skippable test now asserts that path resolves.

## 4 Data provenance

| Source | Pinning | Verification |
|---|---|---|
| MicrobiomeHD | Zenodo DOI `10.5281/zenodo.1146764`, CC BY-NC 4.0 | all **35** files MD5-checked against the published manifest |
| Wirbel et al. | Zenodo DOI `10.5281/zenodo.3517209`, CC BY 4.0 | all **3** files MD5-checked |

Both are public. No access request, licence or credential is needed to reproduce this work.
Download scripts are included and re-verify the MD5s on every run.

## 5 Environment, as recorded by the code

```
Linux-6.18.44-fc-v5705-x86_64-with-glibc2.39   python 3.13.18   x86_64   4 CPU cores
numpy 2.5.3   scipy 1.18.1   scikit-learn 1.10.0   pandas 3.0.5   matplotlib 3.11.2   joblib 1.6.0
device: cpu   torch: not installed
```

Hardware is auto-detected (CPU / CUDA / MPS); nothing assumes NVIDIA, and the full study
runs on four CPU cores. `results/hardware.json` records the platform, versions and the git
commit on every run.

## 6 A second environment

The earlier version of this audit listed "no second environment" as unverified. It has now
been tested. A fresh virtualenv was built with deliberately different library versions and
the work re-run against it.

| | Reported results | Second environment |
|---|---|---|
| numpy | 2.5.3 | **2.3.5** |
| scipy | 1.18.1 | **1.16.3** |
| pandas | 3.0.5 | **2.3.3** |
| scikit-learn | 1.10.0 | 1.10.0 (pinned - see below) |

| Check | Result |
|---|---|
| E2 decomposition (statistics layer), 432 rows, all numeric columns | **bit-identical; MD5 of the CSV equal** |
| E1 LOCO (model-fitting layer), 24 folds, AUROC and DeLong variance | **max absolute difference 0.000e+00** |

So neither the statistical layer nor the model-fitting layer depends on the numpy/scipy/
pandas versions in that range. BLAS-level drift, the most likely source of last-digit
differences, did not materialise.

**One real finding.** Running against scikit-learn 1.7.2 **fails outright**:
`LogisticRegression.__init__() got an unexpected keyword argument 'alpha'`. The 1.10 API
replaced `C`/`penalty` with `alpha`/`l1_ratio`, and the code targets the new one.
`requirements.txt` already pins `scikit-learn==1.10.0` and carries a note saying exactly
this, so the pin is documented rather than defective - but it had never been *tested*, and
it is now confirmed load-bearing rather than merely cautious. A reader on an older
scikit-learn gets an immediate, legible crash rather than silently different numbers, which
is the better of the two failure modes.

## 7 What is still **not** verified

1. **No second machine.** Everything ran on one Linux x86_64 container. A different OS or
   CPU architecture is untested.
2. **No container image is shipped.** Dependencies are pinned in `requirements.txt`, which
   is weaker than an image digest.
3. **Wall-clock for the full study is not recorded end to end.** It was built up over many
   partial runs, so the honest statement is "hours on 4 CPU cores", not a measured figure.
4. **`run_summary_full.json` reflects the most recent partial run**, not one single
   whole-study invocation.
5. **The cross-environment check covered E1 (quick) and E2**, not all twelve experiments.
   Those two exercise both layers - model fitting and the interval statistics - but a
   difference confined to another experiment would not have been caught.

---

## 8 A third environment, a second interpreter, and a defect in the published files

### 8.1 Python 3.12 as well as 3.13

The second-environment test in §6 varied the libraries but not the interpreter. A third
environment was therefore built on **Python 3.12.3** with the exact pinned stack
(numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, scikit-learn 1.10.0, joblib 1.6.0). The
decomposition and the model-fitting layer were recomputed there.

### 8.2 What that attempt found: the pin has an unstated Python floor

The first attempt was on **Python 3.11**, and it failed outright: numpy 2.5.3 publishes
no wheel for 3.11, so `pip install -r requirements.txt` cannot resolve. A reader on 3.11
would have met a resolver error with nothing in the file to explain it. `requirements.txt`
now states **requires Python >= 3.12**, and the floor is a fact about the pins rather than
about the code.

### 8.3 What it found next: four decimal places is not enough for a variance

Recomputing τ̂ on 3.12 from the published per-fold CSV disagreed with the published τ̂ by
up to **1.17 × 10⁻²** — far too large for a floating-point difference. The cause was not
the interpreter. `save_table` wrote every result file with `float_format="%.4f"`, which is
ample for an AUROC and destructive for a DeLong variance of order 10⁻³:

| file | variances with ≤ 2 significant figures | written as exactly 0.0000 |
|---|---|---|
| `e1_loco_folds.csv` (n = 720) | 97.1% | **40** |
| `e13_tb_folds.csv` (n = 144) | 100% | **6** |

This is worse than an inconvenience for readers, and an earlier draft of this section
said it was not — that claim was wrong and is corrected here. Quantities computed and
written **within** one experiment were unaffected, because they never round-trip. But
experiments that read another experiment's CSV **did** consume the rounded values. The
power analysis of §3.6 is one: recomputed at full precision, the measured between-cohort
SD of the method difference moves from 0.0219 to **0.0178**, and every quantity derived
from it moves with it. Those numbers were wrong in the earlier draft, and §3.6, the
abstract and the Key Points have been corrected.

A reader recomputing the decomposition from the released per-fold files would also have
been dividing by zeros that are an artefact of the file format — in a paper whose entire
argument is that people should recompute these quantities for themselves.

`save_table` now writes `%.10g`, which keeps *significant* figures rather than decimal
places, and **every experiment was re-run from scratch** so that the released files carry
the precision the analysis actually used.

### 8.3.1 A second, larger defect the re-run exposed

Re-running everything also revealed that the published §3.6 had been computed from
**seed 0 alone**. E6 reads whatever prediction files E1 has left in `results/predictions/`,
and at the time it was last run only the seed-0 files existed. It did not fail, warn, or
record that it had seen a third of the corpus: it simply analysed 168 model-family pairs
instead of 312 and reported the result as the whole analysis.

Corrected, with all five seeds and full precision, the conclusion is **stronger**, not
weaker: the share of observed between-family differences falling below the difference
detectable at their own cohort count rises from 75% to **86%**, and the median absolute
difference falls from 0.048 to 0.031. We report it because it was wrong, not because the
correction is favourable.

E6 now counts the prediction files that E1 should have written and **aborts** if any is
missing, rather than quietly analysing what it finds. A stale, partial input that produces
a plausible number is precisely the failure this paper is about, and the code had it.

### 8.4 Containers

A container recipe was considered and not shipped. The Docker daemon is unavailable in
this environment, so an image definition could be written but not built or tested, and an
untested Dockerfile in a reproducibility package is a liability rather than an asset. Two
interpreters and two library sets, all verified, are offered instead.
