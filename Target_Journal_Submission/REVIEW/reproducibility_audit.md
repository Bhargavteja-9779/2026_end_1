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

## 6 What is **not** verified

1. **No second machine.** Everything ran on one Linux x86_64 container. Cross-platform
   reproducibility - macOS, Windows, a different BLAS - is untested. BLAS differences are
   the most likely source of last-digit drift in the AUROC values.
2. **No second environment.** Library versions are recorded but the results were not
   re-derived under a different set.
3. **No container image is shipped.** Dependencies are pinned in `requirements.txt`, which
   is weaker than an image digest.
4. **Wall-clock for the full study is not recorded end to end.** It was built up over many
   partial runs, so the honest statement is "hours on 4 CPU cores", not a measured figure.
5. **`run_summary_full.json` reflects the most recent partial run**, not one single
   whole-study invocation.
