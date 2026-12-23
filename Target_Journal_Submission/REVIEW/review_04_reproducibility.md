# Review round 4 — Reviewer #4, reproducibility and research software

**Angle.** I ignore the science and try to run the thing. A paper whose availability
statement promises end-to-end reproduction has made a factual claim, and it is checkable.

**Overall.** The suite is in better shape than most submissions — pinned versions, a
hardware record, a real test suite, deterministic re-runs. It also shipped with a defect
that would have hurt the first reader who followed the README.

---

## R4.1 (MAJOR) `--mode quick` overwrote the published results in place

**Finding.** `RESULTS`, `FIGURES` and `TABLES` were fixed paths, independent of mode. The
README invites a reader to start with `python run_all.py --mode quick` to confirm the
pipeline runs. Doing so **overwrote `results/`, `figures/` and `tables/` with reduced-mode
output** — fewer seeds, smaller grids, fewer arms. The reader would then hold figures and
tables that silently disagree with the paper, with nothing to indicate why, and the
original numbers would be gone. For a paper about misread summary statistics, shipping an
artefact that quietly replaces its own evidence is the worst possible defect.

**Severity.** Major. It does not affect any reported number, but it would make the
reproduction claim false in practice for the most likely first action a reader takes.

**Fix applied.** Output directories are now **mode-dependent**: quick runs write to
`results_quick/`, `figures_quick/` and `tables_quick/`, and only `--mode full` writes the
directories the manuscript cites.

**Verified, not assumed.** `results/*.csv` were checksummed, a full `--mode quick` run was
executed to completion (exit 0, 63 s, 20 result files, 11 figures, 8 tables, all under
`*_quick/`), and every published checksum was re-verified unchanged afterwards. A
`--mode full` regeneration then reproduced 13 figures and 9 tables with the result files
still bit-identical.

---

## R4.2 (MAJOR, introduced by the fix above and caught before it shipped) Thirteen tests turned into silent skips

**Finding.** Implementing R4.1 required `ROOT` to be derived from the module's location
rather than hard-coded. The first attempt was off by one directory, so `PROCESSED` pointed
at a path that did not exist. Every data-dependent test is marked
`skipif(not HAVE_DATA)` — correct behaviour on a fresh checkout — so the suite went from
**43 passed** to **30 passed, 13 skipped** and still reported success.

This is the failure mode that matters most in a test suite: not a red test, but a green one
that has stopped testing anything. It was caught only because the skip count was compared
against the previous run.

**Fix applied.** Two changes. The path derivation is corrected (five levels, with a
`LOCO_ROOT` override). More importantly, a **non-skippable** test now asserts that
`PROCESSED` resolves to a real directory, with its docstring recording why it exists — so a
future path bug fails loudly instead of quietly disarming thirteen tests. Suite is back to
**44 passed, 0 skipped**.

---

## R4.3 (MODERATE) A half-applied refactor would have scattered one run across two directories

**Finding.** The first approach to R4.1 rebound module-level globals (`RESULTS`, …) at
startup. Seven modules import those names with `from ... import RESULTS`, which binds at
import time. The rebinding would have reached `runner.py` and nothing else, so a quick run
would have written some files to `results_quick/` and others into `results/` — silently
corrupting the published set while appearing to fix the problem.

**Fix applied.** The constants were replaced with accessor functions (`results_dir()`,
`figures_dir()`, `tables_dir()`, `logs_dir()`) across all eight files, so there is no
import-time binding to go stale. The reason is recorded in a comment at the definition so
the next person does not reintroduce the constant.

---

## R4.4 (MINOR) Startup ordering bug exposed by the same change

**Finding.** `run_all.py` called `ensure_dirs()` before `Config.load()`. Since the config
is what sets the output mode, the directories were created for the *previous* mode and the
first write then failed with `FileNotFoundError`.

**Fix applied.** Config is loaded first, then `ensure_dirs()`. Verified by a clean quick
run (exit 0).

---

## R4.5 Checks that passed with no defect found

- **Determinism.** `e2_decomposition` and `e5_ablation` were re-run from scratch and the
  output CSVs are **bit-identical** by MD5 to the committed ones.
- **Version pinning.** `requirements.txt` pins all twelve dependencies to the versions the
  results were produced with, with a note on the scikit-learn 1.10 API change the code
  targets. `environment.yml` is present.
- **Hardware record.** `results/hardware.json` records platform, CPU count, accelerator
  detection and library versions; the code detects CPU/CUDA/MPS rather than assuming
  NVIDIA.
- **Data integrity.** Both download scripts verify every file against the repositories'
  published MD5 manifests (35/35 and 3/3 verified).
- **Test coverage of the paper's own claims.** The HKSJ/Paule–Mandel identity asserted in
  §3.5 is enforced by a unit test, as is the DeLong covariance self-consistency relied on
  in §2.

---

## Verdict for this round

Two major defects, one shipped (R4.1) and one introduced while fixing it and caught before
shipping (R4.2), plus a refactor hazard avoided (R4.3) and an ordering bug (R4.4). All
verified by execution — the quick run, the full regeneration and the checksums were
actually performed, not reasoned about. Determinism, pinning and data integrity passed
without change.
