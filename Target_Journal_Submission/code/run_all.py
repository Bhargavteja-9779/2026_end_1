#!/usr/bin/env python3
"""Reproduce the whole study.

    python run_all.py --mode quick     # fast pipeline check (minutes)
    python run_all.py --mode full      # the complete experiment (hours on 4 CPU cores)

`quick` reduces only the amount of computation - fewer seeds, fewer model families,
fewer simulation replicates - never the correctness of any statistical procedure. Any
number that appears in the manuscript comes from `--mode full`.

Stages
  0  build cached cohort matrices from the downloaded raw data
  E1 leave-one-cohort-out evaluation + pooled-CV contrast          (RQ1 inputs)
  E2 variance decomposition and interval widths                    (RQ2)
  E3 coverage on real data, nested cohort hold-out                 (RQ3)
  E4 coverage in simulation against known ground truth             (RQ3)
  E5 component ablation of the proposed interval                   (Phase 14)
  E6 observed effect sizes, power surface, design table            (RQ4)
  E7 robustness and sensitivity analyses                           (RQ5)
  E9 error analysis of mispredicted cohorts                        (Phase 18)
  E10 computational cost                                           (Phase 12)
  E11 coverage under AUROC-level heterogeneity                     (RQ3 robustness)
  E12 full component search: can anything beat the simple interval? (RQ3)
  E13 replication of the whole comparison on a transcriptomic corpus
  E15 cohort count vs coverage WITHIN one task (de-confounds section 3.3)
  F  figures and tables, regenerated from the result files only
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from src.training.runner import (Config, results_dir, ensure_dirs, get_logger,
                                 hardware_info, save_json)

LOG = get_logger("run_all")
STAGES = ["e1", "e2", "e3", "e4", "e5", "e6", "e7", "e8", "e9", "e10", "e11", "e12", "e13",
          "e15", "figures"]
#: E14 queries Europe PMC live, so it is deliberately NOT in the default pipeline: it
#: would make an offline run fail, and its counts grow as the literature does. Run it
#: explicitly with `--stages e14`. The released CSVs pin what was measured, with the
#: access date in each row.
OPTIONAL_STAGES = ["e14"]


def _build_datasets() -> None:
    """Stage 0: raw archives -> cached per-cohort matrices."""
    script = os.path.join(HERE, "scripts", "build_datasets.py")
    LOG.info("stage 0: building cached datasets")
    subprocess.run([sys.executable, script], check=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["quick", "full"], default="full")
    ap.add_argument("--stages", nargs="*", default=STAGES,
                    help=f"subset of: {' '.join(STAGES)} "
                         f"(also available, needs network: {' '.join(OPTIONAL_STAGES)})")
    ap.add_argument("--skip-build", action="store_true",
                    help="assume data/processed/ already holds the cached cohorts")
    ap.add_argument("--config", default=os.path.join(HERE, "config", "default.yaml"))
    args = ap.parse_args()

    # Load the config FIRST: it sets the output mode, and so decides which directories
    # ensure_dirs() must create. Creating them before the mode is known made the
    # directories for the previous mode and then failed on the first write.
    cfg = Config.load(args.config, args.mode)
    ensure_dirs()
    cfg.dump(os.path.join(results_dir(), f"config_{args.mode}.json"))
    save_json(hardware_info(), "hardware")
    LOG.info("mode=%s tasks=%s models=%s seeds=%s",
             cfg.mode, cfg.tasks, cfg.models, cfg.seeds)

    if not args.skip_build:
        _build_datasets()

    summary, t_start = {}, time.time()
    for stage in args.stages:
        t0 = time.time()
        LOG.info("=== stage %s ===", stage)
        try:
            if stage == "e1":
                from experiments.e1_loco_main import run as r
            elif stage == "e2":
                from experiments.e2_decomposition import run as r
            elif stage == "e3":
                from experiments.e3_coverage_real import run as r
            elif stage == "e4":
                from experiments.e4_coverage_sim import run as r
            elif stage == "e5":
                from experiments.e5_ablation import run as r
            elif stage == "e6":
                from experiments.e6_power_design import run as r
            elif stage == "e7":
                from experiments.e7_robustness import run as r
            elif stage == "e8":
                from experiments.e8_learning_curve import run as r
            elif stage == "e9":
                from experiments.e9_error_analysis import run as r
            elif stage == "e10":
                from experiments.e10_efficiency import run as r
            elif stage == "e11":
                from experiments.e11_auroc_level_sim import run as r
            elif stage == "e12":
                from experiments.e12_component_search import run as r
            elif stage == "e13":
                from experiments.e13_transcriptome_replication import run as r
            elif stage == "e15":
                from experiments.e15_within_task_k import run as r
            elif stage == "e14":
                # Literature survey; needs network. Not in STAGES - see OPTIONAL_STAGES.
                import importlib.util
                _p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  "scripts", "practice_survey.py")
                _sp = importlib.util.spec_from_file_location("practice_survey", _p)
                _m = importlib.util.module_from_spec(_sp)
                _sp.loader.exec_module(_m)

                def r(c):
                    return {"exit": _m.main()}
            elif stage == "figures":
                from src.visualization.figures import run as _rf
                from src.visualization.tables import run as _rt

                def r(c):
                    return {"figures": _rf(c), "tables": _rt(c)}
            else:
                LOG.warning("unknown stage %s, skipped", stage); continue
            out = r(cfg)
            summary[stage] = {"status": "ok", "seconds": round(time.time() - t0, 1),
                              "result": out}
        except Exception as exc:                      # failures are recorded, not hidden
            LOG.exception("stage %s FAILED", stage)
            summary[stage] = {"status": "failed", "seconds": round(time.time() - t0, 1),
                              "error": f"{type(exc).__name__}: {exc}"}
        LOG.info("stage %s finished in %.1fs", stage, time.time() - t0)

    summary["_total_seconds"] = round(time.time() - t_start, 1)
    summary["_mode"] = args.mode
    save_json(summary, f"run_summary_{args.mode}")
    print(json.dumps(summary, indent=1, default=str))
    failed = [s for s, v in summary.items() if isinstance(v, dict) and v.get("status") == "failed"]
    if failed:
        LOG.error("stages failed: %s", failed)
        sys.exit(1)


if __name__ == "__main__":
    main()
