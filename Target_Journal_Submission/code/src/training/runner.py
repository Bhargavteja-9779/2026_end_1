"""Shared experiment infrastructure: configuration, seeding, IO, hardware detection.

Design rules enforced here:
  * every experiment writes machine-readable results (CSV/JSON) that the manuscript
    tables and figures are generated from - no number is ever typed by hand;
  * every stochastic step takes its seed from the configuration, and seeds are fixed
    in advance (config/default.yaml), never chosen after seeing results;
  * ``quick`` mode reduces only the *amount* of computation (seeds, grid sizes,
    simulation replicates), never the correctness of a procedure.
"""
from __future__ import annotations

import json
import logging
import os
import platform
import subprocess
import sys
import time
from dataclasses import dataclass, field, asdict

import numpy as np
import yaml

# runner.py lives at <ROOT>/Target_Journal_Submission/code/src/training/runner.py, so
# ROOT is five directories up. Set LOCO_ROOT to override.
ROOT = os.environ.get("LOCO_ROOT") or os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
PKG = f"{ROOT}/Target_Journal_Submission"
PROCESSED = f"{ROOT}/data/processed"

# Output directories are MODE-DEPENDENT, so that a reduced run can never overwrite the
# results the manuscript is written from.
#
# `quick` mode exists so a reader can confirm the pipeline runs end to end in minutes.
# Writing its reduced output into `results/` would silently replace the published
# full-mode numbers with numbers from fewer seeds and smaller grids, and the reader would
# have figures that disagree with the paper and no way to see why. Quick runs therefore
# write to `results_quick/`, `figures_quick/` and `tables_quick/`, and only `--mode full`
# writes the directories the manuscript cites.
# Accessed through functions, never as module constants: a constant imported with
# ``from ... import RESULTS`` is bound at import time, so a later mode switch would reach
# some modules and not others and scatter one run across two directories.
_SUFFIX = {"full": "", "quick": "_quick"}
_MODE = "full"


def set_output_mode(mode: str) -> None:
    """Point the output directories at the given mode. Called once, at startup."""
    global _MODE
    if mode not in _SUFFIX:
        raise ValueError(f"unknown mode {mode!r}; expected one of {sorted(_SUFFIX)}")
    _MODE = mode


def results_dir() -> str:
    return f"{PKG}/results{_SUFFIX[_MODE]}"


def figures_dir() -> str:
    return f"{PKG}/figures{_SUFFIX[_MODE]}"


def tables_dir() -> str:
    return f"{PKG}/tables{_SUFFIX[_MODE]}"


def logs_dir() -> str:
    return f"{results_dir()}/experiment_logs"


@dataclass
class Config:
    mode: str = "full"
    seeds: list[int] = field(default_factory=lambda: [0, 1, 2, 3, 4])
    tasks: list[str] = field(default_factory=list)
    models: list[str] = field(default_factory=list)
    transform: str = "log"
    transforms: list[str] = field(default_factory=lambda: ["log", "clr", "rank"])
    min_prevalence: float = 0.05
    nested_selection: bool = True
    tau2_method: str = "paule_mandel"
    tau2_methods: list[str] = field(default_factory=lambda: ["dersimonian_laird", "paule_mandel", "reml"])
    alpha: float = 0.05
    n_sim_power: int = 2000
    n_sim_coverage: int = 500
    n_boot: int = 4000
    learning_curve_draws: int = 10
    n_jobs: int = 4
    bounded_intervals: bool = True

    @staticmethod
    def load(path: str, mode: str | None = None) -> "Config":
        with open(path) as fh:
            raw = yaml.safe_load(fh) or {}
        base = raw.get("default", {})
        if mode and mode in raw:
            base = {**base, **raw[mode]}
        cfg = Config(**base)
        if mode:
            cfg.mode = mode
        set_output_mode(cfg.mode)
        return cfg

    def dump(self, path: str) -> None:
        with open(path, "w") as fh:
            json.dump(asdict(self), fh, indent=1)


# --------------------------------------------------------------------------- #
# environment / provenance
# --------------------------------------------------------------------------- #
def hardware_info() -> dict:
    """Detect available compute without assuming any particular accelerator."""
    info = {
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "processor": platform.processor() or platform.machine(),
        "cpu_count": os.cpu_count(),
        "device": "cpu",
    }
    try:
        import torch  # optional; this study needs no GPU
        if torch.cuda.is_available():
            info["device"] = "cuda"
            info["device_name"] = torch.cuda.get_device_name(0)
        elif getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
            info["device"] = "mps"
    except Exception:
        info["torch"] = "not installed"
    try:
        import sklearn, scipy, pandas
        info["versions"] = {"numpy": np.__version__, "scipy": scipy.__version__,
                            "scikit-learn": sklearn.__version__, "pandas": pandas.__version__}
    except Exception:
        pass
    try:
        info["git_commit"] = subprocess.run(
            ["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True,
            timeout=10).stdout.strip() or "unknown"
    except Exception:
        info["git_commit"] = "unknown"
    return info


def set_global_seed(seed: int) -> None:
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def get_logger(name: str) -> logging.Logger:
    os.makedirs(logs_dir(), exist_ok=True)
    lg = logging.getLogger(name)
    if lg.handlers:
        return lg
    lg.setLevel(logging.INFO)
    fh = logging.FileHandler(os.path.join(logs_dir(), f"{name}.log"))
    sh = logging.StreamHandler(sys.stdout)
    fmt = logging.Formatter("%(asctime)s %(name)s %(levelname)s %(message)s")
    for h in (fh, sh):
        h.setFormatter(fmt); lg.addHandler(h)
    return lg


def ensure_dirs() -> None:
    for d in (results_dir(), figures_dir(), tables_dir(), logs_dir()):
        os.makedirs(d, exist_ok=True)


def save_table(df, name: str, float_fmt: str = "%.10g") -> str:
    """Persist a result table as CSV (machine-readable source for the manuscript).

    The format keeps *significant* figures, not decimal places. It used to be "%.4f",
    which is fine for an AUROC and destructive for a variance: DeLong variances here are
    around 1e-3, so four decimal places left one or two significant figures, and 40 of
    the 720 LOCO variances were written as exactly 0.0000. The published numbers were
    never affected - they are computed in memory and only then written - but a reader
    recomputing tau-squared from the published per-fold CSV would have been dividing by
    zeros that are an artefact of the file format. Significant figures fix that.
    """
    ensure_dirs()
    path = os.path.join(results_dir(), f"{name}.csv")
    df.to_csv(path, index=False, float_format=float_fmt)
    return path


def save_json(obj, name: str) -> str:
    ensure_dirs()
    path = os.path.join(results_dir(), f"{name}.json")
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, default=float)
    return path


def load_task_cohorts(task: str):
    """Load every cached cohort belonging to a task, in a deterministic order."""
    import glob
    from ..data.microbiomehd import load_cached
    files = sorted(glob.glob(os.path.join(PROCESSED, f"{task}__*.npz")))
    return [load_cached(f) for f in files]


class Timer:
    def __enter__(self):
        self.t0 = time.time(); return self

    def __exit__(self, *a):
        self.seconds = time.time() - self.t0
