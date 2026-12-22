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

ROOT = "/home/user/2026_end_1"
PKG = f"{ROOT}/Target_Journal_Submission"
RESULTS = f"{PKG}/results"
FIGURES = f"{PKG}/figures"
TABLES = f"{PKG}/tables"
LOGS = f"{RESULTS}/experiment_logs"
PROCESSED = f"{ROOT}/data/processed"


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
    os.makedirs(LOGS, exist_ok=True)
    lg = logging.getLogger(name)
    if lg.handlers:
        return lg
    lg.setLevel(logging.INFO)
    fh = logging.FileHandler(os.path.join(LOGS, f"{name}.log"))
    sh = logging.StreamHandler(sys.stdout)
    fmt = logging.Formatter("%(asctime)s %(name)s %(levelname)s %(message)s")
    for h in (fh, sh):
        h.setFormatter(fmt); lg.addHandler(h)
    return lg


def ensure_dirs() -> None:
    for d in (RESULTS, FIGURES, TABLES, LOGS):
        os.makedirs(d, exist_ok=True)


def save_table(df, name: str, float_fmt: str = "%.4f") -> str:
    """Persist a result table as CSV (machine-readable source for the manuscript)."""
    ensure_dirs()
    path = os.path.join(RESULTS, f"{name}.csv")
    df.to_csv(path, index=False, float_format=float_fmt)
    return path


def save_json(obj, name: str) -> str:
    ensure_dirs()
    path = os.path.join(RESULTS, f"{name}.json")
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
