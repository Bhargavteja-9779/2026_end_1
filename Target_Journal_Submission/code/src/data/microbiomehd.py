"""Loader for MicrobiomeHD (Duvallet et al. 2017), Zenodo DOI 10.5281/zenodo.1146764.

Each MicrobiomeHD study ships a de-novo OTU table (OTUs are study-specific, so they
are *not* comparable across studies), an RDP taxonomic classification per OTU, and a
sample metadata table with a ``DiseaseState`` column.

To obtain a feature space that is shared across cohorts the OTU counts are collapsed
to **genus** level using the RDP assignment, keeping only assignments whose RDP
bootstrap confidence is at or above ``genus_confidence`` (default 0.5, the RDP
default). OTUs without a confident genus assignment are discarded, and the discarded
fraction is recorded per cohort so that it can be reported.

Licence note: MicrobiomeHD is distributed under CC BY-NC 4.0. It is used here for
non-commercial academic research and is *not* redistributed with this code; the
download script fetches it from Zenodo.
"""
from __future__ import annotations

import csv
import glob
import json
import os
import re
from dataclasses import dataclass, field, asdict

import numpy as np
import pandas as pd

# Controls are coded 'H' in most MicrobiomeHD studies and 'nonIBD' in the IBD studies.
CONTROL_LABELS = {"H", "nonIBD"}


@dataclass
class Cohort:
    """One study/cohort: samples x genera relative abundance plus labels."""
    name: str
    task: str
    X: np.ndarray                      # n_samples x n_features, relative abundance
    y: np.ndarray                      # n_samples, 1 = case, 0 = control
    features: list[str]
    sample_ids: list[str]
    depth: np.ndarray                  # per-sample total read count before TSS
    meta: dict = field(default_factory=dict)

    @property
    def n(self) -> int:
        return len(self.y)

    @property
    def n_pos(self) -> int:
        return int(self.y.sum())

    @property
    def n_neg(self) -> int:
        return int((1 - self.y).sum())

    def summary(self) -> dict:
        return {"cohort": self.name, "task": self.task, "n": self.n,
                "n_case": self.n_pos, "n_control": self.n_neg,
                "prevalence": round(self.n_pos / self.n, 4),
                "n_features": len(self.features),
                "median_depth": float(np.median(self.depth)),
                **{k: v for k, v in self.meta.items() if isinstance(v, (str, int, float))}}


# --------------------------------------------------------------------------- #
# parsing helpers
# --------------------------------------------------------------------------- #
def parse_rdp_genus(path: str, confidence: float = 0.5) -> dict[str, str]:
    """Map OTU id -> genus name, for assignments at/above the confidence cutoff.

    RDP line layout: ``otu_id <tab> <tab> (name, rank, confidence) triples...``
    """
    out: dict[str, str] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            otu = parts[0].strip()
            fields = [p for p in parts[1:] if p != ""]
            # walk triples looking for the genus rank
            for i in range(len(fields) - 2):
                if fields[i + 1].strip().lower() == "genus":
                    try:
                        conf = float(fields[i + 2])
                    except ValueError:
                        break
                    if conf >= confidence:
                        name = fields[i].strip().strip('"').strip()
                        if name:
                            out[otu] = name
                    break
    return out


def _read_metadata(path: str) -> pd.DataFrame:
    with open(path, encoding="utf-8", errors="replace") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    df = pd.DataFrame(rows)
    df.columns = [c.strip() for c in df.columns]
    return df


def _disease_col(df: pd.DataFrame) -> str:
    for c in df.columns:
        if c.strip().lower() == "diseasestate":
            return c
    raise KeyError("no DiseaseState column")


def _id_columns(df: pd.DataFrame) -> list[str]:
    """Candidate sample-identifier columns, most likely first."""
    pref = [c for c in df.columns if re.search(r"sample\s*id", c, re.I)]
    pref += [c for c in df.columns if re.search(r"subject\s*id", c, re.I)]
    pref += [c for c in df.columns if re.search(r"\bid\b", c, re.I)]
    seen, out = set(), []
    for c in pref + list(df.columns):
        if c not in seen:
            seen.add(c); out.append(c)
    return out


# --------------------------------------------------------------------------- #
# main loader
# --------------------------------------------------------------------------- #
def load_study(study_dir: str, case_labels: set[str], task: str,
               genus_confidence: float = 0.5,
               min_depth: int = 100) -> Cohort | None:
    """Load one MicrobiomeHD study as a genus-level Cohort.

    Returns None when the study cannot yield a usable two-class cohort.
    """
    otu_files = glob.glob(os.path.join(study_dir, "*.otu_table.100.denovo"))
    meta_files = glob.glob(os.path.join(study_dir, "*.metadata.txt"))
    rdp_files = glob.glob(os.path.join(study_dir, "RDP", "RDP_classifications.denovo.txt"))
    if not (otu_files and meta_files and rdp_files):
        return None

    counts = pd.read_csv(otu_files[0], sep="\t", index_col=0, low_memory=False)
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    meta = _read_metadata(meta_files[0])
    dcol = _disease_col(meta)

    # choose the metadata id column that best matches the OTU table columns
    otu_samples = set(map(str, counts.columns))
    best_col, best_ov = None, -1
    for c in _id_columns(meta):
        ov = len(otu_samples & set(meta[c].astype(str)))
        if ov > best_ov:
            best_col, best_ov = c, ov
    if best_ov < 10:
        return None

    meta = meta.copy()
    meta["_sid"] = meta[best_col].astype(str)
    meta["_state"] = meta[dcol].astype(str).str.strip()
    meta = meta[meta["_state"].isin(CONTROL_LABELS | set(case_labels))]
    meta = meta.drop_duplicates("_sid")

    shared = [s for s in map(str, counts.columns) if s in set(meta["_sid"])]
    if len(shared) < 10:
        return None
    counts = counts.loc[:, shared]
    meta = meta.set_index("_sid").loc[shared]

    # collapse OTUs to genus
    otu2genus = parse_rdp_genus(rdp_files[0], confidence=genus_confidence)
    genus = pd.Series({o: otu2genus.get(str(o)) for o in counts.index})
    assigned = genus.notna()
    total_reads = counts.sum().sum()
    kept_reads = counts.loc[assigned.values].sum().sum()
    g = counts.loc[assigned.values].groupby(genus[assigned].values).sum()   # genera x samples

    depth = g.sum(axis=0).to_numpy(dtype=float)
    keep = depth >= min_depth
    g = g.loc[:, keep]
    depth = depth[keep]
    meta = meta.loc[g.columns]
    if g.shape[1] < 10:
        return None

    rel = (g / g.sum(axis=0)).T                                            # samples x genera
    y = meta["_state"].isin(case_labels).astype(int).to_numpy()
    if len(np.unique(y)) < 2:
        return None

    return Cohort(
        name=os.path.basename(study_dir).replace("_results", ""),
        task=task,
        X=rel.to_numpy(dtype=float),
        y=y,
        features=[str(c) for c in rel.columns],
        sample_ids=[str(i) for i in rel.index],
        depth=depth,
        meta={"source": "MicrobiomeHD", "doi": "10.5281/zenodo.1146764",
              "genus_confidence": genus_confidence,
              "reads_assigned_frac": round(float(kept_reads / total_reads), 4),
              "n_otus": int(counts.shape[0]),
              "id_column": best_col},
    )


def load_task(root: str, cohort_dirs: list[str], case_labels: set[str], task: str,
              **kw) -> list[Cohort]:
    out = []
    for d in cohort_dirs:
        c = load_study(os.path.join(root, d), case_labels, task, **kw)
        if c is not None:
            out.append(c)
    return out


def harmonise(cohorts: list[Cohort], min_prevalence: float = 0.0) -> tuple[list[Cohort], list[str]]:
    """Restrict all cohorts of a task to the union of genera, aligned column-wise.

    The union (not the intersection) is used so that no cohort's information is
    silently dropped; genera absent from a cohort are zero there. Feature
    filtering is deliberately *not* applied here - it must happen inside training
    folds only (see preprocessing).
    """
    feats = sorted(set().union(*[set(c.features) for c in cohorts]))
    idx = {f: i for i, f in enumerate(feats)}
    out = []
    for c in cohorts:
        X = np.zeros((c.n, len(feats)), dtype=float)
        for j, f in enumerate(c.features):
            X[:, idx[f]] = c.X[:, j]
        out.append(Cohort(name=c.name, task=c.task, X=X, y=c.y, features=feats,
                          sample_ids=c.sample_ids, depth=c.depth, meta=c.meta))
    return out, feats


def save_cohorts(cohorts: list[Cohort], outdir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    for c in cohorts:
        np.savez_compressed(os.path.join(outdir, f"{c.task}__{c.name}.npz"),
                            X=c.X, y=c.y, depth=c.depth,
                            features=np.array(c.features, dtype=object),
                            sample_ids=np.array(c.sample_ids, dtype=object))
        with open(os.path.join(outdir, f"{c.task}__{c.name}.meta.json"), "w") as fh:
            json.dump({**c.meta, **c.summary()}, fh, indent=1)


def load_cached(path_npz: str) -> Cohort:
    z = np.load(path_npz, allow_pickle=True)
    base = path_npz[:-4]
    meta = json.load(open(base + ".meta.json")) if os.path.exists(base + ".meta.json") else {}
    task, name = os.path.basename(base).split("__", 1)
    return Cohort(name=name, task=task, X=z["X"], y=z["y"],
                  features=[str(f) for f in z["features"]],
                  sample_ids=[str(s) for s in z["sample_ids"]],
                  depth=z["depth"], meta=meta)
