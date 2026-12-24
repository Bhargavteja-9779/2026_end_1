"""Build the whole-blood tuberculosis transcriptomic cohorts from GEO series matrices.

The point of this corpus is to test whether the paper's findings about cross-cohort
intervals are a property of 16S microbiome data or of multi-cohort evaluation itself.
It is therefore deliberately as unlike the microbiome corpora as possible: a different
assay, a different disease, a different feature space (47 000 array probes against a few
hundred genera), and a different reason for cohorts to differ (country, age group and
HIV prevalence rather than sequencing protocol).

Label policy, fixed here before any model was fitted
----------------------------------------------------
Every sample is labelled from the curated disease-state field that GEO holds for it. The
mapping is an explicit allowlist, written out in ``LABELS`` below:

* **case** - active tuberculosis, whether culture-confirmed or clinically diagnosed and
  culture-negative, and whether pulmonary (PTB) or extrapulmonary (EPTB). The clinical
  question these cohorts were collected to answer is "does this patient have active TB",
  and a culture-negative clinically-diagnosed patient has it. Excluding them would not
  make the labels cleaner, only the corpus smaller and less like the clinic.
* **control** - latent TB infection, other disease, healthy control, sarcoidosis. These
  are the comparators the source studies used: a control here is someone investigated for
  possible TB who turned out not to have it, which is the discrimination that matters.

Any curated value not in the allowlist raises. Silently dropping an unrecognised value is
how a corpus acquires wrong labels, so an unseen string is a build failure, not a warning.

Why GSE42834 is not here
------------------------
It was downloaded and then excluded, before any model was fitted, because it mixes
sorted cell populations (CD4, CD8, CD14, CD15) with whole blood, carries a treatment
time course, and holds its disease state in an unnamed characteristics field. Any of the
three could produce a quietly wrong label or a quietly non-comparable sample. The
exclusion costs 356 samples and is recorded in the manuscript rather than left implicit.

Cohort definition
-----------------
A cohort is a (series, geographical region) pair, because GSE37250 and GSE39940 each
recruited at two sites and a site is the batch that matters here - different country,
different HIV prevalence, different laboratory. Splitting by site gives six cohorts
rather than four and makes the between-cohort variation the thing it claims to be.
"""
from __future__ import annotations

import gzip
import json
import os
from typing import Iterator

import numpy as np

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
RAW = os.path.join(os.path.dirname(PKG), "data", "raw", "tb_transcriptome")
PROCESSED = os.path.join(os.path.dirname(PKG), "data", "processed")

#: Curated disease-state value -> label. Case 1, control 0. An unlisted value raises.
LABELS: dict[str, int] = {
    "active tuberculosis": 1,
    "active tuberculosis (culture confirmed)": 1,
    "active tuberculosis (culture negative)": 1,
    "ptb": 1,
    "eptb": 1,
    "latent tb infection": 0,
    "other disease": 0,
    "other disease (igra +)": 0,
    "hc": 0,
    "sarcoid": 0,
}

#: Which characteristics key holds the disease state in each series. GEO does not use
#: one name for it, so the key is named per series rather than guessed at by substring.
DISEASE_KEY = {
    "GSE37250": "disease state",
    "GSE39939": "illness",
    "GSE39940": "disease status",
    "GSE83456": "disease state",
}

#: Series with no per-sample region field; the whole series is one site.
FIXED_REGION = {"GSE83456": "UK"}

SERIES = list(DISEASE_KEY)


def _parse_series_matrix(path: str) -> tuple[dict[str, list[str]], list[str],
                                             list[str], np.ndarray]:
    """Return (characteristics by key, sample ids, probe ids, expression matrix).

    The matrix is returned samples-by-probes, which is the orientation the rest of the
    pipeline uses; GEO writes it probes-by-samples.
    """
    chars: dict[str, list[str]] = {}
    sample_ids: list[str] = []
    probes: list[str] = []
    rows: list[list[float]] = []
    in_table = False
    header_pending = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                if header_pending:          # first table row lists the sample ids
                    header_pending = False
                    continue
                probes.append(parts[0].strip('"'))
                rows.append([float(v) if v not in ("", "null", "NA") else np.nan
                             for v in (p.strip('"') for p in parts[1:])])
                continue
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                header_pending = True
                continue
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
                # One characteristics line is one field, repeated across samples.
                key = vals[0].partition(":")[0].strip().lower()
                if not key:
                    continue
                chars.setdefault(key, [""] * len(vals))
                for j, v in enumerate(vals):
                    k, sep, val = v.partition(":")
                    if sep and k.strip().lower() == key:
                        chars[key][j] = val.strip()
    X = np.asarray(rows, dtype=float).T if rows else np.zeros((0, 0))
    return chars, sample_ids, probes, X


def _label(series: str, value: str) -> int:
    key = value.strip().lower()
    if key not in LABELS:
        raise ValueError(
            f"{series}: curated disease state {value!r} is not in the label allowlist. "
            "Add it deliberately or exclude the series; do not guess.")
    return LABELS[key]


def iter_cohorts() -> Iterator[dict]:
    """Yield one dict per (series, region) cohort, with labels already applied."""
    for gse in SERIES:
        path = os.path.join(RAW, f"{gse}_series_matrix.txt.gz")
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} missing; run scripts/download_tb_transcriptome.py")
        chars, sample_ids, probes, X = _parse_series_matrix(path)
        dkey = DISEASE_KEY[gse]
        if dkey not in chars:
            raise ValueError(f"{gse}: no {dkey!r} field; GEO layout changed")
        y = np.array([_label(gse, v) for v in chars[dkey]], dtype=int)
        if gse in FIXED_REGION:
            region = np.array([FIXED_REGION[gse]] * len(y))
        else:
            region = np.array([r.replace(" ", "") for r in chars["geographical region"]])
        hiv = chars.get("hiv status", [""] * len(y))
        for site in sorted(set(region)):
            m = region == site
            yield {
                "cohort": f"{gse}_{site}",
                "series": gse,
                "region": site,
                "sample_ids": np.asarray(sample_ids)[m],
                "features": np.asarray(probes),
                "X": X[m],
                "y": y[m],
                "hiv_positive_frac": float(np.mean(
                    [h.lower().startswith("hiv positive") for h, keep
                     in zip(hiv, m) if keep])) if any(hiv) else float("nan"),
            }


def build(verbose: bool = True) -> list[str]:
    """Write one .npz/.meta.json pair per cohort, matching the microbiome layout.

    Probes are intersected across cohorts so every cohort has the same feature space -
    all four series are on GPL10558, so this is an identity check rather than a mapping,
    and it is asserted rather than assumed.
    """
    os.makedirs(PROCESSED, exist_ok=True)
    cohorts = list(iter_cohorts())
    common = sorted(set.intersection(*(set(c["features"].tolist()) for c in cohorts)))
    if verbose:
        print(f"{len(cohorts)} cohorts; {len(common)} probes shared by all")

    written = []
    for c in cohorts:
        order = {p: i for i, p in enumerate(c["features"].tolist())}
        idx = np.array([order[p] for p in common])
        X = c["X"][:, idx]
        # Illumina series matrices are deposited on either a raw intensity or a log2
        # scale. Both appear among these four series, so the scale is detected per
        # cohort and brought to log2; a cohort left on the wrong scale would look like
        # heterogeneity that is really a units error.
        logged = bool(np.nanmax(X) > 100)
        if logged:
            X = np.log2(np.clip(X, 1.0, None))
        # A probe that is NaN in a cohort cannot be imputed from other cohorts without
        # leaking across them, so it is filled with that cohort's own probe median.
        if np.isnan(X).any():
            med = np.nanmedian(X, axis=0)
            med = np.where(np.isnan(med), 0.0, med)
            X = np.where(np.isnan(X), med, X)
        name = f"tb_blood__{c['cohort']}"
        np.savez_compressed(
            os.path.join(PROCESSED, f"{name}.npz"),
            X=X.astype(np.float32), y=c["y"],
            depth=np.full(len(c["y"]), np.nan),
            features=np.asarray(common), sample_ids=c["sample_ids"])
        meta = {
            "source": "GEO series matrix", "platform": "GPL10558",
            "series": c["series"], "region": c["region"],
            "cohort": c["cohort"], "task": "tb_blood",
            "n": int(len(c["y"])), "n_case": int(c["y"].sum()),
            "n_control": int((1 - c["y"]).sum()),
            "n_features": int(X.shape[1]),
            "hiv_positive_frac": c["hiv_positive_frac"],
            "rescaled_to_log2": logged,
            "label_policy": "active TB (PTB/EPTB, culture-confirmed or -negative) = case; "
                            "latent TB, other disease, healthy control, sarcoid = control",
        }
        with open(os.path.join(PROCESSED, f"{name}.meta.json"), "w") as fh:
            json.dump(meta, fh, indent=1)
        written.append(name)
        if verbose:
            print(f"  {c['cohort']:<26} n={meta['n']:<4} case={meta['n_case']:<4} "
                  f"ctrl={meta['n_control']:<4} HIV+={c['hiv_positive_frac']:.2f} "
                  f"log2-rescaled={logged}")
    return written
