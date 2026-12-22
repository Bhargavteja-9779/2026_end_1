"""Loader for the Wirbel et al. (2019) colorectal-cancer shotgun meta-analysis.

Zenodo DOI 10.5281/zenodo.3517209 (CC BY 4.0). Provides mOTUs2 species profiles and
KEGG functional profiles for ~1.9k faecal metagenomes drawn from nine independent
CRC case-control cohorts plus additional control studies.

This is the second data modality of the study: the same clinical question (CRC vs
control from stool) measured with shotgun sequencing rather than 16S amplicons, which
lets the cross-cohort findings be tested across technologies rather than only across
diseases.
"""
from __future__ import annotations

import os
import numpy as np
import pandas as pd

from .microbiomehd import Cohort

#: Cohorts in the Wirbel collection that contain CRC cases and controls.
CRC_STUDIES = ["FR-CRC", "DE-CRC", "CN-CRC", "US-CRC", "AT-CRC",
               "US-CRC-2", "IT-CRC", "IT-CRC-2", "JP-CRC"]


def load_crc(root: str, feature_set: str = "species",
             min_depth: float = 0.0) -> list[Cohort]:
    """Load the nine CRC cohorts as Cohort objects.

    Parameters
    ----------
    feature_set : {"species", "kegg"}
        ``species`` uses the mOTUs2 species profile; ``kegg`` uses the KEGG module
        profile, which serves as an independent feature space for the
        feature-representation robustness experiment.
    """
    meta = pd.read_csv(os.path.join(root, "meta_all.tsv"), sep="\t", low_memory=False)
    meta["Sample_ID"] = meta["Sample_ID"].astype(str)

    if feature_set == "species":
        fname = "species_profiles_g2_l75_motus2.0.0.tsv"
    elif feature_set == "kegg":
        fname = "KEGG_profiles_crc_meta.tsv"
    else:
        raise ValueError(f"unknown feature_set {feature_set!r}")

    prof = pd.read_csv(os.path.join(root, fname), sep="\t", index_col=0, low_memory=False)
    prof.columns = [str(c) for c in prof.columns]

    cohorts: list[Cohort] = []
    for study in CRC_STUDIES:
        sub = meta[(meta["Study"] == study) & (meta["Group"].isin(["CTR", "CRC"]))]
        ids = [s for s in sub["Sample_ID"] if s in prof.columns]
        if len(ids) < 10:
            continue
        sub = sub.set_index("Sample_ID").loc[ids]
        M = prof.loc[:, ids].apply(pd.to_numeric, errors="coerce").fillna(0.0)

        depth = M.sum(axis=0).to_numpy(dtype=float)
        keep = depth > min_depth
        M, depth, sub = M.loc[:, M.columns[keep]], depth[keep], sub.iloc[keep]
        # profiles are already relative abundances; renormalise defensively
        col = M.sum(axis=0).replace(0, np.nan)
        rel = (M / col).fillna(0.0).T

        y = (sub["Group"] == "CRC").astype(int).to_numpy()
        if len(np.unique(y)) < 2:
            continue
        cohorts.append(Cohort(
            name=study,
            task=f"wirbel_crc_{feature_set}",
            X=rel.to_numpy(dtype=float),
            y=y,
            features=[str(i) for i in rel.columns],
            sample_ids=[str(i) for i in rel.index],
            depth=depth,
            meta={"source": "Wirbel et al. 2019", "doi": "10.5281/zenodo.3517209",
                  "feature_set": feature_set,
                  "country": str(sub["Country"].mode().iat[0]) if "Country" in sub else "NA",
                  "library_size_median": float(np.median(
                      pd.to_numeric(sub["Library_Size"], errors="coerce").dropna()))
                  if "Library_Size" in sub else float("nan")},
        ))
    return cohorts
