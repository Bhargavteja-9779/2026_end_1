"""Build cached cohort matrices for every task (Phase 7/9).

Reads the raw MicrobiomeHD archives and the Wirbel profiles, produces genus-level
(16S) and species-level (shotgun) relative-abundance matrices per cohort, and writes
them to data/processed/ together with a provenance summary.
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd
from src.data import microbiomehd as mhd
from src.data import wirbel
from src.data.registry import MHD_TASKS

ROOT = "/home/user/2026_end_1"
MHD_ROOT = f"{ROOT}/data/interim/mhd"
WIRBEL_ROOT = f"{ROOT}/data/raw/wirbel2019"
OUT = f"{ROOT}/data/processed"

def main(include_kegg=False):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for task, (dirs, cases) in MHD_TASKS.items():
        t0 = time.time()
        cohorts = mhd.load_task(MHD_ROOT, dirs, cases, task)
        if len(cohorts) < 3:
            print(f"SKIP {task}: only {len(cohorts)} usable cohorts"); continue
        cohorts, feats = mhd.harmonise(cohorts)
        mhd.save_cohorts(cohorts, OUT)
        for c in cohorts:
            rows.append(c.summary())
        print(f"{task}: {len(cohorts)} cohorts, {len(feats)} genera, {time.time()-t0:.1f}s")

    sets = ["species"] + (["kegg"] if include_kegg else [])
    for fs in sets:
        t0 = time.time()
        cohorts = wirbel.load_crc(WIRBEL_ROOT, feature_set=fs)
        if cohorts:
            cohorts, feats = mhd.harmonise(cohorts)
            mhd.save_cohorts(cohorts, OUT)
            for c in cohorts:
                rows.append(c.summary())
            print(f"wirbel_{fs}: {len(cohorts)} cohorts, {len(feats)} features, {time.time()-t0:.1f}s")

    df = pd.DataFrame(rows)
    df.to_csv(f"{ROOT}/Target_Journal_Submission/results/cohort_summary.csv", index=False)
    print(df.to_string(index=False))

if __name__ == "__main__":
    main(include_kegg="--kegg" in sys.argv)
