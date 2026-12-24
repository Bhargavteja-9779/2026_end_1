"""Task registry: which cohorts form which cross-cohort prediction task.

A *task* is one disease, with at least three independent cohorts so that
leave-one-cohort-out evaluation is meaningful. Case/control label sets follow the
original MicrobiomeHD convention (controls coded ``H``, or ``nonIBD`` in the IBD
studies). Ambiguous intermediate groups are excluded *a priori*, before any model is
fitted, and the exclusions are listed here so they are auditable:

  * ``nonCRC``        - adenoma/non-cancer colonoscopy findings: neither case nor control
  * ``nonCDI``        - diarrhoea without C. difficile infection
  * ``postFMT_CDI``   - post-transplant samples, not a baseline disease state
  * ``OW``            - overweight, an intermediate BMI category
  * ``IBDundef``      - undefined IBD subtype
  * ``nonNASH-OB``    - obese without NASH
  * ``PSA``, ``CIRR``, ``MHE`` - different diseases from the task label

Two MicrobiomeHD studies (``ob_wu``, ``ob_zeevi``) carry no usable DiseaseState values
and are therefore absent from every task.
"""
from __future__ import annotations

#: task name -> (list of MicrobiomeHD study folders, set of case labels)
MHD_TASKS: dict[str, tuple[list[str], set[str]]] = {
    "crc_16s": (
        ["crc_baxter_results", "crc_xiang_results", "crc_zackular_results",
         "crc_zeller_results", "crc_zhao_results"],
        {"CRC"},
    ),
    "ob_16s": (
        ["ob_escobar_results", "ob_goodrich_results", "ob_gordon_2008_v2_results",
         "ob_jumpertz_results", "ob_ross_results", "ob_zupancic_results"],
        {"OB"},
    ),
    "ibd_16s": (
        ["ibd_alm_results", "ibd_engstrand_maxee_results", "ibd_gevers_2014_results",
         "ibd_huttenhower_results"],
        {"CD"},
    ),
    "cdi_16s": (
        ["cdi_schubert_results", "cdi_vincent_v3v5_results", "cdi_youngster_results"],
        {"CDI"},
    ),
    "hiv_16s": (
        ["hiv_dinh_results", "hiv_lozupone_results", "hiv_noguerajulian_results"],
        {"HIV"},
    ),
}

#: Human-readable task descriptions used in tables and figures.
TASK_LABELS = {
    "crc_16s": "Colorectal cancer (16S)",
    "ob_16s": "Obesity (16S)",
    "ibd_16s": "Crohn's disease (16S)",
    "cdi_16s": "C. difficile infection (16S)",
    "hiv_16s": "HIV (16S)",
    "wirbel_crc_species": "Colorectal cancer (shotgun, species)",
    "wirbel_crc_kegg": "Colorectal cancer (shotgun, KEGG)",
    "tb_blood": "Active tuberculosis (whole-blood microarray)",
}

#: Tasks used for the primary analysis (16S) and the cross-modality replication.
PRIMARY_TASKS = list(MHD_TASKS.keys())
REPLICATION_TASKS = ["wirbel_crc_species"]
#: A second assay entirely, to separate "a property of 16S data" from "a property of
#: multi-cohort evaluation". Built by src/data/tb_transcriptome.py; see E13.
MODALITY_TASKS = ["tb_blood"]
FEATURE_SPACE_TASKS = ["wirbel_crc_kegg"]
