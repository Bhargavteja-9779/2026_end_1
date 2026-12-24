#!/usr/bin/env python3
"""Download the whole-blood tuberculosis transcriptomic series from GEO.

Why these five. They are the standard multi-cohort active-TB benchmark, they are all on
one platform - Illumina HumanHT-12 V4.0 (GPL10558) - so probe identifiers are shared and
no probe-to-gene mapping is needed, and each carries an explicit curated disease-state
field rather than free prose. Probe-to-gene mapping across platforms is the single largest
source of silent error in cross-study transcriptomics, and holding the platform fixed
removes it entirely.

| Series    | n   | Source                                              |
|-----------|-----|-----------------------------------------------------|
| GSE37250  | 537 | Kaforou et al., Malawi and South Africa, adults      |
| GSE39939  | 157 | Anderson et al., Kenya, children                     |
| GSE39940  | 334 | Anderson et al., South Africa and Malawi, children   |
| GSE83456  | 202 | Blankley et al., UK, pulmonary and extrapulmonary TB |
| GSE42834  | 356 | Bloom et al., UK/France, TB against other lung disease |

Files are cached, and the SHA-256 of each is written to a manifest so a later run can show
it used the same bytes. GEO publishes no checksum to verify against, which is weaker than
the Zenodo sources used for the microbiome corpora, and that difference is recorded in the
reproducibility audit rather than glossed over.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request

PKG = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RAW = os.path.join(os.path.dirname(PKG), "data", "raw", "tb_transcriptome")
MANIFEST = os.path.join(RAW, "manifest.json")

SERIES = {
    "GSE37250": "Kaforou et al. 2013, Malawi and South Africa, adults",
    "GSE39939": "Anderson et al. 2014, Kenya, children",
    "GSE39940": "Anderson et al. 2014, South Africa and Malawi, children",
    "GSE83456": "Blankley et al. 2016, UK, pulmonary and extrapulmonary TB",
    "GSE42834": "Bloom et al. 2013, UK and France, TB against other lung disease",
}


def url_for(gse: str) -> str:
    prefix = gse[:-3] + "nnn"
    return (f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
            f"{gse}_series_matrix.txt.gz")


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(gse: str) -> str:
    os.makedirs(RAW, exist_ok=True)
    dest = os.path.join(RAW, f"{gse}_series_matrix.txt.gz")
    if os.path.exists(dest) and os.path.getsize(dest) > 1_000_000:
        print(f"  {gse}: cached ({os.path.getsize(dest)/1e6:.0f} MB)")
        return dest
    url = url_for(gse)
    delay = 5.0
    for attempt in range(1, 6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
            with urllib.request.urlopen(req, timeout=600) as r, open(dest, "wb") as out:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
            print(f"  {gse}: downloaded ({os.path.getsize(dest)/1e6:.0f} MB)")
            return dest
        except Exception as exc:
            print(f"  {gse}: attempt {attempt} failed ({exc}); retrying")
            if os.path.exists(dest):
                os.remove(dest)
            time.sleep(delay)
            delay = min(delay * 2, 120)
    raise SystemExit(f"could not download {gse}")


def main() -> int:
    print(f"GEO whole-blood tuberculosis series -> {RAW}")
    manifest = {}
    for gse, note in SERIES.items():
        path = fetch(gse)
        manifest[gse] = {"file": os.path.basename(path), "bytes": os.path.getsize(path),
                         "sha256": sha256(path), "url": url_for(gse), "source": note}
    with open(MANIFEST, "w") as fh:
        json.dump(manifest, fh, indent=1)
    total = sum(v["bytes"] for v in manifest.values())
    print(f"\n{len(manifest)} series, {total/1e6:.0f} MB; checksums written to "
          f"{os.path.relpath(MANIFEST, PKG)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
