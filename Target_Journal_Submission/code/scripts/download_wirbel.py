"""Download Wirbel et al. 2019 CRC shotgun metagenome profiles (Zenodo 3517209, CC-BY-4.0)."""
import json, os, hashlib, urllib.request, time
ROOT = os.environ.get("PROJECT_ROOT",
                      os.path.dirname(os.path.dirname(os.path.dirname(
                          os.path.dirname(os.path.abspath(__file__))))))
DEST = os.path.join(ROOT, "data", "raw", "wirbel2019")
WANT = {"meta_all.tsv", "species_profiles_g2_l75_motus2.0.0.tsv", "KEGG_profiles_crc_meta.tsv"}

def main():
    os.makedirs(DEST, exist_ok=True)
    req = urllib.request.Request("https://zenodo.org/api/records/3517209",
                                 headers={"User-Agent": "research-client/1.0"})
    rec = json.load(urllib.request.urlopen(req, timeout=60))
    man = {"doi": rec.get("doi"), "license": rec["metadata"].get("license"), "files": []}
    for f in rec["files"]:
        if f["key"] not in WANT:
            continue
        man["files"].append({"key": f["key"], "size": f["size"], "checksum": f.get("checksum")})
        out = os.path.join(DEST, f["key"])
        if os.path.exists(out) and os.path.getsize(out) == f["size"]:
            print("cached", f["key"]); continue
        for attempt in range(4):
            try:
                r = urllib.request.Request(f["links"]["self"], headers={"User-Agent": "research-client/1.0"})
                with urllib.request.urlopen(r, timeout=600) as resp, open(out, "wb") as w:
                    while True:
                        chunk = resp.read(1 << 20)
                        if not chunk: break
                        w.write(chunk)
                break
            except Exception as e:
                print("retry", attempt, e); time.sleep(5 * (attempt + 1))
        ck = f.get("checksum") or ""
        ok = (hashlib.md5(open(out, "rb").read()).hexdigest() == ck.split(":", 1)[1]) if ck.startswith("md5:") else None
        print(f"{f['key']} {os.path.getsize(out)/1e6:.1f} MB md5_ok={ok}")
    json.dump(man, open(os.path.join(DEST, "manifest.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
