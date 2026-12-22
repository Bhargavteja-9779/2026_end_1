"""Download MicrobiomeHD (Duvallet et al. 2017) from Zenodo record 1146764."""
import json, os, sys, hashlib, urllib.request, time

DEST = sys.argv[1] if len(sys.argv) > 1 else "/home/user/2026_end_1/data/raw/microbiomehd"
MANIFEST = "/home/user/2026_end_1/data/raw/microbiomehd_manifest.json"

def main():
    os.makedirs(DEST, exist_ok=True)
    man = json.load(open(MANIFEST))
    print("DOI:", man["doi"], "LICENSE:", man["license"])
    for i, f in enumerate(man["files"], 1):
        out = os.path.join(DEST, f["key"])
        if os.path.exists(out) and os.path.getsize(out) == f["size"]:
            print(f"[{i}/{len(man['files'])}] cached {f['key']}"); continue
        for attempt in range(4):
            try:
                req = urllib.request.Request(f["url"], headers={"User-Agent": "research-client/1.0"})
                with urllib.request.urlopen(req, timeout=180) as r, open(out, "wb") as w:
                    w.write(r.read())
                break
            except Exception as e:
                print("  retry", attempt, e); time.sleep(3 * (attempt + 1))
        else:
            print("FAILED", f["key"]); continue
        # verify md5 from Zenodo checksum field ("md5:<hex>")
        ck = (f.get("checksum") or "")
        if ck.startswith("md5:"):
            h = hashlib.md5(open(out, "rb").read()).hexdigest()
            ok = (h == ck.split(":", 1)[1])
        else:
            ok = None
        print(f"[{i}/{len(man['files'])}] {f['key']} {os.path.getsize(out)/1e6:.2f} MB md5_ok={ok}")

if __name__ == "__main__":
    main()
