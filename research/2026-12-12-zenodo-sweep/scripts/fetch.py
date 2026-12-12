"""Download selected files of a Zenodo record and pin them.

Usage: python3 -I fetch.py DATA_DIR RECORD_ID FILE [FILE ...]
       python3 -I fetch.py DATA_DIR RECORD_ID --meta-only

The script reads https://zenodo.org/api/records/<id>, refuses files above
50 MB, checks the MD5 that Zenodo publishes, and writes
DATA_DIR/<id>/manifest.json with size, MD5 and SHA-256 for each file.
"""
import hashlib
import json
import os
import sys
import urllib.request

LIMIT = 50 * 1000 * 1000
API = "https://zenodo.org/api/records/"


def get_json(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return json.load(r)


def digest(path):
    md5, sha = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            md5.update(block)
            sha.update(block)
    return md5.hexdigest(), sha.hexdigest()


def main():
    root, rid, names = sys.argv[1], sys.argv[2], sys.argv[3:]
    meta = get_json(API + rid)
    m = meta["metadata"]
    out_dir = os.path.join(root, rid)
    os.makedirs(out_dir, exist_ok=True)
    manifest_path = os.path.join(out_dir, "manifest.json")
    manifest = {"files": {}}
    if os.path.exists(manifest_path):
        with open(manifest_path) as f:
            manifest = json.load(f)
    manifest.update({
        "record": int(rid),
        "doi": meta.get("doi"),
        "url": "https://zenodo.org/records/" + rid,
        "title": m.get("title"),
        "creators": [c.get("name") for c in m.get("creators", [])],
        "publication_date": m.get("publication_date"),
        "license": (m.get("license") or {}).get("id"),
        "version": m.get("version"),
        "all_files": {f["key"]: {"size": f["size"], "checksum": f["checksum"]} for f in meta.get("files", [])},
    })
    files = {f["key"]: f for f in meta.get("files", [])}
    for name in names:
        if name == "--meta-only":
            continue
        f = files[name]
        if f["size"] > LIMIT:
            raise SystemExit("refused, above 50 MB: " + name)
        path = os.path.join(out_dir, name)
        if not os.path.exists(path) or os.path.getsize(path) != f["size"]:
            url = f["links"]["self"]
            tmp = path + ".part"
            with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as w:
                while True:
                    block = r.read(1 << 20)
                    if not block:
                        break
                    w.write(block)
            os.replace(tmp, path)
        md5, sha = digest(path)
        expect = f["checksum"].split(":", 1)[1]
        if md5 != expect:
            raise SystemExit("MD5 mismatch for " + name)
        manifest["files"][name] = {"bytes": os.path.getsize(path), "md5": md5, "sha256": sha, "zenodo_md5_match": True}
        print(rid, name, os.path.getsize(path), sha)
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
