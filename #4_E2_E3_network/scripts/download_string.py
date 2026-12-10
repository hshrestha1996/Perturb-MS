"""Download the STRING v12.0 Homo sapiens files into input/ and check them against the files used for the manuscript.

The STRING files are not stored in the repository (the links file is 870 MB uncompressed).

Usage:
    python scripts/download_string.py --all      # links and info files (needed for a fresh clone)
    python scripts/download_string.py            # links file only
"""
import argparse
import gzip
import hashlib
import os
import shutil
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = "https://stringdb-downloads.org/download"
# file -> (STRING download folder, MD5 of the uncompressed file used to make output/)
FILES = {"9606.protein.links.detailed.v12.0.txt": ("protein.links.detailed.v12.0", "f88de149fc6d7c11c7b9319668c3f62a"),
         "9606.protein.info.v12.0.txt": ("protein.info.v12.0", "8be60606c43cfca37de883131425ca9e")}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def fetch(name, folder, expected, out_dir):
    target = os.path.join(out_dir, name)
    if os.path.exists(target) and md5(target) == expected:
        print(f"{name}: already present, checksum OK")
        return True
    url = f"{BASE}/{folder}/{name}.gz"
    gz = target + ".gz.part"
    print(f"{name}: downloading {url}")
    with urllib.request.urlopen(url) as response, open(gz, "wb") as f:
        shutil.copyfileobj(response, f, length=1 << 22)
    print(f"{name}: decompressing")
    with gzip.open(gz, "rb") as src, open(target, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1 << 22)
    os.remove(gz)
    got = md5(target)
    if got != expected:
        print(f"{name}: WARNING, MD5 {got} differs from the file used for output/ ({expected})")
        return False
    print(f"{name}: checksum OK")
    return True


def main():
    parser = argparse.ArgumentParser(description="Download STRING v12.0 (Homo sapiens) into input/.")
    parser.add_argument("--all", action="store_true", help="also download the protein info file")
    parser.add_argument("--out", default=os.path.join(ROOT, "input"), help="target folder (default: input/)")
    args = parser.parse_args()
    names = list(FILES) if args.all else ["9606.protein.links.detailed.v12.0.txt"]
    ok = [fetch(n, *FILES[n], args.out) for n in names]
    sys.exit(0 if all(ok) else 1)


if __name__ == "__main__":
    main()
