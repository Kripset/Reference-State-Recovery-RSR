"""Deterministic zip: sorted entries, fixed timestamp, fixed permissions.

Usage: python detzip.py <out.zip> <epoch> <base_dir> [<prefix>]
Zips everything under <base_dir> (dotfiles included). Entries are stored
under <prefix>/ when a prefix is given. Same inputs give the same bytes.
"""
import os
import sys
import time
import zipfile


def main():
    out, epoch, base = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    prefix = sys.argv[4] if len(sys.argv) > 4 else ""
    stamp = time.gmtime(max(epoch, 315532800))[:6]  # zip cannot store < 1980
    files = []
    for root, dirs, names in os.walk(base):
        dirs.sort()
        for n in sorted(names):
            files.append(os.path.join(root, n))
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in sorted(files, key=lambda p: os.path.relpath(p, base)):
            rel = os.path.relpath(f, base).replace(os.sep, "/")
            info = zipfile.ZipInfo((prefix + "/" if prefix else "") + rel, stamp)
            info.external_attr = 0o644 << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            with open(f, "rb") as fh:
                z.writestr(info, fh.read())


if __name__ == "__main__":
    main()
