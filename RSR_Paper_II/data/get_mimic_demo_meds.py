"""Download the MIMIC-IV Clinical Database Demo in MEDS form, version 0.0.1.

Open access (no credentialing), Open Database License (ODbL) v1.0.
Source: https://physionet.org/content/mimic-iv-demo-meds/0.0.1/
Usage: python get_mimic_demo_meds.py [TARGET_DIR]     (default: data/meds next to this script)
Writes TARGET_DIR/data/{train,tuning,held_out}/0.parquet and TARGET_DIR/metadata/codes.parquet.
"""
import os, sys, urllib.request
BASE = "https://physionet-open.s3.amazonaws.com/mimic-iv-demo-meds/0.0.1/"
FILES = ["data/train/0.parquet", "data/tuning/0.parquet", "data/held_out/0.parquet", "metadata/codes.parquet"]
target = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "meds")
for f in FILES:
    dst = os.path.join(target, f)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if not os.path.exists(dst):
        print("downloading", f)
        urllib.request.urlretrieve(BASE + f, dst)
print("MEDS data in", os.path.abspath(target))
