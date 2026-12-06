"""Set climate.folder in every nartfem-apd input JSON of a folder.

Run from PyCharm (CONFIG block) or:  python scripts/apd_set_climate_folder.py [FOLDER] [NEW_CLIMATE_FOLDER]
Files without a "climate" block (outputs, other JSONs) are left alone.
"""
import glob
import json
import os
import sys

# ----------------------------------------------------------------------------- CONFIG
CONFIG = dict(
    FOLDER="/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/Inputs_apd_json_v2",   # *.json directly in it
    CLIMATE_FOLDER="/mnt/lustre/arrow/home/ac.mkutay/HCM/",
    OUT_DIR=None,      # None = overwrite the files; or a folder for the changed copies
)
# -------------------------------------------------------------------------------------


def main(folder, new, out_dir=None):
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    changed = same = skipped = 0
    for f in sorted(glob.glob(os.path.join(folder, "*.json"))):
        with open(f) as fh:
            d = json.load(fh)
        if not isinstance(d, dict) or not isinstance(d.get("climate"), dict):
            skipped += 1
            continue
        old = d["climate"].get("folder")
        if old == new and not out_dir:
            same += 1
            continue
        d["climate"]["folder"] = new
        with open(os.path.join(out_dir, os.path.basename(f)) if out_dir else f, "w") as fh:
            json.dump(d, fh, indent=1)
        changed += 1
        print("%s: %s -> %s" % (os.path.basename(f), old, new))
    print("%d changed, %d already set, %d without a climate block" % (changed, same, skipped))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0] if a else CONFIG["FOLDER"], a[1] if len(a) > 1 else CONFIG["CLIMATE_FOLDER"], CONFIG["OUT_DIR"])
