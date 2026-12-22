"""Add the module of an AVX2 wheel to the baseline wheel as bitfront/_v3/_native."""

import argparse
import base64
import hashlib
import zipfile
from pathlib import Path


def merge(baseline, v3, output):
    with zipfile.ZipFile(baseline) as old, zipfile.ZipFile(v3) as new:
        names = [[n for n in wheel.namelist() if n.startswith("bitfront/_native.") and n.endswith((".so", ".pyd"))]
                 for wheel in (old, new)]
        if names[0] != names[1] or len(names[0]) != 1:
            raise SystemExit(f"Expected the same native module in both wheels, got {names}")
        module = names[0][0]
        code = new.read(module)
        if code == old.read(module):
            raise SystemExit("Both wheels contain the same build")
        # Everything else must match, or the two wheels came from different sources.
        for name in set(old.namelist()) | set(new.namelist()):
            if name != module and not name.endswith((".dist-info/RECORD", ".dist-info/sboms/")) and "/sboms/" not in name:
                if old.read(name) != new.read(name):
                    raise SystemExit(f"{name} differs between the wheels")
        added = module.replace("bitfront/", "bitfront/_v3/", 1)
        digest = base64.urlsafe_b64encode(hashlib.sha256(code).digest()).rstrip(b"=").decode()
        with zipfile.ZipFile(output, "x", zipfile.ZIP_DEFLATED) as wheel:
            for info in old.infolist():
                data = old.read(info)
                if info.filename.endswith(".dist-info/RECORD"):
                    data = f"{added},sha256={digest},{len(code)}\n".encode() + data
                wheel.writestr(info, data, zipfile.ZIP_DEFLATED)
                if info.filename == module:
                    copy = zipfile.ZipInfo(added, info.date_time)
                    copy.external_attr = info.external_attr
                    wheel.writestr(copy, code, zipfile.ZIP_DEFLATED)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("v3", type=Path)
    parser.add_argument("output", type=Path, help="directory for the merged wheel, which keeps the baseline's name")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    merge(args.baseline, args.v3, args.output / args.baseline.name)
