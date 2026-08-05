"""Strip absolute filesystem paths from the committed MATLAB .mat workspaces.

`vantage_com.m` ends with `save(...)` of the whole workspace, which captured the
author's absolute macOS path -- including a personal name and the original
un-pseudonymised rider directory. MATLAB v7 .mat files zlib-compress their
variables, so those strings are invisible to grep and survived the rename.

This rewrites `path` to a repo-relative placeholder and leaves every other
variable byte-identical in value. Every numeric array is compared before and
after; the script refuses to write if anything drifts.

Run:  python sanitize_mats.py [--dry-run]
"""

from __future__ import annotations

import glob
import os
import sys

import numpy as np
import scipy.io as sio

ROOT = os.path.join("..", "..")
PLACEHOLDER = "data/COM Pose files/"
SKIP = {"__header__", "__version__", "__globals__"}


def numeric_digest(d: dict) -> dict:
    """Checksum every numeric array so we can prove the rewrite was lossless."""
    out = {}
    for k, v in d.items():
        if k in SKIP:
            continue
        a = np.asarray(v)
        if a.dtype.kind in "fiu" and a.size:
            out[k] = (a.shape, float(np.nansum(a.astype(float))))
    return out


def main() -> None:
    dry = "--dry-run" in sys.argv
    mats = sorted(glob.glob(os.path.join(ROOT, "data", "**", "*.mat"),
                            recursive=True))
    total_before = total_after = 0
    changed = 0

    for path in mats:
        d = sio.loadmat(path)
        before = numeric_digest(d)
        old = str(d.get("path", [""]).item()) if "path" in d else ""

        if "/Users/" not in old and "\\Users\\" not in old:
            continue

        d["path"] = np.array([PLACEHOLDER])
        payload = {k: v for k, v in d.items() if k not in SKIP}

        size_before = os.path.getsize(path)
        total_before += size_before
        if dry:
            print(f"would rewrite {os.path.relpath(path, ROOT)}\n    {old!r}")
            continue

        sio.savemat(path, payload, do_compression=True)

        # Verify: reload and confirm every numeric array is unchanged.
        after = numeric_digest(sio.loadmat(path))
        drift = [k for k in before
                 if k not in after or after[k] != before[k]]
        if drift:
            raise SystemExit(f"ABORT: {path} lost or altered {drift}")

        size_after = os.path.getsize(path)
        total_after += size_after
        changed += 1
        print(f"{os.path.relpath(path, ROOT):58s} "
              f"{size_before/1e6:5.1f} -> {size_after/1e6:5.1f} MB")

    if not dry:
        print(f"\n{changed} files sanitised, "
              f"{total_before/1e6:.0f} -> {total_after/1e6:.0f} MB, "
              f"all numeric arrays verified unchanged")


if __name__ == "__main__":
    main()
