"""Export golden JSON fixtures from the corrected reference implementation.

These are the acceptance targets for the TypeScript port (milestone M1). Each
fixture carries two kinds of check:

  * `samples` -- every 10th frame of each stage, for pointwise comparison. Catches
    an interpolation or indexing error that a mean would hide.
  * `stats`   -- mean/min/max over the *full* series. Catches an error that only
    shows up outside the sampled frames.

Run:  python export_fixtures.py
"""

from __future__ import annotations

import json
import os

import numpy as np

from vantage_com_ref import MARKERS, vantage_com

DATA = os.path.join("..", "..", "data", "COM Pose files")
OUT = os.path.join("..", "..", "fixtures")

# One left-side and one right-side capture from each rider: covers the
# viewedSide sign flip and two different psoX/psoZ calibrations.
CASES = [
    ("kx-aero-1-left", "KX Pose files/aero 1 (Left).pose", {}),
    ("kx-hoods-2-right", "KX Pose files/hoods 2 (Right).pose", {}),
    ("ud-drops-right", "UD Pose files/Drops (Right).pose", {}),
]

STRIDE = 10


def r(x, nd=6):
    """Round to a fixed number of decimals so fixtures diff cleanly."""
    a = np.asarray(x, dtype=float)
    return np.round(a, nd).tolist()


def stats(a: np.ndarray) -> dict:
    a = np.asarray(a, dtype=float)
    axis = 0 if a.ndim > 1 else None
    return {
        "n": int(a.shape[0]),
        "mean": r(a.mean(axis=axis)),
        "min": r(a.min(axis=axis)),
        "max": r(a.max(axis=axis)),
    }


def build(name: str, rel: str, kwargs: dict) -> dict:
    path = os.path.join(DATA, rel)
    out = vantage_com(path, **kwargs)
    pose, rs, P = out["pose"], out["resampled"], out["markers"]
    s = slice(None, None, STRIDE)

    return {
        "$comment": (
            "Golden fixture from code/reference/vantage_com_ref.py. "
            "Regenerate with code/reference/export_fixtures.py. "
            "See docs/M0-reconciliation.md for why this, and not the MATLAB or "
            "notebook output, is the acceptance target."
        ),
        "name": name,
        "source": rel.replace("\\", "/"),
        "params": {
            "sex": kwargs.get("sex", "male"),
            "mass": kwargs.get("mass", 78.05),
            "sacralAngle": kwargs.get("sacral_angle", 54.0),
            "shWidth": kwargs.get("sh_width", 411.0),
            "hpWidth": kwargs.get("hp_width", 296.0),
            "shoeMass": kwargs.get("shoe_mass", 1.0),
            "rate": kwargs.get("rate", 200.0),
            "resampleMethod": kwargs.get("resample_method", "cubic"),
        },
        "header": {
            "title": pose.title,
            "dateTime": pose.date_time,
            "upward": list(pose.upward),
            "forward": list(pose.forward),
            "viewedSide": pose.viewed_side,
            "psoX": pose.pso_x,
            "psoZ": pose.pso_z,
            "nFrames": pose.n_frames,
            "sampleRate": round(pose.sample_rate, 6),
        },
        # Full parsed input -- small enough to store whole, and it pins the
        # per-marker timestamps the parser must preserve.
        "parsed": {m: r(pose.markers[m]) for m in MARKERS},
        "stride": STRIDE,
        "samples": {
            "time": r(out["time"][s]),
            "resampled": {m: r(rs[m][s]) for m in MARKERS},
            "markers": {m: r(P[m][s]) for m in sorted(P)},
            "virtual": {k: r(v[s]) for k, v in out["virtual"].items()},
            "spindle": r(out["spindle"][s]),
            "com3d": r(out["com3d"][s]),
            "com2bb": r(out["com2bb"][s]),
        },
        "stats": {
            "resampled": {m: stats(rs[m]) for m in MARKERS},
            "markers": {m: stats(P[m]) for m in sorted(P)},
            "spindle": stats(out["spindle"]),
            "com3d": stats(out["com3d"]),
            "com2bb": stats(out["com2bb"]),
            "trunkLength": stats(out["trunk_length"]),
        },
        "scalars": {
            "nResampled": int(len(rs["time"])),
            "nSamples": int(len(out["com2bb"])),
            "delay": int(out["delay"]),
            "peakLocs": [int(v) for v in out["peak_locs"]],
            "bbX": r(out["bb"][0]),
            "bbY": r(out["bb"][1]),
            "crankLength": r(out["crank_length"]),
            "com2bbMean": r(out["com2bb_mean"]),
        },
    }


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    index = []
    for name, rel, kwargs in CASES:
        fx = build(name, rel, kwargs)
        dest = os.path.join(OUT, f"{name}.json")
        with open(dest, "w", encoding="utf-8") as fh:
            json.dump(fx, fh, indent=1)
            fh.write("\n")
        kb = os.path.getsize(dest) / 1024
        sc = fx["scalars"]
        index.append({"name": name, "source": fx["source"],
                      "com2bbMean": sc["com2bbMean"]})
        print(f"{name:22s} {kb:7.0f} KB   "
              f"bb=({sc['bbX']:.1f}, {sc['bbY']:.1f})  "
              f"crank={sc['crankLength']:.1f}  "
              f"com2bb={sc['com2bbMean']:.2f}")

    with open(os.path.join(OUT, "index.json"), "w", encoding="utf-8") as fh:
        json.dump(index, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
