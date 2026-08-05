"""Corrected reference implementation of vantage_com.

This is the authoritative model for the TypeScript port. It is a *synthesis* of
the MATLAB (`code/vantage_com.m`) and Python (`code/vantage_com.ipynb`)
implementations, not a port of either -- see `docs/M0-reconciliation.md` for why
neither is correct on its own.

Corrections applied relative to both references:

  * pedal spindle offset      taken from the file's psoX/psoZ  (was: MATLAB's
                              hardcoded 50 mm perpendicular)
  * circle fit                Pratt 1987                       (as MATLAB)
  * shoe mass                 half to each foot, mass-conserving (as MATLAB;
                              Python double-counted it)
  * trunk angle               four-quadrant atan2              (as MATLAB;
                              Python used two-quadrant arctan)
  * trunk length              mid-shoulder -> mid-hip          (NEW: MATLAB had
                              a concat typo giving a scalar mean, understating
                              trunk length by ~20%)

Everything is kept deliberately close to what is cheap to express in
TypeScript: plain arrays, no pandas, no scipy solvers in the model path.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field

import numpy as np

MARKERS = ["ft", "he", "an", "kn", "hp", "sh", "el", "wr"]
N_SEGMENTS = 16

# de Leva (1996), Zatsiorsky-Seluyanov adjusted.
# Order: head, upper trunk, middle trunk, lower trunk, then right then left of
# (upper arm, forearm, hand, thigh, shank, foot).
BSIP = {
    "male": {
        "mass": [0.0694, 0.1596, 0.1633, 0.1117,
                 0.0271, 0.0162, 0.0061, 0.1416, 0.0433, 0.0137,
                 0.0271, 0.0162, 0.0061, 0.1416, 0.0433, 0.0137],
        "com": [0.5002, 0.2999, 0.4502, 0.6115,
                0.5772, 0.4608, 0.7948, 0.4095, 0.4459, 0.4415,
                0.5772, 0.4608, 0.7948, 0.4095, 0.4459, 0.4415],
        "head_length": 242.9,
        # de Leva trunk subdivision: lower / whole, and middle / (upper+middle)
        "lower_trunk_frac": 145.7 / 531.9,
        "middle_trunk_frac": 215.5 / (170.7 + 215.5),
    },
    "female": {
        "mass": [0.0668, 0.1545, 0.1465, 0.1247,
                 0.0255, 0.0138, 0.0056, 0.1478, 0.0481, 0.0129,
                 0.0255, 0.0138, 0.0056, 0.1478, 0.0481, 0.0129],
        "com": [0.4841, 0.2077, 0.4512, 0.4920,
                0.5754, 0.4592, 0.7534, 0.3612, 0.4416, 0.4014,
                0.5754, 0.4559, 0.7474, 0.3612, 0.4416, 0.4014],
        "head_length": 243.7,
        "lower_trunk_frac": 181.5 / 529.3,
        "middle_trunk_frac": 205.3 / (142.5 + 205.3),
    },
}

DEFAULTS = {
    "male": {"mass": 78.05, "sh_width": 411.0, "hp_width": 296.0},
    "female": {"mass": 64.26, "sh_width": 367.0, "hp_width": 291.0},
}


# --------------------------------------------------------------------------- #
# Parsing
# --------------------------------------------------------------------------- #

@dataclass
class Pose:
    """A parsed .pose file. Per-marker timestamps are preserved."""

    title: str
    date_time: str
    upward: tuple[float, float, float]
    forward: tuple[float, float, float]
    viewed_side: str
    pso_x: float
    pso_z: float
    # marker -> (n_frames, 4) array of [time, x, y, z]
    markers: dict[str, np.ndarray] = field(default_factory=dict)

    @property
    def n_frames(self) -> int:
        return len(self.markers["ft"])

    @property
    def sample_rate(self) -> float:
        t = self.markers["ft"][:, 0]
        return (len(t) - 1) / (t[-1] - t[0])


def parse_pose(path: str) -> Pose:
    root = ET.parse(path).getroot()

    def text(tag: str, default: str = "") -> str:
        el = root.find(tag)
        return default if el is None or el.text is None else el.text.strip()

    def vec3(tag: str) -> tuple[float, float, float]:
        parts = [float(v) for v in text(tag).split()]
        return parts[0], parts[1], parts[2]

    rows: dict[str, list[list[float]]] = {m: [] for m in MARKERS}
    for frame in root.findall("stxyz"):
        for point in frame:
            if point.tag not in rows:
                continue
            # "flag time x y z" -- flag is a status char, discard it
            _, t, x, y, z = point.text.split()
            rows[point.tag].append([float(t), float(x), float(y), float(z)])

    markers = {m: np.asarray(v, dtype=float) for m, v in rows.items()}
    counts = {m: len(v) for m, v in markers.items()}
    if len(set(counts.values())) != 1:
        raise ValueError(f"markers have differing frame counts: {counts}")
    if counts["ft"] == 0:
        raise ValueError("no <stxyz> frames found")

    return Pose(
        title=text("title"),
        date_time=text("dateTime"),
        upward=vec3("upward"),
        forward=vec3("forward"),
        viewed_side=text("viewedSide"),
        pso_x=float(text("psoX")),
        pso_z=float(text("psoZ")),
        markers=markers,
    )


# --------------------------------------------------------------------------- #
# Resampling
# --------------------------------------------------------------------------- #

def _natural_cubic(x: np.ndarray, y: np.ndarray, xi: np.ndarray) -> np.ndarray:
    """Natural cubic spline interpolation.

    Written out longhand (Thomas algorithm on a tridiagonal system) rather than
    calling scipy, because this has to be reimplemented in TypeScript and the
    port should match line for line.
    """
    n = len(x)
    h = np.diff(x)

    # Solve for second derivatives with natural BCs (m[0] = m[-1] = 0).
    alpha = np.zeros(n)
    alpha[1:-1] = 3.0 * (np.diff(y)[1:] / h[1:] - np.diff(y)[:-1] / h[:-1])

    c = np.zeros(n)  # superdiagonal after forward sweep
    d = np.zeros(n)  # rhs after forward sweep
    for i in range(1, n - 1):
        denom = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * c[i - 1]
        c[i] = h[i] / denom
        d[i] = (alpha[i] - h[i - 1] * d[i - 1]) / denom

    m = np.zeros(n)
    for i in range(n - 2, 0, -1):
        m[i] = d[i] - c[i] * m[i + 1]

    idx = np.clip(np.searchsorted(x, xi, side="right") - 1, 0, n - 2)
    dx = xi - x[idx]
    hi = h[idx]
    a = y[idx]
    b = (y[idx + 1] - y[idx]) / hi - hi * (2.0 * m[idx] + m[idx + 1]) / 3.0
    cc = m[idx]
    dd = (m[idx + 1] - m[idx]) / (3.0 * hi)
    return a + dx * (b + dx * (cc + dx * dd))


def resample(pose: Pose, rate: float = 200.0, method: str = "cubic") -> dict:
    """Put every marker on one common time grid.

    Retul initialises markers in sequence, so within a frame each marker carries
    a different timestamp (~4.6 ms apart). Evaluating all markers at a shared set
    of instants is what actually removes that skew -- the grid runs from the
    latest marker start to the earliest marker end so nothing is extrapolated.
    """
    starts = [pose.markers[m][0, 0] for m in MARKERS]
    ends = [pose.markers[m][-1, 0] for m in MARKERS]
    t0, t1 = max(starts), min(ends)
    n = int(math.floor((t1 - t0) * rate)) + 1
    grid = t0 + np.arange(n) / rate

    interp = _natural_cubic if method == "cubic" else (
        lambda x, y, xi: np.interp(xi, x, y)
    )

    out = {"time": grid}
    for m in MARKERS:
        src = pose.markers[m]
        out[m] = np.column_stack([interp(src[:, 0], src[:, k], grid)
                                  for k in (1, 2, 3)])
    return out


# --------------------------------------------------------------------------- #
# Peak finding (for the contralateral phase shift)
# --------------------------------------------------------------------------- #

def find_peaks(y: np.ndarray, min_distance: int) -> np.ndarray:
    """Local maxima at least `min_distance` samples apart, tallest first.

    Equivalent to MATLAB findpeaks(y,'minPeakDistance',d) for this use.
    """
    cand = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:])) + 1
    keep: list[int] = []
    for i in cand[np.argsort(-y[cand])]:
        if all(abs(i - j) >= min_distance for j in keep):
            keep.append(int(i))
    return np.array(sorted(keep))


# --------------------------------------------------------------------------- #
# Circle fit
# --------------------------------------------------------------------------- #

def circle_fit_pratt(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Pratt (1987) algebraic circle fit. Matches MATLAB CircleFitByPratt."""
    xm, ym = x.mean(), y.mean()
    X, Y = x - xm, y - ym
    Z = X * X + Y * Y

    Mxy = (X * Y).mean()
    Mxx = (X * X).mean()
    Myy = (Y * Y).mean()
    Mxz = (X * Z).mean()
    Myz = (Y * Z).mean()
    Mzz = (Z * Z).mean()

    Mz = Mxx + Myy
    cov_xy = Mxx * Myy - Mxy * Mxy
    Mxz2, Myz2 = Mxz * Mxz, Myz * Myz

    A2 = 4.0 * cov_xy - 3.0 * Mz * Mz - Mzz
    A1 = Mzz * Mz + 4.0 * cov_xy * Mz - Mxz2 - Myz2 - Mz ** 3
    A0 = (Mxz2 * Myy + Myz2 * Mxx - Mzz * cov_xy
          - 2.0 * Mxz * Myz * Mxy + Mz * Mz * cov_xy)
    A22 = A2 + A2

    # Newton's method on the characteristic polynomial, from x = 0.
    xnew, ynew = 0.0, 1e20
    for _ in range(20):
        yold, ynew = ynew, A0 + xnew * (A1 + xnew * (A2 + 4.0 * xnew * xnew))
        if abs(ynew) > abs(yold):
            xnew = 0.0
            break
        dy = A1 + xnew * (A22 + 16.0 * xnew * xnew)
        xold, xnew = xnew, xnew - ynew / dy
        if xnew != 0 and abs((xnew - xold) / xnew) < 1e-12:
            break
        if xnew < 0:
            xnew = 0.0

    det = xnew * xnew - xnew * Mz + cov_xy
    cx = (Mxz * (Myy - xnew) - Myz * Mxy) / det / 2.0
    cy = (Myz * (Mxx - xnew) - Mxz * Mxy) / det / 2.0
    r = math.sqrt(cx * cx + cy * cy + Mz + 2.0 * xnew)
    return cx + xm, cy + ym, r


# --------------------------------------------------------------------------- #
# Model
# --------------------------------------------------------------------------- #

def segment_masses(sex: str, mass: float, shoe_mass: float) -> np.ndarray:
    """Relative segment masses with shoe mass folded in.

    Shoe mass is taken evenly off all 16 segments and put back as half a shoe on
    each foot, so the fractions still sum to 1. (Python's notebook added a whole
    shoe to each foot, inflating the model to 1.0128 of the rider's mass.)
    """
    M = np.asarray(BSIP[sex]["mass"], dtype=float).copy()
    rel = shoe_mass / mass
    M -= rel / N_SEGMENTS
    M[9] += rel / 2.0   # right foot
    M[15] += rel / 2.0  # left foot
    return M


def vantage_com(
    path: str,
    sex: str = "male",
    mass: float | None = None,
    sacral_angle: float = 54.0,
    sh_width: float | None = None,
    hp_width: float | None = None,
    shoe_mass: float = 1.0,
    rate: float = 200.0,
    resample_method: str = "cubic",
    _legacy_trunk_length: bool = False,
    _legacy_spindle: bool = False,
) -> dict:
    """Estimate 3-D CoM and fore-aft CoM position relative to the bottom bracket.

    Returns a dict of stage outputs, so callers can validate intermediates and
    export fixtures rather than only checking the final number.

    The two `_legacy_*` flags reinstate the MATLAB behaviours that M0 identified
    as defects. They exist so the test suite can demonstrate that this
    implementation reproduces the 2021 results *exactly* once the corrections are
    switched off -- which is what proves the remaining differences are the
    intended corrections and not porting errors. They are not exposed in the app.
    """
    if sex not in DEFAULTS:
        raise ValueError(f"sex must be 'male' or 'female', got {sex!r}")
    mass = DEFAULTS[sex]["mass"] if mass is None else mass
    sh_width = DEFAULTS[sex]["sh_width"] if sh_width is None else sh_width
    hp_width = DEFAULTS[sex]["hp_width"] if hp_width is None else hp_width

    bsip = BSIP[sex]
    pose = parse_pose(path)
    right = pose.viewed_side == "R"
    fwd = pose.forward[0]

    rs = resample(pose, rate=rate, method=resample_method)

    # -- contralateral markers by half-cycle phase shift ---------------------- #
    # The foot marker's fore-aft coordinate peaks once per crank revolution, so
    # half that period is the ipsi/contra offset.
    min_dist = int(round(0.30 * rate))  # >=120 rpm would be 0.5 s/rev
    locs = find_peaks(rs["ft"][:, 0], min_dist)
    if len(locs) < 2:
        raise ValueError("could not detect crank cycles in the foot marker")
    delay = int(round(np.diff(locs).mean() / 2.0))

    n = len(rs["time"]) - delay
    P: dict[str, np.ndarray] = {}
    for m in MARKERS:
        # Copies, not views: the two windows overlap, so sharing storage would
        # let the contralateral z assignment below write back into the near side.
        lead, lag = rs[m][delay:].copy(), rs[m][:n].copy()
        # The viewed side is the one actually measured; the far side is the
        # phase-shifted copy.
        P[m], P[m + "_r"] = (lag, lead) if right else (lead, lag)
    time = rs["time"][:n]

    # -- virtual trunk and head markers --------------------------------------- #
    # CORRECTED: mid-shoulder to mid-hip. MATLAB used a horizontal concat for the
    # hip term, so its `mean` collapsed to a scalar and trunk length came out
    # ~20% short. See docs/M0-reconciliation.md section 4.
    mid_sh_xy = (P["sh"][:, :2] + P["sh_r"][:, :2]) / 2.0
    mid_hp_xy = (P["hp"][:, :2] + P["hp_r"][:, :2]) / 2.0
    if _legacy_trunk_length:
        # MATLAB vantage_com.m:335 concatenated the hip terms horizontally, so
        # `mean` returned a scalar that then broadcast against a 2-vector.
        scalar_hp = np.concatenate([P["hp"][:, :2], P["hp_r"][:, :2]],
                                   axis=1).mean(axis=1)
        trunk_length = np.linalg.norm(mid_sh_xy - scalar_hp[:, None], axis=1)
    else:
        trunk_length = np.linalg.norm(mid_sh_xy - mid_hp_xy, axis=1)
    lower_trunk_length = trunk_length * bsip["lower_trunk_frac"]

    lt_x = math.cos(math.radians(sacral_angle)) * lower_trunk_length
    lt_y = math.sin(math.radians(sacral_angle)) * lower_trunk_length

    hp_src = P["hp_r"] if right else P["hp"]
    lt = hp_src.copy()
    # x is applied along the file's forward axis; y is negated because <upward>
    # is (0,-1,0), i.e. up is -y in file coordinates.
    lt[:, 0] = hp_src[:, 0] - lt_x if right else hp_src[:, 0] + lt_x
    lt[:, 1] = hp_src[:, 1] - lt_y

    # Direction matters: this is the vector from mid-shoulder *to* the lower
    # trunk, matching MATLAB's angle2Points(mid_sh, lt). Reversing it rotates the
    # angle by pi and throws the mid-trunk and head out the back of the rider.
    # The notebook's arctan(dy/dx) is insensitive to the reversal -- which is
    # exactly why its two-quadrant range went unnoticed there.
    residual = lt[:, :2] - mid_sh_xy
    residual_length = np.linalg.norm(residual, axis=1)
    # CORRECTED: four-quadrant.
    residual_angle = np.arctan2(residual[:, 1], residual[:, 0])

    middle_trunk_length = residual_length * bsip["middle_trunk_frac"]
    head_length = bsip["head_length"]
    # Head pitches from ~55 to ~80 deg as the trunk rotates from horizontal to
    # vertical -- a linear fit on the residual trunk angle.
    head_angle = (0.5 * residual_angle + 0.95993 if right
                  else 0.27778 * residual_angle + 1.309)

    mt = lt.copy()
    mt[:, 0] = lt[:, 0] - np.cos(residual_angle) * middle_trunk_length
    mt[:, 1] = lt[:, 1] - np.sin(residual_angle) * middle_trunk_length

    sh_src = P["sh_r"] if right else P["sh"]
    hd = sh_src.copy()
    hd[:, 0] = sh_src[:, 0] - np.cos(head_angle) * head_length
    hd[:, 1] = sh_src[:, 1] - np.sin(head_angle) * head_length

    # -- contralateral z ------------------------------------------------------ #
    # Only one side is measured, so the far side is mirrored across the body at
    # shoulder / hip breadth. Trunk midline sits half a shoulder width across.
    #
    # CORRECTED: the reconstructed limb's lateral excursion is read at its OWN
    # crank phase. MATLAB (and this reference before 2026-08) took the far side's
    # fore-aft and vertical coordinates from half a revolution earlier -- the
    # whole point of the phase shift -- but mirrored its LATERAL coordinate from
    # the measured side at the current instant, i.e. the opposite phase. A knee
    # that tracks toward the midline on the downstroke had its reconstructed
    # partner do the same thing on the upstroke, putting the two close to
    # anti-phase: up to 28 mm of error against a true excursion of about 30 mm.
    # See docs/M0-reconciliation.md section 7.
    #
    # The pelvis and thorax are each ONE rigid body, so the far hip and shoulder
    # still sit across from the near ones at the current instant. Only the limb
    # offsets relative to those landmarks are phase-dependent, and it is only
    # those that move.
    near, far = ("_r", "") if right else ("", "_r")
    sh_z = P["sh" + near][:, 2].copy()
    hp_z = P["hp" + near][:, 2].copy()

    # The far window's own-phase z, captured before the assignments below
    # overwrite it -- these arrays are both the source and the destination.
    far_sh_z = P["sh" + far][:, 2].copy()
    far_hp_z = P["hp" + far][:, 2].copy()

    for v in (hd, mt, lt):
        v[:, 2] = sh_z - sh_width / 2.0

    P["sh" + far][:, 2] = sh_z - sh_width
    for m in ("el", "wr"):
        P[m + far][:, 2] = sh_z - sh_width - (P[m + far][:, 2] - far_sh_z)
    P["hp" + far][:, 2] = hp_z - hp_width
    for m in ("kn", "an", "he", "ft"):
        P[m + far][:, 2] = hp_z - hp_width - (P[m + far][:, 2] - far_hp_z)

    # -- to left-side Vantage coordinates ------------------------------------- #
    # Left view (X,Y,Z) == right view (-X,Y,-Z).
    for v in list(P.values()) + [hd, mt, lt]:
        v[:, 0] *= fwd
        v[:, 2] *= fwd

    # Formed only now, so they pick up the contralateral z and the axis flip.
    mid_sh = (P["sh"] + P["sh_r"]) / 2.0
    mid_hp = (P["hp"] + P["hp_r"]) / 2.0

    # -- segment endpoints ---------------------------------------------------- #
    prox = np.stack([
        hd, mid_sh, mt, lt,
        P["sh_r"], P["el_r"], P["wr_r"], P["hp_r"], P["kn_r"], P["he_r"],
        P["sh"], P["el"], P["wr"], P["hp"], P["kn"], P["he"],
    ], axis=1)
    dist = np.stack([
        mid_sh, mt, lt, mid_hp,
        P["el_r"], P["wr_r"], P["wr_r"], P["kn_r"], P["an_r"], P["ft_r"],
        P["el"], P["wr"], P["wr"], P["kn"], P["an"], P["ft"],
    ], axis=1)

    L = np.asarray(bsip["com"], dtype=float)[None, :, None]
    M = segment_masses(sex, mass, shoe_mass)[None, :, None]

    seg_com = prox + L * (dist - prox)
    com3d = (seg_com * M).sum(axis=1)

    # -- bottom bracket ------------------------------------------------------- #
    # The pedal spindle sits at a fixed offset from the foot marker, measured for
    # this rider's shoe/cleat/pedal stack and stored in the file as psoX/psoZ.
    # Its trajectory is a circle centred on the bottom bracket.
    ft_xy = P["ft"][:, :2]
    f2h = P["he"][:, :2] - ft_xy
    u = f2h / np.linalg.norm(f2h, axis=1)[:, None]
    perp = np.column_stack([-u[:, 1], u[:, 0]])
    if _legacy_spindle:
        # MATLAB ignored psoX/psoZ and used a flat 50 mm perpendicular offset.
        spindle = ft_xy - perp * 50.0
    else:
        spindle = ft_xy + u * pose.pso_x + perp * pose.pso_z

    bb_x, bb_y, crank_length = circle_fit_pratt(spindle[:, 0], spindle[:, 1])

    com2bb = com3d[:, 0] - bb_x

    return {
        "pose": pose,
        "time": time,
        "resampled": rs,
        "markers": P,
        "virtual": {"hd": hd, "mt": mt, "lt": lt,
                    "mid_sh": mid_sh, "mid_hp": mid_hp},
        "delay": delay,
        "peak_locs": locs,
        "trunk_length": trunk_length,
        "residual_angle": residual_angle,
        "seg_com": seg_com,
        "spindle": spindle,
        "bb": (bb_x, bb_y),
        "crank_length": crank_length,
        "com3d": com3d,
        "com2bb": com2bb,
        "com2bb_mean": float(com2bb.mean()),
    }
