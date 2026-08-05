# M0 — Reconciling the MATLAB and Python reference implementations

**Status:** closed. Analysis complete, decisions recorded in §6.
**Date:** 2026-08-03

---

## Summary

The 14 mm bottom-bracket discrepancy documented in `HANDOFF.md` §6 is **fully
explained**, but *not* by the hypothesis stated there.

- The circle-fit hypothesis is **falsified**. Pratt and Kåsa agree to **0.0015 mm**
  on this data.
- The actual cause is the **pedal-spindle offset model**. MATLAB hardcodes a 50 mm
  perpendicular offset; Python uses the per-session `psoX`/`psoZ` values recorded in
  the `.pose` file itself.
- Investigating this surfaced **two further defects, one in each implementation**.
  Neither reference is correct as it stands, so neither can be adopted wholesale as
  "authoritative".

---

## 1. Method

No MATLAB licence was needed. `vantage_com.m` ends with `save(...)` of the entire
workspace, and a `.mat` file is committed next to every `.pose` file. These contain
MATLAB's exact intermediates — `C` (synchronised markers), `spindle_rough`, `c`
(fitted circle), `com3d`, `com2bb`.

Every comparison below runs both candidate algorithms on **identical MATLAB-produced
input**, which isolates each algorithmic difference from resampling noise.

## 2. The circle fit is not the cause

Run on MATLAB's own `spindle_rough` from `aero 1 (Left)`:

| fit | centre x | centre y | radius |
|---|---|---|---|
| MATLAB saved `c` (Pratt) | −410.822371 | 415.091376 | 173.890451 |
| Pratt, reimplemented | −410.822371 | 415.091376 | 173.890451 |
| Kåsa / algebraic (SciPy cookbook) | −410.820903 | 415.091281 | 173.831962 |

Pratt and Kåsa differ by **0.0015 mm in x, 0.0001 mm in y**. This is expected: Pratt
and Kåsa diverge on short or noisy arcs, but the pedal spindle traces ~7 complete
revolutions here. On a fully sampled circle the two estimators are equivalent.

The reimplementation reproduces MATLAB's `CircleFitByPratt` to 10 decimal places, so
the algorithm is settled and portable regardless of which construction feeds it.

## 3. The actual cause: pedal-spindle offset

Both implementations build a virtual pedal-spindle marker from the foot (`ft`) and
heel (`he`) markers, then fit a circle to its trajectory. They construct it differently.

**MATLAB** (`vantage_com.m:532–544`) — fixed 50 mm, perpendicular only:

```
vp            = [f2h_y, −f2h_x]          % perpendicular to foot→heel
spindle_rough = ft + 50 · unit(vp)
```

**Python** (`vantage_com.ipynb`) — uses the file's own `psoX` / `psoZ`:

```
u             = unit(he − ft)
perp(a)       = [−a_y, a_x]
spindle       = ft + u·psoX + perp(u)·psoZ
```

The two perpendicular conventions are *opposite in sign*, but `psoZ` is negative in
every file, so both offsets point the same way. The real differences are:

1. Python adds **19.5 mm along the foot→heel axis** (`psoX`); MATLAB adds nothing.
2. Python's perpendicular magnitude is **|psoZ| = 43.0 mm**, not 50 mm.

Net per-frame offset difference ≈ 20.7 mm. Because foot orientation is roughly fixed
through the pedal stroke, this does *not* average out — it translates the whole
trajectory, and therefore the fitted centre, by ≈ (−13.6, −14.4) mm.

### Validation

Both constructions were run on MATLAB's `C` markers for all 12 files in
`docs/com2bbMatlabVsPython.csv` and compared against each implementation's published
bottom bracket:

| file | MATLAB bb | 50 mm repro | Python bb | pso repro | max err |
|---|---|---|---|---|---|
| aero 1 (Left) | −410.8, 415.1 | −410.8, 415.1 | −424.4, 400.7 | −424.3, 400.6 | 0.13 |
| aero 1 (Right) | 42.4, 423.1 | 42.4, 423.1 | 27.4, 410.0 | 27.4, 409.9 | 0.07 |
| aero 2 (Left) | −411.0, 415.5 | −411.0, 415.5 | −424.8, 401.3 | −424.9, 401.3 | 0.07 |
| aero 2 (Right) | 42.5, 422.6 | 42.5, 422.6 | 27.9, 409.2 | 27.9, 409.0 | 0.20 |
| drops 1 (Left) | −410.2, 414.3 | −410.2, 414.3 | −423.8, 400.0 | −423.8, 399.8 | 0.18 |
| drops 1 (Right) | 42.9, 422.2 | 42.9, 422.2 | 28.1, 408.7 | 28.4, 408.5 | 0.26 |
| drops 2 (Left) | −409.5, 413.5 | −409.5, 413.5 | −422.4, 398.6 | −422.2, 398.5 | 0.20 |
| drops 2 (Right) | 42.0, 422.2 | 42.0, 422.2 | 27.6, 408.5 | 27.6, 408.5 | 0.02 |
| hoods 1 (Left) | −409.2, 412.9 | −409.2, 412.9 | −422.4, 398.2 | −421.6, 397.8 | 0.77 |
| hoods 1 (Right) | 43.2, 421.6 | 43.2, 421.6 | 29.2, 407.5 | 29.3, 407.4 | 0.08 |
| hoods 2 (Left) | −409.9, 412.0 | −409.9, 412.0 | −422.2, 396.4 | −421.9, 396.3 | 0.31 |
| hoods 2 (Right) | 43.6, 420.8 | 43.6, 420.8 | 29.1, 407.2 | 29.8, 406.8 | 0.66 |

The spindle construction alone accounts for the entire discrepancy on both sides, to
better than 0.8 mm. The sub-millimetre residual is upstream resampling (§5.3), since
both reproductions were fed MATLAB's markers.

Since `com2bb = comx − bbx`, this also explains the `com2bb` offset:
`Δcom2bb = Δcomx − Δbbx = −2.5 − (−13.9) = +11.4 mm`, matching the observed +11.3 mm.

### Which is right?

**Python.** `psoX`/`psoZ` is the *pedal spindle offset* — the measured offset from
the foot marker to the pedal spindle for that rider's shoe, cleat and pedal stack,
recorded by Retul during fit setup. Surveyed across all 24 pose files it is constant
per rider and differs between riders:

| rider | psoX | psoZ | magnitude |
|---|---|---|---|
| KX | 19.5 | −43.0 | 47.2 mm |
| UD | 17.0 | −42.3 | 45.6 mm |

MATLAB's 50 mm is a reasonable hardcoded approximation of exactly this quantity
(45.6–47.2 mm observed), written before the `pso` fields were used. Using the value
the hardware actually measured is strictly better, is per-rider, and costs nothing.

## 4. Defect found in MATLAB: trunk length

`vantage_com.m:334–335`:

```matlab
trunkLength(i) = norm(mean([C.sh(i,[2 3]); C.sh_r(i,[2 3])]) ...
    - mean([C.hp(i,[2 3])  C.hp_r(i,[2 3])]));
%                        ^^ space, not semicolon
```

The shoulder term uses `;` (vertical concat → 1×2 mid-shoulder point, correct). The
hip term uses a **space** (horizontal concat → 1×4 row), so `mean` returns a
**scalar**, which MATLAB then broadcasts against a 2-vector.

Confirmed against the saved workspace — the buggy expression reproduces MATLAB's
stored `trunkLength` exactly:

| | first 3 frames |
|---|---|
| saved `trunkLength` | 417.719, 417.252, 416.813 |
| scalar-mean bug reproduced | 417.719, 417.252, 416.813 |
| correct mid-hip version | 522.517, 522.589, 522.668 |

**Trunk length is understated by ~105 mm — about 20%.** It propagates into
`lowerTrunkLength` → the lower-trunk virtual marker → `residualTrunkLength` →
`middleTrunkLength`, i.e. into three trunk segments carrying ~43% of body mass.

This is why the two implementations' `comx` values still differ by a few mm after
the bottom bracket is accounted for — Python computes trunk length from ipsilateral
shoulder-to-hip, which is a third variant again, but not this bug.

## 5. Defects found in Python

### 5.1 Shoe mass is double-counted (material)

MATLAB (`:276–279`) removes `relativeShoeMass/16` from all 16 segments, then adds
`relativeShoeMass/2` to each foot — total mass conserved.

Python adds the **full** `relativeShoeMass` to each foot:

```python
M = M - (relativeShoeMass / nSegments)
M[9]  = M[9] + relativeShoeMass    # MATLAB: + relativeShoeMass/2
M[15] = M[9]
```

| | Σ M | foot fraction |
|---|---|---|
| base | 1.000000 | 0.013700 |
| MATLAB | 1.000000 | 0.019305 |
| Python | **1.012812** | 0.025712 |

Python's model weighs 1.28% more than the rider and puts two shoes on each foot.
MATLAB is correct here.

### 5.2 `arctan` instead of `atan2` (material)

MATLAB uses `angle2Points` (four-quadrant, full 2π range). Python uses
`np.arctan(dy/dx)`, which is two-quadrant and wraps to ±π/2. `residualTrunkAngle`
drives both the middle-trunk and head virtual markers, so any frame in the wrong
quadrant places the head and mid-trunk on the wrong side of the body.

**Direction matters, and it is easy to get wrong.** MATLAB's
`angle2Points(mid_sh, lt)` is the vector *from* mid-shoulder *to* the lower trunk.
Reversing the operands rotates the angle by π, which sends the mid-trunk and head
out the back of the rider — worth ~46 mm on `comx`. `arctan(dy/dx)` returns the
same value for a vector and its negation, so the notebook is insensitive to the
reversal; the ambiguity only becomes load-bearing once you switch to `atan2`. Any
port must take the direction from MATLAB, not from the notebook.

### 5.3 Other divergences (noted, not yet quantified)

- **Resampling.** MATLAB `interp()` is an FIR lowpass interpolator at integer factor
  `round(200/freq)` = 11 (→ ~198 Hz, not 200). Python uses `np.interp` (piecewise
  linear) onto a common time grid. Both correct the asynchronous marker init, by
  different routes.
- **Head / middle-trunk sign conventions** differ between the two on the `L` branch
  (MATLAB subtracts `mt_x`, Python adds it).
- **Contralateral z-offsets.** For `R`, MATLAB bases head/mid/lower-trunk z on
  shoulder ± `sh_width/2`; Python uses `hipWidth/2` for mid and lower trunk.
- **Peak finding.** Python's hand-rolled `find_peaks` has an operator-precedence bug
  (`np.sum(pre_k) == w2 & np.sum(post_k) == w2` chains comparisons rather than
  `and`-ing them). Affects the phase shift used to synthesise contralateral markers.

## 6. Recommendation

There is **no single authoritative implementation to port**. Each is correct where
the other is wrong:

| component | adopt | reason |
|---|---|---|
| circle fit | **Pratt** | matches MATLAB exactly; better conditioned on partial arcs |
| pedal spindle offset | **Python** (`psoX`/`psoZ`) | per-rider measured calibration, not a constant |
| shoe mass | **MATLAB** | conserves total body mass |
| trunk angle | **MATLAB** (`atan2`) | four-quadrant |
| trunk length | **neither** — fix to mid-shoulder → mid-hip | both are wrong, differently |

The TypeScript port should therefore be a **corrected synthesis**, not a
bit-for-bit port of either. This changes the M1 fixture strategy: MATLAB's `.mat`
files remain excellent fixtures for *stage-by-stage* validation (parser, resampling,
circle fit, segment endpoints), but the end-to-end `com2bb` numbers in `results/`
cannot be the acceptance target, because they carry the trunk-length bug.

### Decisions (Ross, 2026-08-03)

1. **Trunk-length bug: fix it, and document the change.** The app ships the
   corrected mid-shoulder → mid-hip trunk length. The shift from the published
   `results/` figures must be quantified in writing so the revision is deliberate
   and traceable — see `docs/trunk-length-revision.md` (to be written at M5, once
   the corrected model can produce the new numbers).

2. **`_head90` / `_head180` are a sensitivity analysis on head angle** — head fixed
   at 90° and 180° against the model's estimated angle (`headEst`). They are not
   alternative ground truth and the port is not required to reproduce them.
   *Implication for M7:* head angle is a known sensitivity, so expose it as an
   advanced parameter in the UI rather than burying it as a constant.

3. **Acceptance tolerance: ±5 mm on `com2bb`.** Below the threshold of practical
   significance for a bike fit, and achievable without bit-matching MATLAB's FIR
   `interp()`. M4 may therefore use a documented resampling deviation, provided its
   effect on `com2bb` is measured and stays inside this budget.

### Consequences for the milestone plan

- **M1** must generate fixtures from a *corrected reference*, not from either
  existing implementation. MATLAB's `.mat` files stay useful as stage-by-stage
  fixtures for the stages that are not implicated (parsing, resampling, circle fit,
  segment endpoints given markers).
- **M5** owns the trunk-length fix and the revision note.
- **M7** exposes head angle as a parameter.

## 7. Defect found during the port: contralateral lateral phase

Found while porting the body model at M5, in both MATLAB and the Python reference.

The reconstructed side of the body is the measured side replayed half a crank
revolution later. That phase shift is applied to the fore-aft and vertical
coordinates, which is the whole point of it — but **not to the lateral
coordinate**. The far limb's sideways offset was mirrored from the measured limb
at the *current* instant, half a revolution out from the rest of its own body.

Concretely: a knee that tracks toward the midline on the downstroke had its
reconstructed partner do the same thing on the *upstroke*. The two legs were
close to anti-phase laterally while being correctly anti-phase in every other
axis.

### Why it went unnoticed for five years

`com2bb`, the number the tool exists to report, is **fore-aft only**. The defect
lives entirely in *z*. Nothing in the published results, and nothing in the
MATLAB validation, ever read the affected axis. It became visible here only
because the port asserted a property nobody had asserted before — that the left
and right thigh must measure the same length — and that assertion failed by
0.07 mm.

That is the general lesson worth recording: the bug was reachable only from a
*property* test. No amount of comparing outputs against the reference would have
found it, because the reference had it too.

### Decision (Ross, 2026-08-05)

**Fix it, in the reference as well as the port, and regenerate the fixtures.**

> "if there is movement of the knee toward the midline during the downstroke,
> that should also happen on the mirrored side during its downstroke not
> upstroke."

Fixing the reference rather than the port alone matters: had only the TypeScript
changed, every affected fixture assertion would have become a documented
exception, and the fixtures would have stopped being an acceptance target.

The corrected rule distinguishes two things the old code conflated:

| quantity | phase | why |
|---|---|---|
| far hip, far shoulder | **current instant** | the pelvis and thorax are each one rigid body; there is only one of each |
| far limb offsets from those landmarks | **own phase** (source frame `i`) | limb excursion is phase-dependent, and this is the frame its *x* and *y* already come from |

Getting that split the other way round would swing the whole trunk — over 40% of
body mass — side to side once per revolution.

### Effect, measured on the three golden fixtures

Regeneration changed **only** the reconstructed side's *z*. Fore-aft and vertical
are bit-identical, as are the pedal spindle path, the bottom-bracket fit, the
crank length, and every `com2bb` value.

| quantity | change |
|---|---|
| reconstructed knee, lateral | RMS 10.1–16.6 mm, max 31.8 mm (own excursion 17–50 mm) |
| whole-body CoM, lateral, per frame | RMS 0.6–2.3 mm, max 3.8 mm (signal SD 5.5–7.5 mm) |
| whole-body CoM, lateral, mean | < 0.03 mm |
| `com2bb` (all frames, all fixtures) | **unchanged** |
| `fixtures/index.json` headline numbers | **unchanged** |

The CoM moves far less than the knee because the trunk, which dominates the mass,
is not phase-dependent and does not move at all.

Pinned by `reflects the reconstructed knee at its own crank phase, not the
measured one` and `places the reconstructed pelvis and thorax at the current
instant` in `src/model/bodyModel.test.ts`. Both assert the corrected behaviour
*and* that it differs measurably from the old, so a regression fails rather than
passing quietly.

## 8. Not a defect: female segment-CoM asymmetry

The female CoM table has a left forearm (0.4559) and left hand (0.7474) differing
from their right-side counterparts (0.4592, 0.7534), in a model that otherwise
treats limbs as mirror images. Flagged during the port as a suspected
transcription slip.

**It is not.** This is measured asymmetry in de Leva's female sample, most likely
right-limb dominance producing slightly larger right-side segments across the
population (Ross, 2026-08-05). Reproduced exactly; the model does not symmetrise
it. The male table carries no equivalent asymmetry.
