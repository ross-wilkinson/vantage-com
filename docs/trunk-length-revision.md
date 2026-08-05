# Revision of published `com2bb` results

**Date:** 2026-08-03
**Applies to:** `results/com2bbKX.csv`, `results/com2bbUD.csv` and the
`_head90` / `_head180` variants.

This note discharges decision 1 in `docs/M0-reconciliation.md` §6 — the corrections
identified at M0 change every published `com2bb` figure, and that change is recorded
here rather than made silently.

---

## 1. What changed

Four defects were found across the two 2021 reference implementations. Three affect
the numbers in `results/`:

| # | correction | source of the defect |
|---|---|---|
| 1 | pedal spindle offset now read from the file's `psoX`/`psoZ` | MATLAB hardcoded 50 mm perpendicular |
| 2 | trunk length measured mid-shoulder → mid-hip | MATLAB `vantage_com.m:335` concat typo, ~20% short |
| 3 | four-quadrant `atan2` for the residual trunk angle | notebook only; MATLAB was already correct |
| 4 | shoe mass split half per foot | notebook only; MATLAB was already correct |

Corrections 3 and 4 were defects in the *Python notebook*, not in the MATLAB that
produced `results/`. So the published figures move only because of **1** and **2**.

## 2. Verification that nothing else moved

The corrected implementation carries `_legacy_trunk_length` and `_legacy_spindle`
flags that reinstate the two MATLAB behaviours. With both switched on it reproduces
MATLAB's published output across all 12 files in `docs/com2bbMatlabVsPython.csv`:

| quantity | mean abs Δ | max abs Δ |
|---|---|---|
| `com2bb` | 0.15 mm | 0.50 mm |
| `bbx` | 0.14 mm | 0.47 mm |
| `comx` | 0.07 mm | 0.17 mm |
| `comy` | 0.10 mm | 0.26 mm |
| `comz` | 0.34 mm | 0.81 mm |

Sub-millimetre agreement, and the entire residual is resampling (§5). **Every
difference reported below is therefore an intended correction, not a porting
error.** This is the check that makes the revision trustworthy.

## 3. Effect of each correction, separately

Ablated over the 12 KX captures:

| correction | mean Δ `com2bb` |
|---|---|
| pedal spindle offset (`pso`) | **+13.7 mm** |
| trunk length | +0.4 mm (range −3.8 to +3.4) |
| both | +14.1 mm |

The trunk-length fix is nearly neutral on `com2bb` despite being a 20% error in
trunk length. It only relocates the lower-trunk virtual marker along the sacral
direction (≈29 mm), and the middle-trunk and head markers largely absorb it. It
still matters — it was wrong, and it moves `comy` and the animated skeleton
visibly — but it is not what shifts the headline number.

**The revision is dominated by the pedal spindle offset.**

## 4. Revised figures

All 24 captures, 2021 method vs corrected:

| rider | capture | 2021 | corrected | Δ | crank est. |
|---|---|---|---|---|---|
| KX | aero 1 (Left) | 120.3 | 136.7 | +16.4 | 172.3 |
| KX | aero 1 (Right) | 99.5 | 113.5 | +14.0 | 174.5 |
| KX | aero 2 (Left) | 120.3 | 137.2 | +16.9 | 171.8 |
| KX | aero 2 (Right) | 98.3 | 111.5 | +13.2 | 174.4 |
| KX | drops 1 (Left) | 71.9 | 88.8 | +16.9 | 172.2 |
| KX | drops 1 (Right) | 66.5 | 78.3 | +11.8 | 174.8 |
| KX | drops 2 (Left) | 79.9 | 96.1 | +16.2 | 173.2 |
| KX | drops 2 (Right) | 64.8 | 76.5 | +11.7 | 175.3 |
| KX | hoods 1 (Left) | 59.4 | 75.2 | +15.8 | 172.9 |
| KX | hoods 1 (Right) | 47.6 | 57.9 | +10.3 | 175.2 |
| KX | hoods 2 (Left) | 62.4 | 77.9 | +15.4 | 172.6 |
| KX | hoods 2 (Right) | 52.2 | 62.3 | +10.1 | 175.2 |
| UD | Aero 1 (Left) | 109.8 | 122.7 | +12.9 | 171.8 |
| UD | Aero 1 (Right) | 111.1 | 120.9 | +9.8 | 172.6 |
| UD | Aero 2 (Left) | 111.1 | 123.6 | +12.5 | 171.6 |
| UD | Aero 2 (Right) | 112.5 | 122.1 | +9.6 | 172.6 |
| UD | Drops (Right) | 81.0 | 88.9 | +7.9 | 173.0 |
| UD | Drops 2 (Right) | 82.3 | 90.2 | +7.9 | 173.2 |
| UD | Hoods (Right) | 68.6 | 76.1 | +7.5 | 172.6 |
| UD | Hoods 2 (Right) | 69.8 | 77.4 | +7.6 | 172.6 |
| UD | drops (Left) | 75.7 | 88.5 | +12.9 | 171.5 |
| UD | drops 2 (Left) | 79.2 | 92.1 | +12.9 | 171.6 |
| UD | hoods (Left) | 62.1 | 75.2 | +13.2 | 171.8 |
| UD | hoods 2 (Left) | 62.1 | 75.6 | +13.5 | 171.9 |

**Every value increases**, by +7.5 to +16.9 mm (mean +12.4 mm). The rider's CoM is
further forward of the bottom bracket than the 2021 figures reported. Rank order
within a rider is preserved, so any *relative* conclusion (aero further forward than
hoods, etc.) is unaffected.

The `results/` CSVs use capture names that no longer map cleanly onto the files in
`data/` (`aero (Left).pose` vs `aero 1 (Left).pose`, and a `drops 2 (Left) rotated`
that has no surviving `.pose` — itself corroborating the rotating platform in §5).
The table above is generated directly from the 24 `.pose` files that do exist and
supersedes them.

**On anthropometrics.** `code/comCaclcs4KX.m` shows the published CSVs were produced
with rider-specific values (KX: 91.6 kg, shoulder 450, hip 370; UD: 78.8 kg, 411,
296) rather than the defaults used in the table above. This turns out not to matter:
re-running the 2021 algorithm on `aero 1 (Left)` with the driver's parameters gives
120.82 mm against 120.27 mm with defaults — **0.55 mm**. Shoulder and hip width have
*exactly* no effect on `com2bb`, and body mass almost none, because segment masses
are fractions of body mass and cancel out of a weighted centroid. See
`docs/parameter-sensitivity.md`.

## 5. Two independent accuracy checks

Neither reference implementation validated against anything physical. Two checks are
now possible, and both support the corrections.

### Crank length falls out of the fit

The circle fitted to the pedal-spindle trajectory has a radius that is the crank
length — a quantity never used by the model, so it is a free check.

| | mean | range |
|---|---|---|
| all 24 captures | 173.0 mm | 171.5 – 175.3 |

Production cranks come in 170 / 172.5 / 175 mm. The estimates land on real hardware
sizes, and within one rider and side the spread is 0.4–1.4 mm.

### Left/right agreement

The same rider in the same position, captured from each side, must give the same
`com2bb`. This is a pure consistency check with no ground truth needed.

| rider | mean abs L−R, 2021 | mean abs L−R, corrected |
|---|---|---|
| UD | 4.2 mm | **1.4 mm** |
| KX | 14.2 mm | 18.7 mm |

For UD the corrections improve internal consistency **threefold**, to well inside
the ±5 mm tolerance. For KX the disagreement is large under *both* methods and
gets somewhat worse.

**This is a capture artefact, not a model error.** KX was recorded on a rotating
platform that locked at 0° and 180°; the rider was turned to face the other way to
capture the second side. Rotating the subject rather than the camera introduces
perspective/parallax error in whichever capture sat at 180°, because the Retul
camera no longer views the markers from its calibrated geometry.

The crank-length estimate corroborates this independently. KX's two sides disagree
at 172.5 mm (left) vs 174.9 mm (right), where UD's agree to 1.1 mm — yet each KX
side is individually consistent to ~1 mm across six captures. A rider cannot have
two different cranks, so one side carries a systematic geometric bias.

**Consequences:**

- **UD is the left/right validation dataset.** KX must not be used to assess model
  accuracy, since its two sides are not viewing the same geometry.
- KX's captures remain valid *within* a side — the six left-side captures agree
  with each other to ~1 mm on crank length, as do the six right-side. Comparisons
  between KX's riding positions are sound provided they use one side throughout.
- **Which KX side is biased is determinable.** The crank-length estimates bracket
  two real hardware sizes (172.5 and 175 mm). If KX's actual crank length is known,
  the side matching it is the 0° capture and the other is the rotated one.

More generally: left/right disagreement is a useful **data-quality signal**, not
just a validation statistic. A capture pair disagreeing by ~18 mm when the model is
repeatable to ~1.4 mm is telling the fitter something about the capture. Worth
surfacing in the app if both sides are ever loaded together (M7).

## 6. On tolerance

The agreed ±5 mm acceptance tolerance is a **port-fidelity** budget: how far the
TypeScript output may drift from this Python reference. It is not a claim about the
model's absolute accuracy against a force-plate CoM measurement, which nothing in
this repo establishes. The left/right check above is the closest thing to an
accuracy figure available, and it puts the model's own repeatability at ~1.4 mm on
clean data.

Worth keeping distinct in anything user-facing.

## 7. Resampling

MATLAB's `interp()` is an FIR lowpass interpolator at integer factor
`round(200/freq)` = 11, giving ~198 Hz rather than the documented 200 Hz. The
corrected reference instead evaluates a natural cubic spline for every marker on one
shared 200 Hz grid, which is what actually removes the ~4.6 ms per-marker init skew.

Measured effect on `com2bb`:

| comparison | mean Δ | max abs Δ |
|---|---|---|
| vs MATLAB FIR `interp()` | — | **0.50 mm** (bounded by §2) |
| linear vs cubic on the shared grid | +0.12 mm | 0.17 mm |
| 400 Hz vs 200 Hz | +0.00 mm | 0.02 mm |

The 200 Hz result is converged, and the choice of interpolator is worth ≤0.2 mm out
of a 5 mm budget. HANDOFF §6's concern that "a naive linear resample in TypeScript
will not reproduce it" is real but immaterial at this tolerance — **linear
interpolation would be acceptable in the port.** Cubic is kept because it is only
~30 lines and removes the question.
