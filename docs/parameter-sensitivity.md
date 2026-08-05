# Parameter sensitivity

**Date:** 2026-08-04
**Applies to:** M7 (UI) and to how `com2bb` should be presented to a fitter.

`HANDOFF.md` §7 lists six rider parameters and says "all of these should be
user-editable inputs in the UI". They are not equally important, and two of them do
not affect the headline number at all. Measured on `KX/aero 1 (Left)` with the
corrected model (baseline `com2bb` = 136.68 mm):

| parameter | change | Δ `com2bb` |
|---|---|---|
| `sacralAngle` | 54° → 70° | **−6.10 mm** |
| `sacralAngle` | 54° → 40° | **+4.36 mm** |
| `sex` | male → female | −4.85 mm |
| `shoeMass` | 1.0 → 0.0 kg | +3.75 mm |
| `shoeMass` | 1.0 → 2.0 kg | −3.75 mm |
| `mass` | 78.05 → 50 kg | −2.10 mm |
| `mass` | 78.05 → 120 kg | +1.31 mm |
| `sh_width` | 411 → 450 mm | **0.00 mm** |
| `hp_width` | 296 → 370 mm | **0.00 mm** |

## What this means

**Shoulder and hip width do not affect `com2bb`.** They position the contralateral
markers laterally, so they move the CoM in *z* only — 39 mm of extra shoulder width
moves `com3d.z` by −27.8 mm and leaves *x* and *y* bit-identical. Since `com2bb` is
the *x* component, the zero is real behaviour, not an unwired input. They still
matter for the 3-D animation and for any medial-lateral readout.

*UI implication:* do not present these next to the fore-aft number as if they tune
it. A fitter who carefully measures shoulder breadth expecting it to change the
weight distribution will lose trust in the tool when it doesn't move.

**Rider mass is nearly a no-op**, and only moves the number at all through a side
effect. Segment masses are *fractions* of body mass, so total mass cancels out of a
weighted centroid entirely. The residual 1–2 mm comes solely from `shoeMass` being
an absolute figure: changing body mass changes `shoeMass/mass`, which is the one
place an absolute mass enters. A 70 kg range moves `com2bb` by 3.4 mm.

*UI implication:* mass is still needed for the weight-distribution output in
kg or newtons on each wheel — but for the CoM *position* it is close to irrelevant.
Worth not making it the most prominent field.

**`sacralAngle` is the dominant input.** It is also the only one that is *estimated
rather than measured* — the default 54° is a population value, not something the
Retul capture provides. A plausible ±14° of rider-to-rider variation moves `com2bb`
by 4–6 mm, which is **larger than the entire ±5 mm port-fidelity budget**.

*UI implication:* this deserves the most prominent treatment, a stated default, and
ideally a visible indication of how much the answer moves across its plausible
range. It is the single biggest source of uncertainty in the output.

**`shoeMass` outranks rider mass** (3.75 mm per kg), because it is applied as an
absolute mass at the extreme end of a fast-moving segment.

## Consequence for how the number is reported

Ranked by influence, the model's own inputs contribute more uncertainty than any
numerical concern addressed at M0/M1:

| source | magnitude |
|---|---|
| `sacralAngle` uncertainty (±14°) | 4–6 mm |
| left/right capture repeatability (clean data) | 1.4 mm |
| resampling / interpolation choice | ≤0.5 mm |
| circle-fit algorithm (Pratt vs Kåsa) | 0.0015 mm |

Chasing sub-millimetre numerical fidelity while the sacral angle is a population
guess would be false precision. **`com2bb` should be reported to the nearest
millimetre at most**, and the UI should make clear which inputs were measured and
which were assumed.

This does not weaken the ±5 mm tolerance — that budget governs port fidelity
against the Python reference, which is a separate question from how accurately the
model describes the rider. See `docs/trunk-length-revision.md` §6.
