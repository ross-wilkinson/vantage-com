# Handoff: rebuild `vantage-com` as a browser app

You are picking this up cold. Read this whole file before touching code.

---

## 1. What this project is

`vantage-com` estimates a **cyclist's 3D center of mass (CoM)** and their **fore-aft
weight distribution relative to the bottom bracket**, from a motion-capture file
produced by the **Retul Vantage** system — commercial bike-fitting hardware used in
bike shops and fit studios worldwide.

Input is a `.pose` file (8 markers, one side of the body). Output is per-frame CoM
position, CoM position relative to the bottom bracket (`com2bb`), and the mean of
that over the capture.

**The opportunity:** professional bike fitters produce `.pose` files routinely and
have no way to get CoM or weight distribution out of them without MATLAB. There is
no free web tool that does this.

## 2. Goal

Rebuild as a **client-side web app**: user drops in a `.pose` file, gets CoM
animation, weight distribution, and charts. No backend, no upload of user data
anywhere — everything runs in the browser. Deployed to GitHub Pages.

**Definition of done:** a fitter can drag a `.pose` file onto a public URL and read
their rider's fore-aft weight distribution, with the numbers agreeing with the
MATLAB reference to within a documented tolerance.

## 3. Reference architecture — read this first

`C:\repos\cycling-sim` is the same author's existing app and is **the template for
this one**. Same shape: file upload → parse → physics/model core → charts.

Read `C:\repos\cycling-sim\HOWTO.md` — a milestone-by-milestone build guide for that
project — and mirror its structure and conventions. Key points to copy:

- **Stack:** React 19, TypeScript, Vite, Tailwind, Recharts, React Router (HashRouter,
  so GitHub Pages deep links work), Vitest + React Testing Library.
- **Separation:** a pure, typed, UI-free model core (`src/physics/` there) with its
  own tests, and components that consume it. Do the same here — put the CoM model in
  `src/model/`, parsers in `src/parsers/`.
- **CI:** `.github/workflows/deploy.yml` runs lint → typecheck → test → build, then
  deploys `dist/` to Pages on push to `main`. Copy it.

Aim for comparable test density (that repo has 130 tests over ~4,600 lines).

## 4. What already exists in this repo

```
code/vantage_com.m          791 lines. THE reference implementation (MATLAB).
code/vantage_com.ipynb      Python port. Partial, and disagrees with the MATLAB (§6).
code/calculateWDF.mlx       Weight distribution factor calculation.
code/comCaclcs4KX.m      One-off driver script.
data/COM Pose files/        29 .pose files across two riders (KX, UD),
                            each in aero/drops/hoods positions, left and right.
data/test/                  More .pose files, plus an .mp4 and .xlsx.
data/com2bb.json            A com2bb series — useful as a fixture.
results/com2bbKX.csv     Per-pose-file mean com2bb, plus _head90/_head180 variants.
results/com2bbUD.csv      Same for the other rider.
docs/com2bbMatlabVsPython.csv   MATLAB vs Python comparison — see §6. Important.
docs/fbd.png                Free-body diagram.
```

**Note:** `data/COM Pose files/UD Pose files/com2bbUD_RECOVERED.csv` was rescued
from a file whose name was corrupted. Its values differ from `results/com2bbUD.csv`
(e.g. −93.19 vs 110.75 on row 1) — probably a different origin or sign convention.
**Ask Ross what it represents before relying on it.**

## 5. The `.pose` file format

Plain XML. Parse with `DOMParser` — no library needed.

```xml
<Motion>
  <title>middle (Left)</title>
  <dateTime>2020-01-02T13:23:55</dateTime>
  <notes><segment>free-text fitter notes</segment></notes>
  <watts></watts>
  <upward>0.0 -1.0 0.0</upward>      <!-- up axis in file coords -->
  <forward>1.0 0.0 0.0</forward>     <!-- forward axis -->
  <viewedSide>L</viewedSide>         <!-- L or R -->
  <psoX>11.6</psoX>
  <psoZ>-34.8</psoZ>
  <stxyz>                            <!-- one per frame -->
    <!-- 0 -->
    <ft>s 11.8680 -96.280 605.575 -2005.941</ft>
    <he>s 11.8726 -205.120 527.822 -2015.756</he>
    <an>s 11.8772 -142.183 493.875 -2021.855</an>
    <kn>s 11.8818 -48.256 185.149 -2044.675</kn>
    <hp>s 11.8864 -208.698 -169.085 -1999.640</hp>
    <sh>s 11.8910 104.989 -528.721 -2006.098</sh>
    <el>s 11.8956 267.445 -312.373 -2007.051</el>
    <wr>s 11.9002 408.015 -158.418 -2001.827</wr>
  </stxyz>
  ...
</Motion>
```

Markers: `ft` foot, `he` heel, `an` ankle, `kn` knee, `hp` hip, `sh` shoulder,
`el` elbow, `wr` wrist.

Each marker line is: `flag time x y z` (millimetres).

**Critical detail — markers are sampled asynchronously.** Within one frame the
timestamps differ by ~4.6 ms per marker (11.8680, 11.8726, 11.8772, …). This is
Retul initialising markers in sequence, and the MATLAB code explicitly compensates
for it by upsampling. **Your parser must preserve the per-marker timestamp**, not
collapse the frame to a single time.

Sample rate is ~18 Hz; the reference file has 92 frames.

## 6. The known discrepancy — resolve this FIRST

`docs/com2bbMatlabVsPython.csv` compares MATLAB and Python outputs over 12 poses.
**They disagree**, systematically:

| quantity | mean Δ (Python − MATLAB) | max abs Δ |
|---|---|---|
| `com2bb` | **+11.3 mm** | 13.8 |
| `bbx` | **−13.9 mm** | 15.0 |
| `bby` | **−14.1 mm** | 15.6 |
| `comx` | −2.5 mm | 3.9 |
| `comy` | +3.8 mm | 9.6 |
| `comz` | +6.0 mm | 23.0 |

The **CoM model itself agrees well** (`comx` within 4 mm). Nearly all the error is in
**bottom-bracket localisation** — `bbx`/`bby` — and it's a consistent offset, not
scatter.

**Root cause hypothesis (high confidence, test this first):** the two implementations
use **different circle-fitting algorithms** on the pedal-spindle trajectory.

- MATLAB `vantage_com.m:547` — `CircleFitByPratt(spindle_rough)` (Pratt 1987)
- Python `vantage_com.ipynb` — `get_circle()`, the Kåsa / "algebraic" least-squares
  fit copied from the SciPy cookbook

These are known to give different centres on noisy or partial arcs. Verify by running
both fits on the same `spindle_rough` input and comparing centres. If that's it,
**decide which is correct** (Pratt is generally the better-conditioned estimator, and
the MATLAB is the original) and make the TS port match that one.

**A second likely contributor:** MATLAB's `interp()` (line 290–293) is a *FIR lowpass
interpolator*, not linear interpolation. A naive linear resample in TypeScript will
not reproduce it. Match the filter or document the deviation.

Also note the upsample factor is `round(200/freq)` — with freq ≈ 18 Hz that's 11, so
the true output rate is ~198 Hz, not the 200 Hz the docstring claims.

**Do not start porting until you can explain the 14 mm.** Everything downstream
inherits it.

## 7. The model

`vantage_com.m` builds a rigid-segment model. Anthropometrics come from:

- de Leva (1996), *J. Biomech.* 29(9):1223–1230 — Zatsiorsky-Seluyanov adjustments
- Tisserand, Robert, Dumas & Chèze (2016), *Gait & Posture* 48:64–67 — simplified marker set
- Dumas & Wojtusch (2017), *Handbook of Human Motion*

Documented model assumptions (from the MATLAB header): left/right symmetry; head+neck
segment roughly aligned with the upper trunk (~45°); hand length 0; foot length is
calcaneus to MTP joint.

Parameters, with defaults:

| param | default (male) | default (female) |
|---|---|---|
| `mass` | 78.05 kg | 64.26 kg |
| `sacralAngle` | 54° | 54° |
| `sh_width` | 411 mm | 367 mm |
| `hp_width` | 296 mm | 291 mm |
| `shoeMass` | 1 kg | 1 kg |

All of these should be user-editable inputs in the UI.

## 8. Milestones

**M0 — Reconcile the reference implementations.** Test the circle-fit hypothesis in
§6. Produce a written note in `docs/` stating which implementation is authoritative
and why. Nothing else starts until this is settled.

**M1 — Golden fixtures.** From the authoritative implementation, export per-frame
intermediates for 2–3 `.pose` files: parsed markers, resampled markers, spindle
trajectory, fitted circle centre/radius, per-frame CoM, `com2bb`. Commit as JSON test
fixtures. These are what you test the port against — without them you're guessing.

**M2 — Scaffold.** Vite + React 19 + TS + Tailwind + Vitest, mirroring cycling-sim.
ESLint, Prettier, `tsconfig` project refs. CI green on an empty app.

**M3 — Parser.** `.pose` → typed structure. Preserve per-marker timestamps (§5).
Test against real files in `data/`. Handle malformed input with clear errors
(cycling-sim's `src/parsers/errors.ts` is a good pattern).

**M4 — Resampling.** 18 Hz → ~198 Hz. Match MATLAB `interp()` semantics or document
the deviation and quantify its effect on `com2bb`.

**M5 — Segment model → CoM.** Port the anthropometric model. Test each frame against
the M1 fixtures.

**M6 — Circle fit → bottom bracket → `com2bb`.** Implement the algorithm chosen in
M0. This is where the historical bug lives — test it hard.

**M7 — UI.** File dropzone; parameter panel (sex, mass, sacral angle, shoulder/hip
width, shoe mass); CoM animation over the crank cycle; `com2bb` chart; weight
distribution readout. Steal component patterns from cycling-sim.

**M8 — CI/CD.** Copy cycling-sim's workflow. Deploy to Pages. Confirm the one-time
repo setting: Settings → Pages → Source = "GitHub Actions".

## 9. Gotchas

- **This repo was authored on macOS** and until recently could not be checked out on
  Windows at all — it contained `Icon\r` files and a path with `:` and `\` in the
  filename. That's fixed (commit `4056005`), but if you see odd history around those
  paths, that's why. Don't reintroduce macOS-only filenames.
- The `.mlx` and `.ipynb` files are binary-ish; read them with a parser, don't grep.
- Marker coordinates are **millimetres**, and the z values (~−2000) suggest the origin
  is well outside the rider. Don't assume a rider-centred frame; use `<upward>`,
  `<forward>`, and `<viewedSide>` to establish orientation.
- `viewedSide` L vs R changes sign conventions. The `results/` CSVs cover both — use
  them to check you've handled the flip.

## 10. Ask Ross

1. What is `com2bbUD_RECOVERED.csv`? Different origin, or a superseded model?
2. What do the `_head90` / `_head180` result variants represent?
3. Is Pratt the intended circle fit, or was the Python version the correction?
4. What tolerance counts as "agreeing with MATLAB" for the shipped app?
