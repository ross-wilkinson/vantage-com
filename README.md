# Vantage Pose Visualizer

Estimate a cyclist's three-dimensional centre of mass, fore-aft balance, wheel
loading and mechanical energy from a Retul Vantage `.pose` capture — entirely in
the browser.

**[Open the app →](https://ross-wilkinson.github.io/vantage-com/)**

[![CI](https://github.com/ross-wilkinson/vantage-com/actions/workflows/deploy.yml/badge.svg)](https://github.com/ross-wilkinson/vantage-com/actions/workflows/deploy.yml)

Your capture never leaves your machine. There is no server, no upload, and no
account — the file is read by JavaScript running in your own browser, and the
whole model runs there in a few milliseconds.

---

## The problem

Knowing where a rider's mass sits is fundamental to bike fitting, handling and
frame design. Measuring it properly is not: a research-grade estimate of
whole-body centre of mass needs upward of 38 tracked markers, a laboratory, and
an afternoon.

A Retul Vantage capture has **eight markers, down one side of the rider**. That
is the constraint this project works within, and everything interesting about it
follows from taking that constraint seriously — reconstructing what can honestly
be reconstructed, and being explicit about the rest.

## What it does

```mermaid
flowchart LR
  A[".pose XML"] --> B["Parse<br/>8 markers, own timelines"]
  B --> C["Resample<br/>cubic spline, 200 Hz"]
  C --> D["Body model<br/>16 segments"]
  D --> E["Centre of mass<br/>mass-weighted"]
  D --> F["Bottom bracket<br/>circle fit to pedal path"]
  E --> G["Balance<br/>wheel loads<br/>energy"]
  F --> G
```

Vantage samples its eight markers **sequentially**, so each arrives on its own
timeline. They are interpolated onto a shared 200 Hz grid before anything else
happens — otherwise every downstream calculation quietly mixes instants.

The far side of the body is reconstructed by replaying the measured side **half a
crank revolution later** and reflecting it across the rider's midline. Trunk and
head are subdivided using de Leva's proportions and hung off the measured hip at
a sacral angle. Sixteen segments are then summed into a whole-body centre of
mass.

The **bottom bracket is never measured** — it is recovered by fitting a circle to
the pedal spindle's own path, which also yields the crank length. That fitted
crank length is the free validation check: cranks come in 2.5 mm steps between
165 and 180 mm, so a fit that lands somewhere impossible tells you the spindle
geometry is wrong before any of the results are believed.

## What you get

| Output                  | What it tells you                                                                   |
| ----------------------- | ----------------------------------------------------------------------------------- |
| **Fore-aft balance**    | Centre of mass relative to the bottom bracket, in millimetres, over time            |
| **Wheel loading**       | The share of rider weight on each wheel — position, handling, frame design          |
| **Mechanical energy**   | Total, potential and kinetic energy of the centre of mass, in joules, per stroke    |
| **Centre of mass path** | Magnified: roughly 20 mm vertical and 6 mm fore-aft inside a 1600 mm rider          |
| **Knee tracking**       | Frontal-plane knee path, every revolution overlaid — the only purely measured panel |
| **Capture quality**     | Crank fit, revolution count, cadence, dropout rate, sample rate                     |

An orbiting 3D viewer ties them together, with a playhead shared across every
panel so the picture and the number beside it are always the same instant.

## The idea the whole thing is built on

> **The picture must not claim more than the data supports.**

More than half of the figure on screen is inference. A viewer that drew
measurement, reconstruction and assumption identically would be making a claim
the capture cannot support — and the synthesised limb moves just as smoothly as
the real one, so nobody would ever know.

So the three are drawn differently, always, and the legend saying so is not
behind a toggle:

- **Measured** — solid, full weight, joint markers. The limb the camera saw.
- **Reconstructed** — dashed and dimmed. Mirrored half a stroke later.
- **Inferred** — neutral colour. Trunk and head, from proportions.

Colour carries a separate, independent thing — which side of the body — from a
colourblind-safe pair. Keeping _"which side"_ in hue and _"how much do I trust
it"_ in line style means neither question is answered by comparing two things
that differ in both.

The same principle runs through the numbers. Crank length reads
`172.5 mm (fitted 173.4)` because a circle fit has not discovered a 173.4 mm
crank. Wheel loads are labelled **rider load**, not weight distribution, because
the bicycle's own mass is not in the capture and inventing 8 kg at an invented
position would dress a guess as a measurement. The kinetic energy figure states
plainly that segmental motion relative to the centre of mass — the legs, the
fastest-moving thing on a bicycle — is not counted in it.

It also constrains how things are drawn. The energy panel plots total, potential
and kinetic on **one shared scale**, even though kinetic energy is around a
hundredth of potential and its trace comes out nearly flat. An earlier version
magnified it twenty-fold, with the factor disclosed in the legend — and produced
two curves of comparable amplitude moving in opposition, which is the picture of
a pendulum. A rider is not a pendulum: the two terms do not cancel, so the total
swings almost as hard as the potential alone, and that fluctuation is work the
legs did. The flat line is the finding, and magnifying it argued the opposite of
what the numbers say.

And the assumptions that _are_ contestable get sliders, so you can push on them
and watch the answer move: sacral angle, head pitch, sex, shoe mass, wheelbase.
Anthropometric breadths do not, because a capture is of one specific person and
"what if they had different shoulders" is not a question anyone can answer.

## Tech

|              |                                                                                               |
| ------------ | --------------------------------------------------------------------------------------------- |
| **Language** | TypeScript, strict, with `noUncheckedIndexedAccess`                                           |
| **UI**       | React 19, Tailwind CSS 4, Recharts                                                            |
| **Build**    | Vite 7                                                                                        |
| **Tests**    | Vitest + Testing Library — 548 across 21 files                                                |
| **CI/CD**    | GitHub Actions → GitHub Pages, with a PII gate                                                |
| **Runtime**  | Fully client-side. No backend, no network calls, no dependencies at runtime beyond the bundle |

Signals are held as **structure-of-arrays** `Float64Array`s (one array per axis
against a shared time vector) rather than arrays of point objects — every stage
of the model works one axis at a time, so that is the layout they all want. The
closest analogue is a NumPy array with named columns.

The viewer projects **orthographically, never perspective**. A perspective
projection makes size depend on distance from the camera, which is what makes a
rendered scene look photographic and exactly what you must not do when the
picture is a measurement.

## Testing

The model is checked against a Python reference implementation, which was in turn
reconciled line by line against the original MATLAB — with the discrepancies
documented in [`docs/M0-reconciliation.md`](docs/M0-reconciliation.md). Golden
fixtures pin the numeric output so a refactor cannot quietly move an answer.

Two things worth pulling out, because they are the parts I would want to talk
about in an interview.

**A five-year-old bug in the original.** The MATLAB concatenated two hip terms
along the wrong axis, so `mean` collapsed a 2-vector to a scalar and trunk length
came out about 20% short — propagating into every trunk segment. It produced
smooth, plausible, entirely wrong output for years. Reconciling against a fresh
implementation is what surfaced it.

**Internal consistency tests cannot find a coordinate-frame error.** The viewer
once showed a drive-side capture from the non-drive side — bike pointing
backwards, and the measured limb hidden behind the reconstruction invented from
it. All 477 tests passed, because every one of them checked the projection
_against itself_, and a wrong frame is perfectly self-consistent.

The fix was four lines. The test that now guards it is anchored on a fact the
program cannot derive:

```ts
// Seen from the drive side, a chainring turns clockwise.
// Shoelace area; screen y grows downward, so clockwise encloses positive area.
expect(area > 0).toBe(source.measuredSide === 'right');
```

A symmetric human figure looks entirely plausible mirrored, which is why the bug
survived. Chirality is the thing to assert on. **Find the facts your program
cannot derive, and test against those.**

**A test title is a claim, and nothing checks it.** The round after that one
turned up this, passing since the viewer was written:

```ts
it('gives the spindle the measured foot lateral position', () => {
  expect(Array.from(source.spindle.z)).toEqual(Array.from(analysis.model.left.ft.z));
});
```

The title says _measured_; the assertion says `left`. On a left-side capture they
are the same array, so it passed for a reason unrelated to what it claimed. On a
right-side capture the crank circle — the most legible object in the picture, and
what a reader uses to tell which leg is which — was drawn hanging off the
reconstructed limb.

## Running it locally

```bash
git clone https://github.com/ross-wilkinson/vantage-com.git
cd vantage-com
npm install
npm run dev
```

| Script              | Does                         |
| ------------------- | ---------------------------- |
| `npm run dev`       | Dev server with hot reload   |
| `npm test`          | Full suite                   |
| `npm run typecheck` | `tsc -b --noEmit`            |
| `npm run lint`      | ESLint                       |
| `npm run build`     | Production bundle to `dist/` |

## Where this came from

The model began as MATLAB, written in 2020–2021 during my postdoctoral research
in the **Locomotion Laboratory at the University of Colorado Boulder**, working
with **Dr Rodger Kram**. The work was carried out in collaboration with
**Specialized Bicycle Components** — whose Retul division makes the Vantage
system this reads — on estimating a cyclist's centre of mass and wheel weight
distribution from the reduced marker set that bike fitting actually uses in
practice, rather than the full laboratory array.

![The original MATLAB animation](./image_output.png)

_The original MATLAB output, 2021._

This repository is that model rebuilt as a web application: the physics
re-derived and independently validated, the assumptions surfaced as controls
rather than buried as constants, and the whole thing made usable by anyone with a
capture and a browser instead of a MATLAB licence. The reasoning behind every
engineering decision along the way is recorded in `HOWTO.md`.

## Limitations

- **Symmetry is assumed.** The far side of the body is the measured side, phase
  shifted. True for a symmetric pedaller; an approximation for everyone else, and
  least safe when cadence is not steady.
- **The head carries no marker.** Its pitch comes from a regression on trunk
  angle, fitted from video. That is 8% of body mass placed by a line of best fit
  through somebody else — hence the slider.
- **Hands are modelled as zero-length** at the wrist marker, since Vantage places
  no hand marker. At 0.6% of body mass the error is smaller than marker placement
  noise.
- **Wheel loads are rider-only and static** — the bicycle's mass is not in the
  capture, and these are the loads from where the mass sits, not from
  accelerating it.
- **Kinetic energy is centre-of-mass translation only.** König's theorem splits
  total kinetic energy into the motion of the centre of mass plus motion relative
  to it; only the first is computed here.

## References

- de Leva, P. (1996). Adjustments to Zatsiorsky–Seluyanov's segment inertia
  parameters. _Journal of Biomechanics_, 29(9), 1223–1230.
  [doi:10.1016/0021-9290(95)00178-6](https://doi.org/10.1016/0021-9290%2895%2900178-6)
- Zatsiorsky, V., Seluyanov, V., & Chugunova, L. (1990). Methods of determining
  mass-inertial characteristics of human body segments. In _Contemporary Problems
  of Biomechanics_.
- Tisserand, R., Robert, T., Dumas, R., & Chèze, L. (2016). A simplified marker
  set to define the centre of mass for stability analysis in dynamic situations.
  _Gait & Posture_, 48, 64–67.
  [doi:10.1016/j.gaitpost.2016.04.032](https://doi.org/10.1016/j.gaitpost.2016.04.032)
- Dumas, R., & Wojtusch, J. (2017). Estimation of the body segment inertial
  parameters for the rigid body biomechanical models used in motion analysis. In
  _Handbook of Human Motion_.
  [doi:10.1007/978-3-319-30808-1](https://doi.org/10.1007/978-3-319-30808-1)

## Author

**Ross Wilkinson, Ph.D.** — biomechanics researcher turned software engineer.

Rider captures in this repository are pseudonymised.

## Licence

[MIT](./LICENSE).
