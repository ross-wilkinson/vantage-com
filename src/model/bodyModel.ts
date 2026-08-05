import type { Pose } from '../parsers/poseParser.ts';
import { BSIP, DEFAULTS, isSex, type Sex } from './anthropometry.ts';
import { crankCycle } from './findPeaks.ts';
import { MARKERS, type MarkerName } from './markers.ts';
import type { Resampled } from './resample.ts';
import type { Trajectory3 } from './types.ts';

/**
 * Turning eight measured markers into a whole body.
 *
 * A Vantage capture sees one side of the rider from one camera: eight markers,
 * all on the same limb and flank. A centre of mass needs the whole body. Three
 * reconstructions bridge the gap, and each is an assumption worth stating
 * plainly, because they are where the error budget lives:
 *
 *  1. **The other side of the body** is the measured side, replayed half a
 *     crank revolution later and mirrored across the rider's midline. True for
 *     the legs of a symmetric pedaller; an approximation for everyone else.
 *  2. **The trunk** is subdivided into lower, middle and upper thirds using de
 *     Leva's proportions, hung off the measured hip at the sacral angle. There
 *     are no trunk markers, so its shape is inferred from the hip and shoulder
 *     positions alone.
 *  3. **The head** is placed by a linear fit of head pitch against trunk angle,
 *     from the original study's video. A rider looking down at their stem
 *     rather than up the road is outside that fit.
 *
 * None of this is hidden from the user: the reconstructed side is drawn
 * differently from the measured side in the viewer, precisely so nobody reads
 * synthesised geometry as data.
 */

export type Side = 'L' | 'R';

export interface BodyParams {
  readonly sex: Sex;
  /** Rider mass, kg. */
  readonly mass: number;
  /**
   * Angle of the sacrum to horizontal, degrees.
   *
   * The one parameter a fitter would normally measure on the rider rather than
   * look up. It sets the direction the lower trunk leaves the hip, and so how
   * far forward the whole trunk stack — over 40% of body mass — is placed.
   */
  readonly sacralAngle: number;
  /**
   * Correction to the fitted head pitch, degrees. Positive tucks the head
   * forward and down; negative lifts the gaze.
   *
   * The head is the one segment with no marker anywhere near it: its pitch is a
   * regression on trunk angle, fitted off video of other riders. Eight percent
   * of body mass, placed by a line of best fit through somebody else. This
   * offset exists so that assumption can be pushed on and its cost read off,
   * which is the only honest way to present a number that was never measured.
   */
  readonly headTilt: number;
  /** Biacromial (shoulder) breadth, mm. */
  readonly shWidth: number;
  /** Bi-iliac (hip) breadth, mm. */
  readonly hpWidth: number;
  /** Mass of one shoe including cleat and pedal hardware, kg. */
  readonly shoeMass: number;
}

export const DEFAULT_SACRAL_ANGLE = 54.0;
export const DEFAULT_SHOE_MASS = 1.0;

/** Fill in whatever the caller did not supply, from the tables for that sex. */
export function resolveParams(partial: Partial<BodyParams> = {}): BodyParams {
  const sex = partial.sex ?? 'male';
  if (!isSex(sex)) throw new RangeError(`Sex must be 'male' or 'female', got ${String(sex)}.`);
  const defaults = DEFAULTS[sex];
  return {
    sex,
    mass: partial.mass ?? defaults.mass,
    sacralAngle: partial.sacralAngle ?? DEFAULT_SACRAL_ANGLE,
    headTilt: partial.headTilt ?? 0,
    shWidth: partial.shWidth ?? defaults.shWidth,
    hpWidth: partial.hpWidth ?? defaults.hpWidth,
    shoeMass: partial.shoeMass ?? DEFAULT_SHOE_MASS,
  };
}

export interface BodyModel {
  /** Shared time grid, trimmed by the contralateral phase shift. */
  readonly time: Float64Array;
  /** The side the camera actually saw. The other side is reconstructed. */
  readonly measuredSide: Side;
  readonly left: Readonly<Record<MarkerName, Trajectory3>>;
  readonly right: Readonly<Record<MarkerName, Trajectory3>>;
  /** Centre of the head segment's distal end — the vertex. */
  readonly head: Trajectory3;
  /** Boundary between the upper and middle trunk. */
  readonly midTrunk: Trajectory3;
  /** Boundary between the middle and lower trunk. */
  readonly lowerTrunk: Trajectory3;
  readonly midShoulder: Trajectory3;
  readonly midHip: Trajectory3;
  /** Half a crank revolution, in samples. */
  readonly delay: number;
  readonly peaks: readonly number[];
  readonly cadence: number;
  /** Mid-shoulder to mid-hip distance per frame, mm. */
  readonly trunkLength: Float64Array;
  /** Mid-shoulder to lower-trunk direction per frame, radians. */
  readonly trunkAngle: Float64Array;
}

function emptyTrajectory(n: number): Trajectory3 {
  return { x: new Float64Array(n), y: new Float64Array(n), z: new Float64Array(n) };
}

/**
 * Copy `n` samples of a marker starting at `from`.
 *
 * `slice` copies rather than viewing, and that is deliberate. The measured and
 * reconstructed windows overlap — they are two offset reads of the same source
 * — so sharing storage would let the mirroring step below write its results
 * back into the very samples it is about to read. The Python reference carries
 * an explicit `.copy()` for exactly this reason.
 */
function window(track: Trajectory3, from: number, n: number): Trajectory3 {
  return {
    x: track.x.slice(from, from + n),
    y: track.y.slice(from, from + n),
    z: track.z.slice(from, from + n),
  };
}

export function buildBodyModel(
  pose: Pose,
  resampled: Resampled,
  params: BodyParams = resolveParams(),
): BodyModel {
  const measuredSide: Side = pose.viewedSide;
  const viewedRight = measuredSide === 'R';
  const bsip = BSIP[params.sex];
  const { shWidth, hpWidth } = params;

  /*
   * `<forward>` is ±1 on x, saying which way the rider faces in file
   * coordinates. Everything downstream — the bottom bracket fit, the sign of
   * `com2bb` — assumes a left-side view, so a right-side capture is reflected
   * at the end of this function. Left view (X,Y,Z) == right view (-X,Y,-Z).
   */
  const forward = pose.forward[0];

  const { delay, peaks, cadence } = crankCycle(resampled.markers.ft.x, resampled.rate);

  const n = resampled.time.length - delay;
  if (n < 2) {
    throw new RangeError(
      'The capture is shorter than one pedal stroke, so the other side of the ' +
        'body cannot be reconstructed.',
    );
  }
  const time = resampled.time.slice(0, n);

  /*
   * The phase shift. Both sides are the same measured signal read through
   * windows `delay` samples apart, which puts them half a crank revolution out
   * of phase — the measured leg at the top of its stroke while the other is at
   * the bottom, as it must be.
   */
  const measured = {} as Record<MarkerName, Trajectory3>;
  const mirrored = {} as Record<MarkerName, Trajectory3>;
  for (const marker of MARKERS) {
    measured[marker] = window(resampled.markers[marker], delay, n);
    mirrored[marker] = window(resampled.markers[marker], 0, n);
  }
  const left = viewedRight ? mirrored : measured;
  const right = viewedRight ? measured : mirrored;

  // ---- virtual trunk and head markers ------------------------------------ //

  const trunkLength = new Float64Array(n);
  const trunkAngle = new Float64Array(n);
  const head = emptyTrajectory(n);
  const midTrunk = emptyTrajectory(n);
  const lowerTrunk = emptyTrajectory(n);

  const headTilt = (params.headTilt * Math.PI) / 180;
  const sacral = (params.sacralAngle * Math.PI) / 180;
  const sacralCos = Math.cos(sacral);
  const sacralSin = Math.sin(sacral);

  for (let i = 0; i < n; i += 1) {
    const shX = (left.sh.x[i]! + right.sh.x[i]!) / 2;
    const shY = (left.sh.y[i]! + right.sh.y[i]!) / 2;
    const hpX = (left.hp.x[i]! + right.hp.x[i]!) / 2;
    const hpY = (left.hp.y[i]! + right.hp.y[i]!) / 2;

    /*
     * Mid-shoulder to mid-hip. The MATLAB original concatenated the two hip
     * terms along the wrong axis, so its `mean` collapsed a 2-vector to a
     * scalar and trunk length came out about 20% short — which propagated into
     * every trunk segment. See docs/M0-reconciliation.md section 4.
     */
    trunkLength[i] = Math.hypot(shX - hpX, shY - hpY);

    // The lower trunk leaves the measured hip along the sacral angle. `y` is
    // negated because `<upward>` is (0,-1,0): up is -y in file coordinates.
    const lowerLength = trunkLength[i]! * bsip.lowerTrunkFrac;
    const ltX = sacralCos * lowerLength;
    const ltY = sacralSin * lowerLength;
    lowerTrunk.x[i] = viewedRight ? measured.hp.x[i]! - ltX : measured.hp.x[i]! + ltX;
    lowerTrunk.y[i] = measured.hp.y[i]! - ltY;

    /*
     * Direction matters. This is the vector from the mid-shoulder *to* the
     * lower trunk, matching MATLAB's `angle2Points(mid_sh, lt)`. Reversing it
     * rotates the angle by pi and throws the mid-trunk and head out the back of
     * the rider. Two-quadrant `arctan` is insensitive to that reversal, which
     * is exactly why the notebook's version of this went unnoticed — hence
     * `atan2`, which is not.
     */
    const residualX = lowerTrunk.x[i]! - shX;
    const residualY = lowerTrunk.y[i]! - shY;
    const angle = Math.atan2(residualY, residualX);
    trunkAngle[i] = angle;

    const middleLength = Math.hypot(residualX, residualY) * bsip.middleTrunkFrac;
    midTrunk.x[i] = lowerTrunk.x[i]! - Math.cos(angle) * middleLength;
    midTrunk.y[i] = lowerTrunk.y[i]! - Math.sin(angle) * middleLength;

    /*
     * Head pitch rises from roughly 55 to 80 degrees as the trunk comes up from
     * aero to upright — a linear fit against trunk angle from the study's
     * video. The two sides carry different coefficients because each was fitted
     * in its own view's coordinates, before the reflection below.
     *
     * `headTilt` is added to the fitted value rather than replacing it, so the
     * head still pitches up as the rider comes off the drops — the part of the
     * fit that is real — while the offset moves the whole relationship. A
     * slider that set an absolute angle would throw that away and hold the head
     * rigid against a trunk that is moving.
     *
     * It is multiplied by `forward` because this is still file coordinates, and
     * these two fits were made in views that face opposite ways. Adding a fixed
     * number of degrees would tuck one rider's head and lift the other's, off
     * the same slider — a sign error that produces a perfectly smooth head
     * moving confidently the wrong way. The convention the offset buys is that
     * positive always pitches the head forward and down, into a tuck.
     */
    const headAngle =
      (viewedRight ? 0.5 * angle + 0.95993 : 0.27778 * angle + 1.309) + forward * headTilt;
    head.x[i] = measured.sh.x[i]! - Math.cos(headAngle) * bsip.headLength;
    head.y[i] = measured.sh.y[i]! - Math.sin(headAngle) * bsip.headLength;
  }

  // ---- the reconstructed side, across the body --------------------------- //

  /*
   * The far side is placed by reflection — across the shoulders at biacromial
   * breadth for the arms, across the hips at bi-iliac breadth for the legs —
   * and the trunk midline sits half a shoulder width across.
   *
   * What is reflected is each limb marker's *offset* from its own proximal
   * landmark, and that offset is read at the reconstructed side's own crank
   * phase. The distinction is the whole substance of this block:
   *
   *   - The pelvis and thorax are each one rigid body. There is only one of
   *     each, so the far hip and shoulder sit across from the near ones at the
   *     current instant. `shZ` and `hpZ` come from `measured`.
   *   - A limb's lateral excursion is phase-dependent. A knee that tracks
   *     toward the midline on the downstroke must have its reconstructed
   *     partner do the same on *its* downstroke. Those offsets come from
   *     `mirrored`, which is the same signal half a revolution earlier —
   *     the same window its x and y already come from.
   *
   * The 2021 MATLAB, and this port until the model was corrected, took the
   * offsets from `measured` — the opposite phase — which put the reconstructed
   * leg's side-to-side motion close to anti-phase: up to 32 mm of error against
   * a true excursion of about 30 mm. It never showed up in the headline number
   * because `com2bb` is fore-aft only.
   *
   * `mirrored` is both source and destination here, so each frame's own-phase
   * landmarks are taken into locals before anything is written back. Reading a
   * marker's own `z` in place is safe only because every read at index `i`
   * precedes the write at index `i`.
   */
  for (let i = 0; i < n; i += 1) {
    const shZ = measured.sh.z[i]!;
    const hpZ = measured.hp.z[i]!;
    const lagShZ = mirrored.sh.z[i]!;
    const lagHpZ = mirrored.hp.z[i]!;

    const midline = shZ - shWidth / 2;
    head.z[i] = midline;
    midTrunk.z[i] = midline;
    lowerTrunk.z[i] = midline;

    mirrored.sh.z[i] = shZ - shWidth;
    mirrored.el.z[i] = shZ - shWidth - (mirrored.el.z[i]! - lagShZ);
    mirrored.wr.z[i] = shZ - shWidth - (mirrored.wr.z[i]! - lagShZ);

    mirrored.hp.z[i] = hpZ - hpWidth;
    mirrored.kn.z[i] = hpZ - hpWidth - (mirrored.kn.z[i]! - lagHpZ);
    mirrored.an.z[i] = hpZ - hpWidth - (mirrored.an.z[i]! - lagHpZ);
    mirrored.he.z[i] = hpZ - hpWidth - (mirrored.he.z[i]! - lagHpZ);
    mirrored.ft.z[i] = hpZ - hpWidth - (mirrored.ft.z[i]! - lagHpZ);
  }

  // ---- into left-side coordinates ---------------------------------------- //

  // Every trajectory exactly once. `left`/`right` alias `measured`/`mirrored`,
  // so iterating those instead would flip each marker twice and undo itself.
  const everything = [
    ...MARKERS.map((m) => measured[m]),
    ...MARKERS.map((m) => mirrored[m]),
    head,
    midTrunk,
    lowerTrunk,
  ];
  for (const track of everything) {
    for (let i = 0; i < n; i += 1) {
      track.x[i] = track.x[i]! * forward;
      track.z[i] = track.z[i]! * forward;
    }
  }

  // Formed last, so they pick up both the reconstructed z and the reflection.
  const midShoulder = emptyTrajectory(n);
  const midHip = emptyTrajectory(n);
  for (let i = 0; i < n; i += 1) {
    midShoulder.x[i] = (left.sh.x[i]! + right.sh.x[i]!) / 2;
    midShoulder.y[i] = (left.sh.y[i]! + right.sh.y[i]!) / 2;
    midShoulder.z[i] = (left.sh.z[i]! + right.sh.z[i]!) / 2;
    midHip.x[i] = (left.hp.x[i]! + right.hp.x[i]!) / 2;
    midHip.y[i] = (left.hp.y[i]! + right.hp.y[i]!) / 2;
    midHip.z[i] = (left.hp.z[i]! + right.hp.z[i]!) / 2;
  }

  return {
    time,
    measuredSide,
    left,
    right,
    head,
    midTrunk,
    lowerTrunk,
    midShoulder,
    midHip,
    delay,
    peaks,
    cadence,
    trunkLength,
    trunkAngle,
  };
}
