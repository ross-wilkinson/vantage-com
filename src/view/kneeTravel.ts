import type { Analysis } from '../model/analyse.ts';
import { crankCycle } from '../model/findPeaks.ts';
import { detentsFor, project, type Point2 } from './projection.ts';

/**
 * Knee tracking in the frontal plane.
 *
 * This panel exists because it is the one thing in the viewer that is *purely*
 * measured. Everything else on screen leans on the reconstruction somewhere:
 * the centre of mass sums sixteen segments of which ten are synthesised, and
 * the fore-aft number depends on the trunk model. Medio-lateral knee travel
 * depends on two markers the camera actually saw, on the side it actually saw
 * them, and on nothing else.
 *
 * So it is drawn from the measured limb only, and the reconstructed knee is not
 * offered here at all — not dimmed, not dashed, absent. A mirrored knee has
 * exactly the excursion of the measured one by construction, so plotting it
 * would draw a second curve that looks like corroboration and is nothing of the
 * kind.
 *
 * What a fitter reads from it: how far the knee travels side to side through
 * the stroke, and whether it does the same thing every revolution. Both are
 * cleat, saddle-height and stability questions.
 */

export interface KneeCycle {
  /** One pedal revolution, as (lateral, height) in millimetres. */
  readonly points: readonly Point2[];
  readonly index: number;
  /** Frame range this revolution covers, so the playhead can be located in it. */
  readonly from: number;
  readonly to: number;
}

export interface KneeTravel {
  /**
   * Knee offset from the body midline, mm, one per frame.
   *
   * **In the frontal view's screen coordinates**: positive is to the right of
   * the frame, which is the rider's *left*, because standing in front of
   * someone mirrors them. So this is positive throughout a non-drive-side
   * capture and negative throughout a drive-side one.
   *
   * It was previously normalised to "away from the midline, whichever side was
   * captured", which sounds tidier and put the panel's horizontal axis in the
   * opposite direction to the rider view's frontal plane on half of all
   * captures. Two pictures of one plane, side by side on the same screen,
   * disagreeing about which way the knee moves. Nothing read the sign, so the
   * convention bought nothing and cost that.
   */
  readonly lateral: Float64Array;
  /** Knee height above the hip, mm. Negative through most of the stroke. */
  readonly height: Float64Array;
  /** Medio-lateral travel over the whole capture, mm. */
  readonly excursion: number;
  /** The same for the ankle, as the context the knee travel is judged against. */
  readonly ankleExcursion: number;
  /** One entry per complete pedal revolution. */
  readonly cycles: readonly KneeCycle[];
  /** Largest difference between any two revolutions at the same crank phase, mm. */
  readonly repeatability: number;
  readonly side: 'left' | 'right';
}

/** Index of the frontal plane in a detent set — see `detentsFor`. */
const FRONTAL = 1;

/** One frame of a trajectory, as a point the projection can take. */
const frameOf = (track: { x: Float64Array; y: Float64Array; z: Float64Array }, i: number) => ({
  x: track.x[i]!,
  y: track.y[i]!,
  z: track.z[i]!,
});

export function kneeTravel(analysis: Analysis): KneeTravel {
  const { model, resampled } = analysis;
  const side = model.measuredSide === 'L' ? 'left' : 'right';
  const measured = model[side === 'left' ? 'left' : 'right'];

  /*
   * Run through the frontal detent's own camera rather than reading model axes
   * by hand.
   *
   * This panel and the rider view's frontal plane are two pictures of the same
   * thing, side by side on one screen, and a reader compares them without
   * being told to. So they have to agree about which way the knee moves — and
   * the way to guarantee that is not to be careful with a sign, it is to use
   * the same camera and have no sign to be careful with. Getting it wrong is
   * then not a mistake anyone can make quietly; it needs someone to pick a
   * different camera on purpose.
   *
   * A fixed camera, not the one the user is orbiting: the panel is a frontal
   * plane reading whatever the main view is doing, which is the point of having
   * it beside a sagittal rider. `ComPanel` follows the live camera instead,
   * because a magnified inset pointing somewhere other than the thing it
   * magnifies would be worse than no inset.
   */
  const camera = detentsFor(side)[FRONTAL]!.camera;
  const n = model.time.length;

  const lateral = new Float64Array(n);
  const height = new Float64Array(n);
  const ankleLateral = new Float64Array(n);
  for (let i = 0; i < n; i += 1) {
    const hip = project(frameOf(model.midHip, i), camera);
    const knee = project(frameOf(measured.kn, i), camera);
    const ankle = project(frameOf(measured.an, i), camera);
    lateral[i] = knee.x - hip.x;
    ankleLateral[i] = ankle.x - hip.x;
    // Screen y grows downward; negate so height above the hip reads upward.
    height[i] = -(knee.y - hip.y);
  }

  /*
   * Cycle boundaries are found from the measured foot's fore-aft motion *within
   * this window*, rather than reusing the peaks the body model already found.
   * Those were located in the full resampled series before the contralateral
   * window was cut, so using them here would need an index shift — and an index
   * shift that is wrong by one produces a plot that looks entirely reasonable.
   * Re-detecting costs a millisecond and removes the chance to get it wrong.
   */
  const cycles: KneeCycle[] = [];
  let peaks: readonly number[] = [];
  try {
    peaks = crankCycle(measured.ft.x, resampled.rate).peaks;
  } catch {
    // A capture too short to contain a full revolution still has a knee path
    // worth drawing; it just has no cycles to overlay.
    peaks = [];
  }

  for (let c = 0; c + 1 < peaks.length; c += 1) {
    const from = peaks[c]!;
    const to = peaks[c + 1]!;
    if (from < 0 || to > n) continue;
    const points: Point2[] = [];
    for (let i = from; i < to; i += 1) points.push({ x: lateral[i]!, y: height[i]! });
    if (points.length > 2) cycles.push({ points, index: cycles.length, from, to });
  }

  return {
    lateral,
    height,
    excursion: range(lateral),
    ankleExcursion: range(ankleLateral),
    cycles,
    repeatability: repeatabilityOf(cycles),
    side,
  };
}

function range(values: Float64Array): number {
  if (values.length === 0) return 0;
  let min = Infinity;
  let max = -Infinity;
  for (let i = 0; i < values.length; i += 1) {
    if (values[i]! < min) min = values[i]!;
    if (values[i]! > max) max = values[i]!;
  }
  return max - min;
}

/**
 * How much the revolutions differ from each other.
 *
 * Cycles are not all the same length — cadence drifts — so they are compared at
 * the same *fraction* of a revolution rather than the same frame. The number is
 * the largest lateral disagreement found at any phase, which is the honest one
 * to quote: a rider whose knee is repeatable for nine tenths of the stroke and
 * wanders at the top does not have a repeatable stroke.
 */
function repeatabilityOf(cycles: readonly KneeCycle[]): number {
  if (cycles.length < 2) return 0;
  const samples = 64;
  let worst = 0;
  for (let s = 0; s < samples; s += 1) {
    const phase = s / samples;
    let min = Infinity;
    let max = -Infinity;
    for (const cycle of cycles) {
      const at =
        cycle.points[Math.min(cycle.points.length - 1, Math.floor(phase * cycle.points.length))]!;
      if (at.x < min) min = at.x;
      if (at.x > max) max = at.x;
    }
    if (max - min > worst) worst = max - min;
  }
  return worst;
}
