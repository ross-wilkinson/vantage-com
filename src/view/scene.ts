import type { SegmentName } from '../model/anthropometry.ts';
import type { Analysis } from '../model/analyse.ts';
import { segmentEndpoints } from '../model/com.ts';
import type { Trajectory3 } from '../model/types.ts';
import {
  boundsOf,
  frameAt,
  project,
  viewBox,
  type Bounds3,
  type Camera,
  type Point2,
  type Projected,
  type Vec3,
  type ViewBox,
} from './projection.ts';

/**
 * Turning an analysis into things to draw.
 *
 * Split in two on purpose. `prepareScene` runs once when a capture is loaded
 * and does everything that depends only on the file: gathering trajectories,
 * deciding which limb was measured, framing the view. `projectScene` runs on
 * every animation frame and does only the part that changes — projecting a few
 * dozen points through the current camera.
 *
 * The reason is not really performance, though it helps. It is that a bug in
 * per-frame code shows up as a flicker you have to catch by eye, while a bug in
 * once-per-file code shows up immediately and stays. Pushing as much as possible
 * into the part that runs once makes the animation boring, and boring is the
 * goal: nothing on screen should change between frames except the rider.
 *
 * Both halves are plain functions with no React in them, so the geometry can be
 * tested by asserting on coordinates rather than by rendering and squinting.
 */

/**
 * What a drawn segment *is*, which decides how honest the drawing has to look.
 *
 * This is the most important thing this file encodes. A Vantage capture sees
 * one side of one rider, and everything else on screen is inference. A viewer
 * that drew inference and measurement identically would be making a claim the
 * data does not support, so the distinction is carried all the way to the
 * drawing code rather than being flattened out here.
 */
export type BoneKind = 'measured' | 'reconstructed' | 'inferred';

export type BodySide = 'left' | 'right' | 'centre';

export interface PreparedBone {
  readonly name: SegmentName;
  readonly kind: BoneKind;
  readonly side: BodySide;
  readonly proximal: Trajectory3;
  readonly distal: Trajectory3;
}

export interface Bone extends Omit<PreparedBone, 'proximal' | 'distal'> {
  readonly a: Projected;
  readonly b: Projected;
  /** Mean depth of the two ends, used only for draw order. */
  readonly depth: number;
}

export interface SceneSource {
  readonly bones: readonly PreparedBone[];
  readonly com: Trajectory3;
  /** Pedal spindle, lifted back into three dimensions using the foot marker. */
  readonly spindle: Trajectory3;
  /** Bottom bracket, on the bike centreline. */
  readonly bottomBracket: Vec3;
  readonly bounds: Bounds3;
  readonly frameCount: number;
  /** Half a crank revolution, in frames — the natural length for a trail. */
  readonly halfRevolution: number;
  readonly measuredSide: BodySide;
}

const sideOf = (name: SegmentName): BodySide =>
  name.startsWith('left') ? 'left' : name.startsWith('right') ? 'right' : 'centre';

export function prepareScene(analysis: Analysis): SceneSource {
  const { model, centreOfMass, bottomBracket: bb } = analysis;
  const measuredSide: BodySide = model.measuredSide === 'L' ? 'left' : 'right';

  const bones: PreparedBone[] = segmentEndpoints(model).map((segment) => {
    const side = sideOf(segment.name);
    return {
      name: segment.name,
      side,
      // The trunk and head carry no markers at all: their endpoints come from
      // de Leva's proportions and a fitted head angle, so they are inference
      // even though they sit on the measured side of the body.
      kind: side === 'centre' ? 'inferred' : side === measuredSide ? 'measured' : 'reconstructed',
      proximal: segment.proximal,
      distal: segment.distal,
    };
  });

  /*
   * The spindle is solved in two dimensions — the crank turns in a plane — so
   * it needs a lateral coordinate to be drawn in the same space as the rider.
   * The measured foot's own z is the honest choice: it is where that pedal
   * actually was.
   *
   * Which foot that is depends on the capture. Taking `left` unconditionally
   * was invisible on a left-side capture and wrong on a right-side one, where it
   * hung the crank circle off the reconstructed leg. In the sagittal view `z` is
   * depth and nothing showed; in the frontal and top views the pedal path sat on
   * the far side of the bike, over the limb that was invented rather than the
   * one that was filmed — which is precisely the claim this viewer exists to
   * avoid making.
   */
  const foot = measuredSide === 'left' ? model.left.ft : model.right.ft;
  const spindle: Trajectory3 = { x: bb.spindle.x, y: bb.spindle.y, z: foot.z };

  /*
   * The bottom bracket sits on the bike's centreline, which the model never
   * measures directly. Mid-hip is the closest thing to it that the capture does
   * know, and it is within a few millimetres — close enough to place a
   * reference mark, and only ever used for one.
   */
  const midHipZ = average(model.midHip.z);
  const bottomBracket: Vec3 = { x: bb.x, y: bb.y, z: midHipZ };

  const tracked: Trajectory3[] = [
    ...bones.map((b) => b.proximal),
    ...bones.map((b) => b.distal),
    centreOfMass.com,
    spindle,
  ];

  return {
    bones,
    com: centreOfMass.com,
    spindle,
    bottomBracket,
    bounds: expand(boundsOf(tracked), bottomBracket),
    frameCount: model.time.length,
    halfRevolution: model.delay,
    measuredSide,
  };
}

function average(values: Float64Array): number {
  let total = 0;
  for (let i = 0; i < values.length; i += 1) total += values[i]!;
  return values.length === 0 ? 0 : total / values.length;
}

/** Grow a box to contain one more point. */
function expand(bounds: Bounds3, point: Vec3): Bounds3 {
  return {
    min: {
      x: Math.min(bounds.min.x, point.x),
      y: Math.min(bounds.min.y, point.y),
      z: Math.min(bounds.min.z, point.z),
    },
    max: {
      x: Math.max(bounds.max.x, point.x),
      y: Math.max(bounds.max.y, point.y),
      z: Math.max(bounds.max.z, point.z),
    },
  };
}

export interface Scene {
  /** Furthest first, so drawing in order puts nearer parts on top. */
  readonly bones: readonly Bone[];
  readonly com: Projected;
  /** Recent centre-of-mass positions, oldest first. */
  readonly comTrail: readonly Point2[];
  /** The whole capture's centre-of-mass path. */
  readonly comPath: readonly Point2[];
  readonly spindlePath: readonly Point2[];
  readonly spindle: Point2;
  readonly bottomBracket: Point2;
  readonly viewBox: ViewBox;
}

/**
 * How far back the centre-of-mass trail reaches, in half-revolutions — the unit
 * the model already counts in, since the contralateral phase shift is half a
 * crank turn.
 *
 * One and a half of those is three quarters of a revolution. A full revolution
 * would close the loop into a static ring, which looks tidy and says nothing:
 * the interesting question is *where in the stroke* the mass is moving. Leaving
 * the loop visibly open makes the leading end read as now and the trailing end
 * as a moment ago.
 */
const TRAIL_HALF_REVOLUTIONS = 1.5;

export function projectScene(source: SceneSource, frame: number, camera: Camera): Scene {
  const at = Math.max(0, Math.min(source.frameCount - 1, frame));

  const bones: Bone[] = source.bones.map((bone) => {
    const a = project(frameAt(bone.proximal, at), camera);
    const b = project(frameAt(bone.distal, at), camera);
    return {
      name: bone.name,
      kind: bone.kind,
      side: bone.side,
      a,
      b,
      depth: (a.depth + b.depth) / 2,
    };
  });

  /*
   * Painter's algorithm: sort by depth and draw far to near. With no z-buffer
   * this is what makes the picture readable off the sagittal plane — without it
   * the reconstructed leg draws over the measured one about half the time,
   * depending only on the order the segments happen to be listed in.
   *
   * Sorting whole segments rather than pixels is an approximation, and it can
   * be wrong where two segments genuinely interpenetrate. On a human skeleton
   * they do not.
   */
  bones.sort((p, q) => p.depth - q.depth);

  const trailLength = Math.max(2, Math.round(source.halfRevolution * TRAIL_HALF_REVOLUTIONS));
  const comTrail: Point2[] = [];
  for (let i = Math.max(0, at - trailLength); i <= at; i += 1) {
    comTrail.push(project(frameAt(source.com, i), camera));
  }

  return {
    bones,
    com: project(frameAt(source.com, at), camera),
    comTrail,
    comPath: projectAll(source.com, camera),
    spindlePath: projectAll(source.spindle, camera),
    spindle: project(frameAt(source.spindle, at), camera),
    bottomBracket: project(source.bottomBracket, camera),
    viewBox: viewBox(source.bounds, camera),
  };
}

function projectAll(track: Trajectory3, camera: Camera): Point2[] {
  const points: Point2[] = [];
  for (let i = 0; i < track.x.length; i += 1) points.push(project(frameAt(track, i), camera));
  return points;
}

/** An SVG path through a run of points. */
export function polyline(points: readonly Point2[]): string {
  if (points.length === 0) return '';
  const [first, ...rest] = points;
  return `M ${first!.x} ${first!.y}` + rest.map((p) => ` L ${p.x} ${p.y}`).join('');
}
