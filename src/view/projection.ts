import type { Trajectory3 } from '../model/types.ts';

/**
 * Turning the three-dimensional model into something drawable.
 *
 * Two decisions shape everything in this file.
 *
 * **The projection is orthographic, not perspective.** A perspective projection
 * makes an object's size depend on its distance from the camera, which is what
 * makes a rendered scene look photographic — and exactly what you must not do
 * when the picture is a measurement. In this view a knee 30 mm nearer the camera
 * must not draw 3% larger than the same knee 30 mm further away, because a
 * fitter reads distances off the screen. Orthographic keeps parallel lines
 * parallel and equal lengths equal at any depth. The picture looks flatter, and
 * that flatness is the guarantee.
 *
 * **The camera orbits; the rider does not.** The model's coordinates are fixed
 * to the bike, so rotating the camera around a stationary rider means the
 * anatomical planes stay put and the detents below stay meaningful. Spinning
 * the body instead would put the sagittal plane somewhere different on every
 * capture.
 *
 * Model coordinates, throughout: `x` is fore-aft, `z` is lateral, and `y` is
 * vertical with **up being negative** — a Vantage file convention (`<upward>` is
 * `(0,-1,0)`) that the model carries through unchanged rather than flipping in
 * one place and forgetting it in another. It is dealt with exactly once, here,
 * at the point where the numbers stop being physics and become pixels.
 */

export interface Vec3 {
  readonly x: number;
  readonly y: number;
  readonly z: number;
}

export interface Point2 {
  readonly x: number;
  readonly y: number;
}

/** A projected point, with the depth that decides what draws on top of what. */
export interface Projected extends Point2 {
  /** Larger is nearer the camera. */
  readonly depth: number;
}

/**
 * Where the camera is, as two angles in radians.
 *
 * `azimuth` orbits around the rider's vertical axis: 0 looks at the drive side,
 * a quarter turn looks at the front of the bike. `elevation` lifts the camera
 * over the top: 0 is level with the rider, a quarter turn is directly overhead.
 */
export interface Camera {
  readonly azimuth: number;
  readonly elevation: number;
}

/**
 * The three views a bike fitter already thinks in.
 *
 * These are not arbitrary camera positions — they are the anatomical planes,
 * and each answers a different question. Sagittal is where saddle setback, knee
 * extension and reach are read. Frontal is where knee tracking and hip stability
 * are read. Transverse shows fore-aft travel against lateral sway, which is the
 * one people find least familiar and most revealing.
 *
 * The free orbit between them exists so the rider can be recognised as a rider —
 * it is depth cue and orientation aid, not a measuring position. Hence detents:
 * the useful angles should be easy to land on exactly, and the rest should feel
 * like passing through.
 */
export interface Detent {
  readonly id: 'sagittal' | 'frontal' | 'transverse';
  readonly label: string;
  /** What this view is for, shown alongside it. */
  readonly reads: string;
  readonly camera: Camera;
  /** Axis labels for the horizontal and vertical screen directions. */
  readonly axes: readonly [horizontal: string, vertical: string];
}

const QUARTER_TURN = Math.PI / 2;
const HALF_TURN = Math.PI;

/** Which side of the rider the camera filmed from. */
export type ViewSide = 'left' | 'right';

/**
 * The three planes, placed for the side this capture was actually filmed from.
 *
 * This is the part that has to depend on the capture, and the reason is a
 * decision taken much earlier. The body model reflects a right-side capture
 * into left-side coordinates so that one sign convention serves the whole
 * pipeline — `com2bb` positive means forward whichever way the file happened to
 * face. That reflection is a half turn about the vertical, so it is a genuine
 * rotation and no anatomy is harmed by it: after it, model `+z` is the rider's
 * left for every capture, and the drawing code can be written once.
 *
 * What it does mean is that azimuth 0 is *always* the rider's left side. Left
 * unattended, a drive-side capture is shown from the non-drive side: the bike
 * points the wrong way, and the measured limb — the only one that is data —
 * ends up hidden behind the reconstructed one that was invented from it.
 *
 * So the camera is turned instead of the rider. A right-side capture starts
 * half a turn round, which puts the viewer where the Vantage camera stood: the
 * bike points screen-right, and the limb that was measured is the near one.
 *
 * The frontal detent follows it, and the rule that places it is worth stating
 * because it is not the obvious one: **the measured limb is always on the
 * viewer's right.** The frontal plane can be looked at from either side of the
 * rider, and both are honest views of it — a bike fitter films knee tracking
 * from in front or from behind depending on where the trainer is. What is not
 * negotiable is that the limb the camera actually recorded should not swap
 * sides of the screen between one view and the next, because then a fitter has
 * to work out afresh in every view which leg is data and which is inference.
 * Anchoring to the measured side costs nothing and makes the three views agree.
 *
 * For a left-side capture that anchor puts the camera in front; for a
 * right-side capture it puts the camera behind. The caption says which, since a
 * view that does not say where it is standing is the thing that started all
 * this. The transverse detent follows the sagittal one so that looking down
 * does not silently reverse the direction of travel.
 */
export function detentsFor(side: ViewSide): readonly Detent[] {
  const sagittal = side === 'right' ? HALF_TURN : 0;
  const frontal = side === 'right' ? -QUARTER_TURN : QUARTER_TURN;
  const standing = side === 'right' ? 'behind' : 'in front of';
  return [
    {
      id: 'sagittal',
      label: 'Sagittal',
      reads: `Setback, reach, knee extension — from the rider's ${side}, where the capture was filmed`,
      camera: { azimuth: sagittal, elevation: 0 },
      axes: ['Fore-aft', 'Vertical'],
    },
    {
      id: 'frontal',
      label: 'Frontal',
      reads: `Knee tracking, hip stability — from ${standing} the rider; the measured ${side} side is on the right`,
      camera: { azimuth: frontal, elevation: 0 },
      axes: ['Lateral', 'Vertical'],
    },
    {
      id: 'transverse',
      label: 'Top',
      reads: `Fore-aft travel against lateral sway — looking down from above; the measured ${side} side is at the bottom`,
      camera: { azimuth: sagittal, elevation: QUARTER_TURN },
      axes: ['Fore-aft', 'Lateral'],
    },
  ];
}

/** The camera basis: three orthonormal axes, in model coordinates. */
interface Basis {
  /** Model direction that maps to screen-right. */
  readonly right: Vec3;
  /** Model direction that maps to screen-up. */
  readonly up: Vec3;
  /** Model direction that maps to "toward the camera". */
  readonly toward: Vec3;
}

/**
 * Build the camera's axes from its two angles.
 *
 * Two rotations, in order: orbit around the vertical, then lift over the top.
 * Model "up" is `(0,-1,0)` — see the note at the top of this file — and this is
 * the only place that constant appears.
 *
 * The signs are fixed by two requirements, not by taste:
 *
 *  - **The basis is right-handed**, `right × up = toward`. Get this wrong and
 *    the whole picture is mirrored: a rider's left knee draws where their right
 *    knee should be. It is invisible on a roughly symmetric subject, which is
 *    exactly why it has to be asserted rather than eyeballed.
 *  - **Each detent shows the view a fitter would have filmed.** At azimuth 0
 *    the camera sits on the rider's left, so the bike points screen-left, which
 *    is what a capture from that side looks like. At a quarter turn the camera
 *    is in front of the bike looking back, so the rider's left appears on the
 *    viewer's right, as it does standing in front of someone.
 */
export function basis(camera: Camera): Basis {
  const ca = Math.cos(camera.azimuth);
  const sa = Math.sin(camera.azimuth);
  const ce = Math.cos(camera.elevation);
  const se = Math.sin(camera.elevation);

  return {
    // Screen-right has no vertical component however far the camera is lifted,
    // which is what keeps the horizon level instead of letting the view roll.
    right: { x: -ca, y: 0, z: sa },
    up: { x: -sa * se, y: -ce, z: -ca * se },
    toward: { x: sa * ce, y: -se, z: ca * ce },
  };
}

const dot = (a: Vec3, b: Vec3): number => a.x * b.x + a.y * b.y + a.z * b.z;

/**
 * Project a model point to screen coordinates.
 *
 * The returned `y` grows **downward**, because that is what SVG and canvas both
 * want. Doing the flip here rather than in the drawing code means no component
 * has to remember it.
 */
export function project(point: Vec3, camera: Camera): Projected {
  const { right, up, toward } = basis(camera);
  return {
    x: dot(point, right),
    y: -dot(point, up),
    depth: dot(point, toward),
  };
}

/** Read one frame out of a trajectory as a point. */
export function frameAt(track: Trajectory3, frame: number): Vec3 {
  return { x: track.x[frame]!, y: track.y[frame]!, z: track.z[frame]! };
}

/** An axis-aligned box in model space. */
export interface Bounds3 {
  readonly min: Vec3;
  readonly max: Vec3;
}

/**
 * The box containing every one of these trajectories, over every frame.
 *
 * Computed once for a capture and reused for every frame, which is the point:
 * a view scaled to whatever happens to be on screen right now would breathe in
 * and out as the rider pedals, and a rider who appears to change size is a rider
 * whose movement you cannot judge. The frame of reference has to hold still for
 * the motion inside it to mean anything.
 */
export function boundsOf(tracks: readonly Trajectory3[]): Bounds3 {
  let minX = Infinity;
  let minY = Infinity;
  let minZ = Infinity;
  let maxX = -Infinity;
  let maxY = -Infinity;
  let maxZ = -Infinity;

  for (const track of tracks) {
    for (let i = 0; i < track.x.length; i += 1) {
      if (track.x[i]! < minX) minX = track.x[i]!;
      if (track.x[i]! > maxX) maxX = track.x[i]!;
      if (track.y[i]! < minY) minY = track.y[i]!;
      if (track.y[i]! > maxY) maxY = track.y[i]!;
      if (track.z[i]! < minZ) minZ = track.z[i]!;
      if (track.z[i]! > maxZ) maxZ = track.z[i]!;
    }
  }

  if (!Number.isFinite(minX)) {
    throw new RangeError('Cannot frame a view around no points at all.');
  }
  return { min: { x: minX, y: minY, z: minZ }, max: { x: maxX, y: maxY, z: maxZ } };
}

export interface ViewBox {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
  /** SVG `viewBox` attribute value. */
  readonly attr: string;
}

/**
 * The screen rectangle that holds the whole capture, at this camera angle.
 *
 * Projecting the eight corners of the model-space box and taking their extent
 * is exact for an orthographic projection: the projection is linear, so the
 * image of a box is the convex hull of the images of its corners, and no
 * interior point can escape it.
 *
 * The alternative — a bounding sphere, giving a framing that never changes at
 * all as the camera turns — was rejected because a rider is roughly twice as
 * tall as they are wide, so a sphere would waste most of the frontal view on
 * empty air. This reframes as you rotate, which is correct: turning to look
 * along a narrower axis genuinely should show a narrower rider.
 */
export function viewBox(bounds: Bounds3, camera: Camera, padding = 0.06): ViewBox {
  let minX = Infinity;
  let minY = Infinity;
  let maxX = -Infinity;
  let maxY = -Infinity;

  for (const x of [bounds.min.x, bounds.max.x]) {
    for (const y of [bounds.min.y, bounds.max.y]) {
      for (const z of [bounds.min.z, bounds.max.z]) {
        const p = project({ x, y, z }, camera);
        if (p.x < minX) minX = p.x;
        if (p.x > maxX) maxX = p.x;
        if (p.y < minY) minY = p.y;
        if (p.y > maxY) maxY = p.y;
      }
    }
  }

  // A capture with no extent at all in one direction would otherwise produce a
  // zero-width viewBox, which browsers decline to render.
  const width = Math.max(maxX - minX, 1);
  const height = Math.max(maxY - minY, 1);
  const padX = width * padding;
  const padY = height * padding;

  const box = {
    x: minX - padX,
    y: minY - padY,
    width: width + padX * 2,
    height: height + padY * 2,
  };
  return { ...box, attr: `${box.x} ${box.y} ${box.width} ${box.height}` };
}

/** Shortest signed distance between two angles, in radians. */
export function angleDelta(from: number, to: number): number {
  const twoPi = Math.PI * 2;
  return ((((to - from) % twoPi) + Math.PI * 3) % twoPi) - Math.PI;
}

/**
 * How far the camera is from a detent, as a single angle.
 *
 * The two axes are combined by taking the larger, not by adding them in
 * quadrature. Azimuth and elevation are not interchangeable — near the
 * overhead position a large azimuth change barely moves the picture — so a
 * Euclidean distance in angle space would report a misleading number. The
 * larger of the two is a conservative bound on how far off the view really is.
 */
export function detentDistance(camera: Camera, detent: Detent): number {
  return Math.max(
    Math.abs(angleDelta(camera.azimuth, detent.camera.azimuth)),
    Math.abs(angleDelta(camera.elevation, detent.camera.elevation)),
  );
}

export interface NearestDetent {
  readonly detent: Detent;
  readonly distance: number;
}

export function nearestDetent(camera: Camera, detents: readonly Detent[]): NearestDetent {
  let best: NearestDetent | undefined;
  for (const detent of detents) {
    const distance = detentDistance(camera, detent);
    if (best === undefined || distance < best.distance) best = { detent, distance };
  }
  if (best === undefined) throw new Error('There must be at least one detent.');
  return best;
}

/** Within this angle of a detent, the view counts as being in that plane. */
export const DETENT_SNAP = (7 * Math.PI) / 180;

/**
 * Snap to a detent if the camera is close enough to one.
 *
 * Seven degrees is chosen to be forgiving enough that a deliberate drag toward
 * the frontal plane lands in it, and tight enough that an off-plane view is
 * never silently reported as an on-plane measurement. That second half is the
 * reason the threshold is narrow: the label under the view says which anatomical
 * plane you are looking at, and it must not lie by five degrees.
 */
export function snapCamera(camera: Camera, detents: readonly Detent[]): Camera {
  const { detent, distance } = nearestDetent(camera, detents);
  return distance <= DETENT_SNAP ? detent.camera : camera;
}

/** Keep elevation within a quarter turn either side of level. */
export function clampElevation(elevation: number): number {
  return Math.min(QUARTER_TURN, Math.max(-QUARTER_TURN, elevation));
}
