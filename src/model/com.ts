import { BSIP, SEGMENTS, segmentMasses, type SegmentName } from './anthropometry.ts';
import type { BodyModel, BodyParams } from './bodyModel.ts';
import type { Trajectory3 } from './types.ts';

/**
 * Whole-body centre of mass, by mass-weighted average of sixteen segments.
 *
 * Once the body is assembled this part is almost embarrassingly simple, and
 * that is the point: each segment's centre of mass sits a known fraction of the
 * way from its proximal joint to its distal one, and the body's centre of mass
 * is the average of those points weighted by segment mass. All the difficulty
 * was in getting the joints right.
 */

export interface Segments {
  /** Per-segment centre of mass, in the order of `SEGMENTS`. */
  readonly com: readonly Trajectory3[];
  /** Segment mass fractions actually used, including the shoe correction. */
  readonly mass: Float64Array;
  readonly names: readonly SegmentName[];
}

export interface CentreOfMass {
  readonly time: Float64Array;
  /** Whole-body centre of mass, mm, in left-side view coordinates. */
  readonly com: Trajectory3;
  readonly segments: Segments;
}

export interface SegmentEndpoints {
  readonly name: SegmentName;
  readonly proximal: Trajectory3;
  readonly distal: Trajectory3;
}

/**
 * The proximal and distal endpoint of each segment, in `SEGMENTS` order.
 *
 * Also the skeleton: drawing a line between each pair renders the rider, which
 * is exactly what the viewer does, so this table is shared rather than
 * duplicated there.
 *
 * Two entries deserve a note. The **hand** runs wrist to wrist — a zero-length
 * segment whose centre of mass is the wrist marker itself, because Vantage
 * places no marker on the hand and the alternative would be inventing one. At
 * 0.6% of body mass the error this introduces is smaller than the marker
 * placement noise. The **foot** runs heel to toe rather than ankle to toe,
 * which is de Leva's definition and is why the ankle marker is the distal end
 * of the shank but not the proximal end of the foot.
 */
export function segmentEndpoints(model: BodyModel): SegmentEndpoints[] {
  const { left: l, right: r } = model;
  const proximal: Trajectory3[] = [
    model.head,
    model.midShoulder,
    model.midTrunk,
    model.lowerTrunk,
    r.sh,
    r.el,
    r.wr,
    r.hp,
    r.kn,
    r.he,
    l.sh,
    l.el,
    l.wr,
    l.hp,
    l.kn,
    l.he,
  ];
  const distal: Trajectory3[] = [
    model.midShoulder,
    model.midTrunk,
    model.lowerTrunk,
    model.midHip,
    r.el,
    r.wr,
    r.wr,
    r.kn,
    r.an,
    r.ft,
    l.el,
    l.wr,
    l.wr,
    l.kn,
    l.an,
    l.ft,
  ];
  return SEGMENTS.map((name, i) => ({ name, proximal: proximal[i]!, distal: distal[i]! }));
}

export function centreOfMass(model: BodyModel, params: BodyParams): CentreOfMass {
  const n = model.time.length;
  const fractions = BSIP[params.sex].com;
  const mass = segmentMasses(params.sex, params.mass, params.shoeMass);
  const segments = segmentEndpoints(model);

  const com: Trajectory3 = {
    x: new Float64Array(n),
    y: new Float64Array(n),
    z: new Float64Array(n),
  };
  const segmentCom: Trajectory3[] = [];

  for (let s = 0; s < segments.length; s += 1) {
    const { proximal: p, distal: d } = segments[s]!;
    const f = fractions[s]!;
    const m = mass[s]!;
    const seg: Trajectory3 = {
      x: new Float64Array(n),
      y: new Float64Array(n),
      z: new Float64Array(n),
    };

    for (let i = 0; i < n; i += 1) {
      const x = p.x[i]! + f * (d.x[i]! - p.x[i]!);
      const y = p.y[i]! + f * (d.y[i]! - p.y[i]!);
      const z = p.z[i]! + f * (d.z[i]! - p.z[i]!);
      seg.x[i] = x;
      seg.y[i] = y;
      seg.z[i] = z;
      // The mass fractions sum to 1, so this accumulates a weighted average
      // directly rather than a sum needing division afterwards.
      com.x[i] = com.x[i]! + m * x;
      com.y[i] = com.y[i]! + m * y;
      com.z[i] = com.z[i]! + m * z;
    }

    segmentCom.push(seg);
  }

  return {
    time: model.time,
    com,
    segments: { com: segmentCom, mass, names: SEGMENTS },
  };
}
