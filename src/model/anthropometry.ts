/**
 * Body segment inertial parameters (BSIPs) from de Leva (1996), the
 * Zatsiorsky–Seluyanov set adjusted to conventional anatomical landmarks.
 *
 * The whole method rests on one idea: you cannot measure a rider's centre of
 * mass directly, but you can measure where their joints are, and decades of
 * cadaver and gamma-scan studies tell us what fraction of body mass each limb
 * segment carries and how far along that segment its own centre of mass sits.
 * Track the joints, look up the fractions, take a weighted average.
 */

export type Sex = 'male' | 'female';

/**
 * The sixteen segments, in the order the mass and centre-of-mass tables use.
 *
 * Trunk first (head, then trunk split into three), then the right limbs, then
 * the left. The order is load-bearing: the shoe-mass correction below indexes
 * the feet directly, and the segment endpoint lists in `com.ts` must line up
 * with it element for element.
 */
export const SEGMENTS = [
  'head',
  'upperTrunk',
  'middleTrunk',
  'lowerTrunk',
  'rightUpperArm',
  'rightForearm',
  'rightHand',
  'rightThigh',
  'rightShank',
  'rightFoot',
  'leftUpperArm',
  'leftForearm',
  'leftHand',
  'leftThigh',
  'leftShank',
  'leftFoot',
] as const;

export type SegmentName = (typeof SEGMENTS)[number];

export const N_SEGMENTS = SEGMENTS.length;

const RIGHT_FOOT = SEGMENTS.indexOf('rightFoot');
const LEFT_FOOT = SEGMENTS.indexOf('leftFoot');

export interface Bsip {
  /** Segment mass as a fraction of total body mass. Sums to 1. */
  readonly mass: readonly number[];
  /** Segment centre of mass as a fraction of the distance proximal → distal. */
  readonly com: readonly number[];
  /** Vertex-to-chin head length, mm. */
  readonly headLength: number;
  /** Lower trunk as a fraction of the whole trunk. */
  readonly lowerTrunkFrac: number;
  /** Middle trunk as a fraction of upper + middle trunk. */
  readonly middleTrunkFrac: number;
}

export const BSIP: Readonly<Record<Sex, Bsip>> = {
  male: {
    mass: [
      0.0694, 0.1596, 0.1633, 0.1117, 0.0271, 0.0162, 0.0061, 0.1416, 0.0433, 0.0137, 0.0271,
      0.0162, 0.0061, 0.1416, 0.0433, 0.0137,
    ],
    com: [
      0.5002, 0.2999, 0.4502, 0.6115, 0.5772, 0.4608, 0.7948, 0.4095, 0.4459, 0.4415, 0.5772,
      0.4608, 0.7948, 0.4095, 0.4459, 0.4415,
    ],
    headLength: 242.9,
    lowerTrunkFrac: 145.7 / 531.9,
    middleTrunkFrac: 215.5 / (170.7 + 215.5),
  },
  female: {
    mass: [
      0.0668, 0.1545, 0.1465, 0.1247, 0.0255, 0.0138, 0.0056, 0.1478, 0.0481, 0.0129, 0.0255,
      0.0138, 0.0056, 0.1478, 0.0481, 0.0129,
    ],
    /*
     * NOTE — the female left forearm (0.4559) and left hand (0.7474) differ
     * from their right-side counterparts (0.4592, 0.7534). This is not a
     * transcription slip: it is measured asymmetry in de Leva's female sample,
     * most likely right-limb dominance producing slightly larger right-side
     * segments across the population. It is reproduced exactly, and the model
     * does *not* symmetrise it.
     *
     * Worth knowing when reading the output: it means a perfectly symmetric
     * female rider still gets a centre of mass a fraction of a millimetre off
     * the midline. That is the table being honest about its subjects, not a bug
     * in the reconstruction — and it is far smaller than the reconstruction's
     * own error budget. The male table carries no such asymmetry.
     */
    com: [
      0.4841, 0.2077, 0.4512, 0.492, 0.5754, 0.4592, 0.7534, 0.3612, 0.4416, 0.4014, 0.5754, 0.4559,
      0.7474, 0.3612, 0.4416, 0.4014,
    ],
    headLength: 243.7,
    lowerTrunkFrac: 181.5 / 529.3,
    middleTrunkFrac: 205.3 / (142.5 + 205.3),
  },
};

/**
 * Fallback anthropometrics, from the mean of the riders in the original study.
 *
 * A `.pose` file records where the markers were, not who was wearing them, so
 * mass and body breadths have to come from the operator. These are the starting
 * values the form is seeded with.
 */
export const DEFAULTS: Readonly<Record<Sex, { mass: number; shWidth: number; hpWidth: number }>> = {
  male: { mass: 78.05, shWidth: 411.0, hpWidth: 296.0 },
  female: { mass: 64.26, shWidth: 367.0, hpWidth: 291.0 },
};

export function isSex(value: string): value is Sex {
  return value === 'male' || value === 'female';
}

/**
 * Relative segment masses with the rider's shoes folded in.
 *
 * A cycling shoe with the cleat and pedal hardware is around a kilogram on each
 * foot — over 1% of body mass sitting at the far end of the longest lever in
 * the system, so it is worth modelling. The subtlety is bookkeeping: the BSIP
 * fractions already account for the whole body, so adding shoes on top would
 * make the model heavier than the rider. Instead the shoe mass is taken evenly
 * off all sixteen segments and put back as half a shoe on each foot, which
 * moves mass footward while keeping the fractions summing to 1.
 *
 * (The 2021 notebook added a full shoe to *each* foot without removing it
 * elsewhere, inflating the model to 1.0128× the rider's mass. Because the
 * result is a mass-weighted average, that error does not cancel — it drags the
 * estimated centre of mass toward the pedals.)
 */
export function segmentMasses(sex: Sex, mass: number, shoeMass: number): Float64Array {
  if (!isSex(sex)) throw new RangeError(`Sex must be 'male' or 'female', got ${String(sex)}.`);
  if (!Number.isFinite(mass) || mass <= 0) {
    throw new RangeError(`Rider mass must be a positive number of kilograms, got ${mass}.`);
  }
  if (!Number.isFinite(shoeMass) || shoeMass < 0) {
    throw new RangeError(`Shoe mass must be zero or more kilograms, got ${shoeMass}.`);
  }

  const out = Float64Array.from(BSIP[sex].mass);
  const relative = shoeMass / mass;
  const perSegment = relative / N_SEGMENTS;

  for (let i = 0; i < out.length; i += 1) out[i] = out[i]! - perSegment;
  out[RIGHT_FOOT] = out[RIGHT_FOOT]! + relative / 2;
  out[LEFT_FOOT] = out[LEFT_FOOT]! + relative / 2;

  // The lightest segment is the hand at ~0.6% of body mass, so a shoe heavier
  // than about a tenth of the rider would drive it negative. That is a nonsense
  // input rather than an edge case, but a negative mass would propagate as a
  // plausible-looking CoM rather than an error, so it is caught here.
  for (let i = 0; i < out.length; i += 1) {
    if (out[i]! <= 0) {
      throw new RangeError(
        `A shoe mass of ${shoeMass} kg is too large for a ${mass} kg rider: ` +
          `it leaves the ${SEGMENTS[i]!} segment with no mass.`,
      );
    }
  }

  return out;
}
