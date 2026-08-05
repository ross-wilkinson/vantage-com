/**
 * How the rider's weight lands on the two wheels.
 *
 * The fore-aft number is measured from the bottom bracket because that is the
 * one point on a bicycle the capture can find for itself. But a bottom bracket
 * is not what the bike balances on — the two contact patches are, and where the
 * rider's mass sits between them is what actually decides how the bicycle
 * behaves: front-wheel grip in a corner, whether the back wheel skips under
 * braking, how much weight the hands are carrying, and how a frame designer
 * should place the rider in the first place.
 *
 * Turning one into the other is a lever, and nothing more. Take moments about
 * the rear contact patch: the load on the front wheel is the rider's weight
 * scaled by how far forward of the rear axle their mass sits, as a fraction of
 * the wheelbase.
 *
 * **This is the rider only.** The bicycle's own mass — call it 8 kg, sitting
 * somewhere around the bottom bracket — would shift the split a couple of
 * points toward the rear, but the file says nothing about the frame and
 * inventing a bike mass and centre of mass to add would be dressing up a guess
 * as a measurement. Rider load is the part the capture genuinely determines,
 * and it is also the part a fit changes.
 *
 * **And it is static.** These are the loads at each instant given where the mass
 * is, not the loads including the force needed to accelerate it. On a trainer,
 * where the centre of mass moves a couple of centimetres at walking pace, the
 * two are within a percent of each other. On a rider braking hard down a
 * descent they are not, and this would not be the tool to ask.
 */

export interface BikeGeometry {
  /** Axle to axle, mm. */
  readonly wheelbase: number;
  /** Horizontal distance from the rear axle forward to the bottom bracket, mm. */
  readonly bbToRearAxle: number;
}

/**
 * A 56 cm road bike: 410 mm chainstays with 70 mm of bottom bracket drop puts
 * the axle 404 mm behind the bottom bracket horizontally, and the wheelbase
 * lands just under a metre. Both are stated rather than hidden because they are
 * the only assumptions between the capture and the percentages.
 */
export const DEFAULT_BIKE: BikeGeometry = { wheelbase: 995, bbToRearAxle: 405 };

export interface WheelLoad {
  /** Fraction of rider weight on the front wheel, per frame. */
  readonly frontFraction: Float64Array;
  /** Mean fraction on the front wheel, 0 to 1. */
  readonly front: number;
  /** Mean fraction on the rear wheel, 0 to 1. */
  readonly rear: number;
  /** Mean rider load on each wheel, kg. */
  readonly frontMass: number;
  readonly rearMass: number;
  readonly geometry: BikeGeometry;
}

export function wheelLoad(
  com2bb: Float64Array,
  mass: number,
  geometry: BikeGeometry = DEFAULT_BIKE,
): WheelLoad {
  const n = com2bb.length;
  const frontFraction = new Float64Array(n);
  const { wheelbase, bbToRearAxle } = geometry;

  let total = 0;
  for (let i = 0; i < n; i += 1) {
    /*
     * Clamped, because the arithmetic happily reports 110% on the front wheel
     * for a centre of mass ahead of the front axle. That is a real answer to
     * the wrong question — past 100% the bike is pivoting over the front wheel
     * and the rear one has left the ground, so the lever no longer applies.
     */
    const f = clamp((com2bb[i]! + bbToRearAxle) / wheelbase, 0, 1);
    frontFraction[i] = f;
    total += f;
  }

  const front = n === 0 ? 0 : total / n;
  return {
    frontFraction,
    front,
    rear: 1 - front,
    frontMass: mass * front,
    rearMass: mass * (1 - front),
    geometry,
  };
}

/** The fore-aft position, in mm from the bottom bracket, that a front-wheel share implies. */
export function com2bbForFraction(fraction: number, geometry: BikeGeometry): number {
  return fraction * geometry.wheelbase - geometry.bbToRearAxle;
}

function clamp(value: number, min: number, max: number): number {
  return Math.min(max, Math.max(min, value));
}
