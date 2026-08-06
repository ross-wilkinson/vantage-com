import type { Trajectory3 } from './types.ts';

/**
 * Mechanical energy of the centre of mass.
 *
 * The fore-aft number says *where* the mass sits. This says what it costs to
 * keep it moving, and it is the one place in the app where the millimetres turn
 * into joules — the units a physiologist argues in.
 *
 * Two terms, both computed from the centre of mass alone:
 *
 *   **Potential**, `m·g·h`, from the vertical travel. On a bike this is almost
 *   entirely the rider rising and falling on the saddle as the legs alternate.
 *
 *   **Kinetic**, `½·m·v²`, from the speed of the centre of mass through space.
 *
 * The result is usually surprising the first time you see it, and it is the
 * reason this panel exists: on a trainer the potential term swings by ten or
 * twenty joules a stroke while the kinetic term swings by well under one. The
 * rider's mass is not being thrown around — it is being lifted, gently, twice
 * per revolution.
 *
 * **`total` is the point, and it is not conserved.** The familiar picture from
 * a pendulum — potential falling exactly as kinetic rises, their sum flat — does
 * not apply here and it is worth being blunt about why. A pendulum is closed;
 * a rider is not. Muscle puts energy in from a chemical supply, and tissue,
 * saddle and drivetrain take it back out as heat. So the two terms do not
 * cancel, not even approximately: kinetic energy is two orders of magnitude
 * smaller than potential, and their sum rises and falls very nearly as hard as
 * potential alone. That fluctuation is real work, done twice a revolution,
 * which is why it is the series drawn boldest.
 *
 * **What this deliberately does not include.** Every segment's motion *relative
 * to* the centre of mass — the legs, which are the fastest-moving thing on a
 * bicycle — carries kinetic energy that a centre-of-mass calculation cannot
 * see. König's theorem splits total kinetic energy into exactly these two
 * parts, and this computes only the first. So `kinetic` here is the energy of
 * the body treated as a point, not the energy of pedalling, and the panel says
 * so rather than letting the small number be read as "cycling is cheap".
 *
 * Potential energy is reported relative to the capture's own mean height. There
 * is no natural zero — the floor is not in the file — and the question is how
 * much the energy *changes*, so an arbitrary offset would be noise in front of
 * the answer.
 */

/** Standard gravity, m·s⁻². */
export const G = 9.80665;

export interface MechanicalEnergy {
  /** Joules, relative to the capture's mean height. */
  readonly potential: Float64Array;
  /** Joules. Centre-of-mass translation only — see the note above. */
  readonly kinetic: Float64Array;
  readonly total: Float64Array;
  /** Speed of the centre of mass, m/s. */
  readonly speed: Float64Array;
  /** Peak-to-peak, joules. */
  readonly potentialRange: number;
  readonly kineticRange: number;
  readonly totalRange: number;
}

/**
 * Energy of the centre of mass over the capture.
 *
 * Velocity by central differences, which is second-order accurate and — more to
 * the point — symmetric in time, so it does not shift the phase of the result.
 * A forward difference would report the kinetic peak half a sample late, which
 * is invisible in a number and wrong in a chart drawn against a playhead.
 *
 * The two end samples fall back to one-sided differences rather than being
 * dropped, so every array here is the same length as every other array in the
 * analysis and the chart's x-axis needs no special case.
 */
export function mechanicalEnergy(com: Trajectory3, mass: number, dt: number): MechanicalEnergy {
  const n = com.x.length;
  const potential = new Float64Array(n);
  const kinetic = new Float64Array(n);
  const total = new Float64Array(n);
  const speed = new Float64Array(n);

  if (n === 0 || dt <= 0) {
    return {
      potential,
      kinetic,
      total,
      speed,
      potentialRange: 0,
      kineticRange: 0,
      totalRange: 0,
    };
  }

  // Up is -y and the model is in millimetres; both are undone once, here.
  let meanHeight = 0;
  for (let i = 0; i < n; i += 1) meanHeight += -com.y[i]! / 1000;
  meanHeight /= n;

  for (let i = 0; i < n; i += 1) {
    const before = Math.max(0, i - 1);
    const after = Math.min(n - 1, i + 1);
    const span = (after - before) * dt;
    const vx = span === 0 ? 0 : (com.x[after]! - com.x[before]!) / 1000 / span;
    const vy = span === 0 ? 0 : (com.y[after]! - com.y[before]!) / 1000 / span;
    const vz = span === 0 ? 0 : (com.z[after]! - com.z[before]!) / 1000 / span;

    const v2 = vx * vx + vy * vy + vz * vz;
    speed[i] = Math.sqrt(v2);
    potential[i] = mass * G * (-com.y[i]! / 1000 - meanHeight);
    kinetic[i] = 0.5 * mass * v2;
    total[i] = potential[i]! + kinetic[i]!;
  }

  return {
    potential,
    kinetic,
    total,
    speed,
    potentialRange: range(potential),
    kineticRange: range(kinetic),
    totalRange: range(total),
  };
}

function range(values: Float64Array): number {
  let min = Infinity;
  let max = -Infinity;
  for (let i = 0; i < values.length; i += 1) {
    if (values[i]! < min) min = values[i]!;
    if (values[i]! > max) max = values[i]!;
  }
  return Number.isFinite(min) ? max - min : 0;
}
