import { mean } from './stats.ts';

/**
 * Algebraic circle fitting, Pratt (1987).
 *
 * Given points scattered around a circle, recover its centre and radius. Here
 * the points are the pedal spindle's path through a capture and the circle is
 * the crank's orbit, so the centre is the bottom bracket and the radius is the
 * crank length — two things the `.pose` file never records but which the whole
 * fore-aft measurement is stated relative to.
 */

export interface Circle {
  readonly cx: number;
  readonly cy: number;
  readonly r: number;
}

/**
 * Fit a circle to scattered points.
 *
 * "Algebraic" means it minimises a quantity that has a closed-form solution
 * rather than the true geometric distance from each point to the circle, which
 * would need iteration from a starting guess. Pratt's variant is the one worth
 * knowing: the obvious algebraic fit (Kåsa) is badly biased when the points
 * cover only part of the circle, because it effectively weights points by their
 * distance from the centre and pulls the radius in. Pratt normalises that away
 * and stays accurate on short arcs.
 *
 * A full pedal stroke is a complete circle, so on clean data the two agree.
 * Pratt earns its place on the captures where it doesn't hold — a rider who
 * stops pedalling mid-capture, or a foot marker that drops out through part of
 * the stroke, leaves an arc rather than a circle.
 *
 * The maths: expand the circle equation into the quadratic form
 * `A(x²+y²) + Bx + Cy + D = 0`, impose Pratt's constraint `B² + C² − 4AD = 1`,
 * and the solution is the smallest root of a quartic in one variable — found
 * below by Newton's method from zero, which is guaranteed to converge from that
 * side. This is a direct port of MATLAB's `CircleFitByPratt`.
 */
export function fitCircle(x: ArrayLike<number>, y: ArrayLike<number>): Circle {
  if (x.length !== y.length) {
    throw new RangeError(`Circle fitting needs matching inputs, got ${x.length} and ${y.length}.`);
  }
  if (x.length < 3) {
    throw new RangeError(`Circle fitting needs at least three points, got ${x.length}.`);
  }

  // Centre the data first. The moments below involve differences of similar
  // large numbers, and marker coordinates sit hundreds of millimetres from the
  // origin — subtracting the centroid keeps that cancellation from eating the
  // precision the fit depends on.
  const xm = mean(x as Float64Array);
  const ym = mean(y as Float64Array);

  const n = x.length;
  const X = new Float64Array(n);
  const Y = new Float64Array(n);
  const Z = new Float64Array(n);
  for (let i = 0; i < n; i += 1) {
    X[i] = x[i]! - xm;
    Y[i] = y[i]! - ym;
    Z[i] = X[i]! * X[i]! + Y[i]! * Y[i]!;
  }

  const moment = (a: Float64Array, b: Float64Array): number =>
    mean(Float64Array.from(a, (v, i) => v * b[i]!));

  const Mxy = moment(X, Y);
  const Mxx = moment(X, X);
  const Myy = moment(Y, Y);
  const Mxz = moment(X, Z);
  const Myz = moment(Y, Z);
  const Mzz = moment(Z, Z);

  const Mz = Mxx + Myy;
  const covXY = Mxx * Myy - Mxy * Mxy;
  const Mxz2 = Mxz * Mxz;
  const Myz2 = Myz * Myz;

  const A2 = 4.0 * covXY - 3.0 * Mz * Mz - Mzz;
  const A1 = Mzz * Mz + 4.0 * covXY * Mz - Mxz2 - Myz2 - Mz ** 3;
  const A0 = Mxz2 * Myy + Myz2 * Mxx - Mzz * covXY - 2.0 * Mxz * Myz * Mxy + Mz * Mz * covXY;
  const A22 = A2 + A2;

  // Newton's method on the characteristic polynomial, from zero. Twenty
  // iterations is far more than the handful it takes to reach the 1e-12
  // relative tolerance; it is a bound, not an expectation.
  let root = 0.0;
  let value = 1e20;
  for (let i = 0; i < 20; i += 1) {
    const previous = value;
    value = A0 + root * (A1 + root * (A2 + 4.0 * root * root));
    // Diverging rather than converging: fall back to zero, which is the correct
    // root for data that lies exactly on a circle.
    if (Math.abs(value) > Math.abs(previous)) {
      root = 0.0;
      break;
    }
    const slope = A1 + root * (A22 + 16.0 * root * root);
    const last = root;
    root = root - value / slope;
    if (root !== 0 && Math.abs((root - last) / root) < 1e-12) break;
    if (root < 0) root = 0.0;
  }

  const det = root * root - root * Mz + covXY;
  const cx = (Mxz * (Myy - root) - Myz * Mxy) / det / 2.0;
  const cy = (Myz * (Mxx - root) - Mxz * Mxy) / det / 2.0;

  return {
    cx: cx + xm,
    cy: cy + ym,
    r: Math.sqrt(cx * cx + cy * cy + Mz + 2.0 * root),
  };
}
