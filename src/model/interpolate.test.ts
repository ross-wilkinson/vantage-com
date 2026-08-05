import { describe, expect, it } from 'vitest';
import { linearInterpolate, naturalCubicSpline } from './interpolate.ts';

const f64 = (values: number[]): Float64Array => Float64Array.from(values);

describe('naturalCubicSpline', () => {
  /*
   * Checked against scipy's CubicSpline(bc_type='natural') — an independent,
   * heavily exercised implementation. The fixtures prove this agrees with our
   * own Python reference, which is necessary but circular on its own: both were
   * written by the same hand from the same derivation. This pins the maths to
   * something neither of them influenced.
   */
  it('agrees with scipy on an irregularly spaced dataset', () => {
    const x = f64([0.0, 0.7, 1.9, 3.3, 4.0, 6.2]);
    const y = f64([2.0, -1.5, 0.25, 3.75, 1.0, -2.5]);
    const xi = f64([
      0.0, 0.5166666667, 1.0333333333, 1.55, 2.0666666667, 2.5833333333, 3.1, 3.6166666667,
      4.1333333333, 4.65, 5.1666666667, 5.6833333333, 6.2,
    ]);
    const expected = [
      2.0, -0.8477661447, -1.9221800655, -1.027931682, 0.9505353469, 3.0009643121, 3.9404962576,
      2.7232869492, 0.4608286848, -1.0850667348, -1.9403722271, -2.3352844348, -2.5,
    ];

    const got = naturalCubicSpline(x, y, xi);
    for (let i = 0; i < expected.length; i += 1) {
      expect(got[i]).toBeCloseTo(expected[i] ?? NaN, 9);
    }
  });

  it('passes exactly through every knot', () => {
    const x = f64([0, 1, 2.5, 4, 7]);
    const y = f64([3, -1, 2, 8, 0]);
    const got = naturalCubicSpline(x, y, x);
    expect(Array.from(got)).toEqual(Array.from(y));
  });

  /*
   * A natural spline reproduces a straight line exactly, because zero second
   * derivative at the ends is the true boundary condition for one. It does not
   * reproduce an arbitrary cubic — that is the price of the natural boundary,
   * and it is the correct expectation rather than a shortcoming.
   */
  it('reproduces a straight line exactly', () => {
    const x = f64([0, 1, 3, 6, 10]);
    const line = (t: number): number => 4.5 * t - 2;
    const y = f64(Array.from(x, line));
    const xi = f64([0.5, 2, 4.25, 9.75]);
    const got = naturalCubicSpline(x, y, xi);
    for (let i = 0; i < xi.length; i += 1) {
      expect(got[i]).toBeCloseTo(line(xi[i] ?? NaN), 10);
    }
  });

  /*
   * "Natural" is precisely the claim that the second derivative is zero at the
   * two outermost knots — measured *at* them, not near them. Curvature grows
   * away from the boundary immediately, so a stencil centred even one step
   * inside reads a genuinely non-zero value.
   */
  it('has zero curvature at both ends, which is what "natural" means', () => {
    const x = f64([0, 1, 2, 3, 4, 5]);
    const y = f64([0, 2, -1, 4, 1, 3]);
    const eps = 1e-3;
    const secondDerivative = (t: number): number => {
      const s = naturalCubicSpline(x, y, f64([t - eps, t, t + eps]));
      return ((s[0] ?? NaN) - 2 * (s[1] ?? NaN) + (s[2] ?? NaN)) / (eps * eps);
    };
    expect(secondDerivative(0)).toBeCloseTo(0, 6);
    expect(secondDerivative(5)).toBeCloseTo(0, 6);
  });

  it('tracks a smooth signal far more closely than linear interpolation', () => {
    const x = f64(Array.from({ length: 15 }, (_, i) => i * 0.5));
    const y = f64(Array.from(x, (t) => Math.sin(t)));
    // Away from the outermost intervals — see the boundary test below for why.
    const xi = f64(Array.from({ length: 200 }, (_, i) => 0.5 + (i * 6) / 199));

    const worst = (got: Float64Array): number =>
      Math.max(...Array.from(got, (v, i) => Math.abs(v - Math.sin(xi[i] ?? NaN))));

    expect(worst(naturalCubicSpline(x, y, xi))).toBeLessThan(
      worst(linearInterpolate(x, y, xi)) / 10,
    );
  });

  /*
   * A property worth knowing rather than a defect, and it is conditional in a
   * way that is easy to get wrong.
   *
   * Forcing zero curvature at the ends is a lie only when the true signal is
   * curved there. On this sine sampled over [0, 7] the two ends behave quite
   * differently: sin''(0) is zero, so the boundary condition happens to be
   * exactly right and the left end is as accurate as the interior; sin''(7) is
   * about -0.66, so the right end is wrong and carries the worst error in the
   * whole series — here roughly sixty times the interior error.
   *
   * It does not matter for this application: the resampling grid is trimmed to
   * the window every marker actually measured, and the model then discards
   * further frames for the contralateral phase shift, so the affected samples
   * are gone before the centre of mass is computed. This test records that the
   * trade was understood rather than overlooked.
   */
  it('loses accuracy at an end only where the signal is genuinely curved', () => {
    const x = f64(Array.from({ length: 15 }, (_, i) => i * 0.5));
    const y = f64(Array.from(x, (t) => Math.sin(t)));
    const at = (from: number, to: number): number => {
      const xi = f64(Array.from({ length: 100 }, (_, i) => from + (i * (to - from)) / 99));
      const got = naturalCubicSpline(x, y, xi);
      return Math.max(...Array.from(got, (v, i) => Math.abs(v - Math.sin(xi[i] ?? NaN))));
    };

    const interior = at(3, 3.5);
    // sin''(7) != 0, so the natural boundary is a poor fit at the right end.
    expect(at(6.5, 7)).toBeGreaterThan(interior * 5);
    // sin''(0) == 0, so the natural boundary is exactly right at the left end.
    expect(at(0, 0.5)).toBeLessThan(interior * 5);
  });

  it('degenerates to linear interpolation when given only two samples', () => {
    const x = f64([1, 3]);
    const y = f64([10, 20]);
    const xi = f64([1, 1.5, 2, 2.5, 3]);
    expect(Array.from(naturalCubicSpline(x, y, xi))).toEqual([10, 12.5, 15, 17.5, 20]);
  });
});

describe('linearInterpolate', () => {
  it('passes exactly through every knot', () => {
    const x = f64([0, 1, 2.5, 4]);
    const y = f64([3, -1, 2, 8]);
    expect(Array.from(linearInterpolate(x, y, x))).toEqual(Array.from(y));
  });

  it('interpolates the midpoint of an interval', () => {
    const x = f64([0, 2, 6]);
    const y = f64([0, 10, 30]);
    expect(Array.from(linearInterpolate(x, y, f64([1, 4])))).toEqual([5, 20]);
  });

  // Matches numpy's `interp`. The resampling grid never asks for values outside
  // the data, so this only guards against a future caller that does.
  it('clamps to the end values rather than extrapolating', () => {
    const x = f64([0, 1, 2]);
    const y = f64([5, 7, 9]);
    expect(Array.from(linearInterpolate(x, y, f64([-100, 100])))).toEqual([5, 9]);
  });
});

describe('interpolation input validation', () => {
  for (const [name, fn] of [
    ['naturalCubicSpline', naturalCubicSpline],
    ['linearInterpolate', linearInterpolate],
  ] as const) {
    it(`${name} rejects mismatched input lengths`, () => {
      expect(() => fn(f64([0, 1, 2]), f64([0, 1]), f64([0.5]))).toThrow(/matching inputs/);
    });

    it(`${name} rejects fewer than two samples`, () => {
      expect(() => fn(f64([0]), f64([1]), f64([0]))).toThrow(/at least two samples/);
    });
  }
});
