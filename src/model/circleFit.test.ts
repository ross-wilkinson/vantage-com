import { describe, expect, it } from 'vitest';
import { fitCircle } from './circleFit.ts';

/** Points on a circle, optionally only part of one. */
function arc(
  cx: number,
  cy: number,
  r: number,
  count: number,
  from = 0,
  to = 2 * Math.PI,
): { x: Float64Array; y: Float64Array } {
  const x = new Float64Array(count);
  const y = new Float64Array(count);
  for (let i = 0; i < count; i += 1) {
    const t = from + ((to - from) * i) / count;
    x[i] = cx + r * Math.cos(t);
    y[i] = cy + r * Math.sin(t);
  }
  return { x, y };
}

/** Deterministic pseudo-random noise, so a failure is always reproducible. */
function jitter(values: Float64Array, amplitude: number, seed: number): Float64Array {
  let state = seed;
  return Float64Array.from(values, (v) => {
    state = (state * 1103515245 + 12345) % 2147483648;
    return v + ((state / 2147483648) * 2 - 1) * amplitude;
  });
}

describe('fitCircle', () => {
  /*
   * The tests below check the fit against circles constructed from
   * trigonometry — an oracle with no connection to the fitting algorithm. The
   * fixtures prove agreement with the Python reference; these prove the maths
   * is right, which is the part the fixtures cannot speak to.
   */
  it('recovers a circle exactly from points that lie on one', () => {
    const { x, y } = arc(120, -45, 172.5, 64);
    const got = fitCircle(x, y);
    expect(got.cx).toBeCloseTo(120, 9);
    expect(got.cy).toBeCloseTo(-45, 9);
    expect(got.r).toBeCloseTo(172.5, 9);
  });

  it('recovers a circle far from the origin', () => {
    // Marker coordinates sit hundreds of millimetres out, which is where an
    // algebraic fit loses precision if the data is not centred first.
    const { x, y } = arc(-4241.5, 4005.1, 172.3, 128);
    const got = fitCircle(x, y);
    expect(got.cx).toBeCloseTo(-4241.5, 6);
    expect(got.cy).toBeCloseTo(4005.1, 6);
    expect(got.r).toBeCloseTo(172.3, 6);
  });

  it('is barely moved by noise on every point', () => {
    const clean = arc(50, 50, 170, 200);
    const got = fitCircle(jitter(clean.x, 2, 7), jitter(clean.y, 2, 99));
    expect(got.cx).toBeCloseTo(50, 0);
    expect(got.cy).toBeCloseTo(50, 0);
    expect(got.r).toBeCloseTo(170, 0);
  });

  /*
   * Pratt's reason for existing. The naive algebraic fit is badly biased on a
   * short arc — it pulls the radius in. This matters for captures where the
   * rider stops pedalling or the foot marker drops out through part of the
   * stroke, leaving less than a full revolution to fit.
   */
  it('holds up on a quarter arc, where a naive algebraic fit would not', () => {
    const { x, y } = arc(0, 0, 170, 50, 0, Math.PI / 2);
    const got = fitCircle(x, y);
    expect(got.cx).toBeCloseTo(0, 6);
    expect(got.cy).toBeCloseTo(0, 6);
    expect(got.r).toBeCloseTo(170, 6);
  });

  it('is unchanged by translating the data', () => {
    const base = arc(0, 0, 170, 64);
    const here = fitCircle(base.x, base.y);
    const there = fitCircle(
      Float64Array.from(base.x, (v) => v + 1000),
      Float64Array.from(base.y, (v) => v - 500),
    );
    expect(there.cx - 1000).toBeCloseTo(here.cx, 6);
    expect(there.cy + 500).toBeCloseTo(here.cy, 6);
    expect(there.r).toBeCloseTo(here.r, 6);
  });

  it('is unchanged by rotating the data', () => {
    const base = arc(30, 10, 170, 64);
    const a = Math.PI / 3;
    const spun = fitCircle(
      Float64Array.from(base.x, (v, i) => v * Math.cos(a) - base.y[i]! * Math.sin(a)),
      Float64Array.from(base.x, (v, i) => v * Math.sin(a) + base.y[i]! * Math.cos(a)),
    );
    expect(spun.r).toBeCloseTo(170, 6);
    expect(spun.cx).toBeCloseTo(30 * Math.cos(a) - 10 * Math.sin(a), 6);
    expect(spun.cy).toBeCloseTo(30 * Math.sin(a) + 10 * Math.cos(a), 6);
  });

  it('needs three points to define a circle', () => {
    expect(() => fitCircle(new Float64Array(2), new Float64Array(2))).toThrow(
      /at least three points/,
    );
    expect(() => fitCircle(new Float64Array(5), new Float64Array(4))).toThrow(/matching inputs/);
  });
});
