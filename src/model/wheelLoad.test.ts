import { describe, expect, it } from 'vitest';
import { com2bbForFraction, wheelLoad, DEFAULT_BIKE } from './wheelLoad.ts';

const f64 = (values: number[]) => Float64Array.from(values);

describe('wheelLoad', () => {
  /*
   * The whole calculation is one lever, so it is checked at the two places
   * where the answer is known without doing any arithmetic: a rider whose mass
   * is exactly over an axle puts all of their weight on it. If the lever arm is
   * measured from the wrong end, or the sign of the fore-aft convention is
   * flipped, these two swap — which is the failure this is here to catch, and
   * one that is invisible in a plausible-looking 45%.
   */
  it('puts all the weight on the wheel the rider is sitting over', () => {
    const overRear = wheelLoad(f64([-DEFAULT_BIKE.bbToRearAxle]), 80, DEFAULT_BIKE);
    expect(overRear.rear).toBeCloseTo(1, 12);
    expect(overRear.front).toBeCloseTo(0, 12);

    const front = DEFAULT_BIKE.wheelbase - DEFAULT_BIKE.bbToRearAxle;
    const overFront = wheelLoad(f64([front]), 80, DEFAULT_BIKE);
    expect(overFront.front).toBeCloseTo(1, 12);
  });

  it('splits the rider mass between the wheels and loses none of it', () => {
    const load = wheelLoad(f64([60, 70, 80]), 78, DEFAULT_BIKE);
    expect(load.front + load.rear).toBeCloseTo(1, 12);
    expect(load.frontMass + load.rearMass).toBeCloseTo(78, 10);
  });

  it('reads a road position as a little rearward of centre', () => {
    // 62 mm forward of the bottom bracket is the hoods capture in the fixtures.
    const load = wheelLoad(f64([62]), 78, DEFAULT_BIKE);
    expect(load.front).toBeGreaterThan(0.4);
    expect(load.front).toBeLessThan(0.5);
  });

  /*
   * Past the axles the lever stops describing anything: the bike is pivoting
   * over one wheel and the other has left the ground. The arithmetic happily
   * reports 110%, which would render as a chart axis running past full scale.
   */
  it('does not report more than all of the weight on one wheel', () => {
    const load = wheelLoad(f64([-900, 900]), 80, DEFAULT_BIKE);
    expect(Array.from(load.frontFraction)).toEqual([0, 1]);
  });

  it('inverts back to the fore-aft position it came from', () => {
    for (const mm of [-200, 0, 62, 300]) {
      const load = wheelLoad(f64([mm]), 80, DEFAULT_BIKE);
      expect(com2bbForFraction(load.front, DEFAULT_BIKE)).toBeCloseTo(mm, 9);
    }
  });

  it('moves weight forward when the rider is put further ahead', () => {
    const back = wheelLoad(f64([0]), 80, DEFAULT_BIKE);
    const forward = wheelLoad(f64([100]), 80, DEFAULT_BIKE);
    expect(forward.front).toBeGreaterThan(back.front);
  });

  /*
   * A longer bike with the rider in the same place is a smaller fraction of the
   * way along it, so the front wheel carries less. This is the reason the
   * geometry is a control rather than a constant: touring frames and criterium
   * frames read the same rider differently.
   */
  it('is sensitive to the wheelbase, which is why it is adjustable', () => {
    const short = wheelLoad(f64([62]), 80, { wheelbase: 960, bbToRearAxle: 405 });
    const long = wheelLoad(f64([62]), 80, { wheelbase: 1080, bbToRearAxle: 405 });
    expect(short.front).toBeGreaterThan(long.front);
  });

  it('survives an empty capture without dividing by nothing', () => {
    const load = wheelLoad(f64([]), 80, DEFAULT_BIKE);
    expect(load.front).toBe(0);
    expect(Number.isNaN(load.frontMass)).toBe(false);
  });
});
