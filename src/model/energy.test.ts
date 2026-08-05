import { describe, expect, it } from 'vitest';
import { analyse } from './analyse.ts';
import { G, mechanicalEnergy } from './energy.ts';
import type { Trajectory3 } from './types.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';

const f64 = (values: number[]) => Float64Array.from(values);

/** A trajectory from three plain arrays, in millimetres. */
const track = (x: number[], y: number[], z: number[]): Trajectory3 => ({
  x: f64(x),
  y: f64(y),
  z: f64(z),
});

describe('mechanicalEnergy', () => {
  /*
   * Checked against arithmetic that can be done on paper before it is checked
   * against a capture. A body lifted 100 mm gains `m·g·h` joules, and that is
   * true whatever the rest of this file does.
   *
   * Up is -y, so the *second* sample here is the higher one. Getting that
   * backwards would produce a potential energy curve that is a perfect mirror
   * of the truth — smooth, plausible, and exactly out of phase.
   */
  it('gains potential energy as the mass rises, with up being -y', () => {
    const dt = 0.5;
    const e = mechanicalEnergy(track([0, 0], [0, -100], [0, 0]), 80, dt);
    expect(e.potentialRange).toBeCloseTo(80 * G * 0.1, 9);
    expect(e.potential[1]!).toBeGreaterThan(e.potential[0]!);
  });

  it('measures potential energy from the capture mean, so it averages to zero', () => {
    const e = mechanicalEnergy(track([0, 0, 0], [0, -100, -200], [0, 0, 0]), 80, 0.1);
    const mean = (e.potential[0]! + e.potential[1]! + e.potential[2]!) / 3;
    expect(mean).toBeCloseTo(0, 9);
  });

  /*
   * Kinetic energy is where the unit conversions bite: the model is in
   * millimetres, the answer is in joules, and the velocity is squared, so a
   * factor of a thousand in the wrong place lands as a factor of a million.
   * One metre per second in a straight line is the case with no arithmetic in
   * it at all.
   */
  it('converts millimetres per sample into joules', () => {
    // 100 mm per 0.1 s is 1 m/s. Central differences make the middle sample the
    // one to read; the ends are one-sided and so are not exactly on it.
    const e = mechanicalEnergy(track([0, 100, 200], [0, 0, 0], [0, 0, 0]), 80, 0.1);
    expect(e.speed[1]!).toBeCloseTo(1, 9);
    expect(e.kinetic[1]!).toBeCloseTo(0.5 * 80 * 1, 9);
  });

  it('counts speed in all three directions, not just the two you can see', () => {
    const flat = mechanicalEnergy(track([0, 100, 200], [0, 0, 0], [0, 0, 0]), 80, 0.1);
    const withSway = mechanicalEnergy(track([0, 100, 200], [0, 0, 0], [0, 100, 200]), 80, 0.1);
    expect(withSway.speed[1]!).toBeCloseTo(Math.SQRT2 * flat.speed[1]!, 9);
  });

  it('adds its two terms into the total', () => {
    const e = mechanicalEnergy(track([0, 40, 90], [0, -30, -70], [0, 5, 9]), 78, 0.02);
    for (let i = 0; i < e.total.length; i += 1) {
      expect(e.total[i]!).toBeCloseTo(e.potential[i]! + e.kinetic[i]!, 12);
    }
  });

  /*
   * Central differences are symmetric in time, which is the property that
   * matters here: the panel draws this against a playhead, so a scheme that
   * reported the kinetic peak half a sample late would put the marker in the
   * wrong place. Reversing the signal must mirror the result exactly.
   */
  it('does not shift the signal in time', () => {
    const forward = mechanicalEnergy(
      track([0, 10, 40, 90, 160], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]),
      80,
      0.1,
    );
    const backward = mechanicalEnergy(
      track([160, 90, 40, 10, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]),
      80,
      0.1,
    );
    for (let i = 0; i < 5; i += 1) {
      expect(forward.speed[i]!).toBeCloseTo(backward.speed[4 - i]!, 12);
    }
  });

  it('returns zeroes rather than NaN for an empty capture', () => {
    const e = mechanicalEnergy(track([], [], []), 80, 0.1);
    expect(e.totalRange).toBe(0);
    expect(e.potential).toHaveLength(0);
  });

  /*
   * The finding the panel exists to show, asserted on real captures so it
   * cannot quietly stop being true. A seated rider on a trainer lifts their
   * mass a couple of centimetres twice a revolution and translates it barely at
   * all, so potential energy dominates kinetic by more than an order of
   * magnitude. If this ever inverts, either the model has broken or the app is
   * being handed a kind of capture it was not built for.
   */
  describe.each(fixtureIndex())('$name', (entry) => {
    const analysis = analyse(loadPoseSource(loadFixture(entry.name).source));
    const energy = mechanicalEnergy(
      analysis.centreOfMass.com,
      analysis.params.mass,
      1 / analysis.resampled.rate,
    );

    it('is dominated by lifting the rider, not by moving them along', () => {
      expect(energy.potentialRange).toBeGreaterThan(5);
      expect(energy.potentialRange).toBeLessThan(60);
      expect(energy.kineticRange).toBeLessThan(energy.potentialRange / 5);
    });

    it('keeps the centre of mass at a walking pace or less', () => {
      for (let i = 0; i < energy.speed.length; i += 1) {
        expect(energy.speed[i]!).toBeLessThan(2);
      }
    });
  });
});
