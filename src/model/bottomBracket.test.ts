import { describe, expect, it } from 'vitest';
import {
  FIXTURE_PRECISION,
  fixtureIndex,
  loadFixture,
  loadPoseSource,
  summariseScalar,
} from '../test/fixtures.ts';
import { analyse } from './analyse.ts';
import { pedalSpindle } from './bottomBracket.ts';
import { mean } from './stats.ts';
import type { Trajectory3 } from './types.ts';

describe('bottom bracket and fore-aft balance — against the golden fixtures', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const result = analyse(loadPoseSource(fixture.source), {
        ...fixture.params,
        method: fixture.params.resampleMethod,
      });

      it('reconstructs the same pedal spindle path', () => {
        const expected = fixture.samples.spindle;
        const { spindle } = result.bottomBracket;
        expect(expected.length).toBe(Math.ceil(spindle.x.length / fixture.stride));

        expected.forEach((row, i) => {
          const k = i * fixture.stride;
          expect(spindle.x[k]).toBeCloseTo(row[0], FIXTURE_PRECISION);
          expect(spindle.y[k]).toBeCloseTo(row[1], FIXTURE_PRECISION);
        });
      });

      it('matches the reference spindle statistics over the full series', () => {
        const expected = fixture.stats.spindle;
        const { spindle } = result.bottomBracket;
        expect(spindle.x.length).toBe(expected.n);
        expect(mean(spindle.x)).toBeCloseTo(expected.mean[0], FIXTURE_PRECISION);
        expect(mean(spindle.y)).toBeCloseTo(expected.mean[1], FIXTURE_PRECISION);
        expect(Math.min(...spindle.x)).toBeCloseTo(expected.min[0], FIXTURE_PRECISION);
        expect(Math.max(...spindle.y)).toBeCloseTo(expected.max[1], FIXTURE_PRECISION);
      });

      it('fits the same bottom bracket and crank length', () => {
        expect(result.bottomBracket.x).toBeCloseTo(fixture.scalars.bbX, FIXTURE_PRECISION);
        expect(result.bottomBracket.y).toBeCloseTo(fixture.scalars.bbY, FIXTURE_PRECISION);
        expect(result.bottomBracket.crankLength).toBeCloseTo(
          fixture.scalars.crankLength,
          FIXTURE_PRECISION,
        );
      });

      it('produces the same fore-aft balance at every sampled frame', () => {
        const expected = fixture.samples.com2bb;
        const { com2bb } = result.balance;
        expected.forEach((value, i) => {
          expect(com2bb[i * fixture.stride]).toBeCloseTo(value, FIXTURE_PRECISION);
        });
      });

      it('produces the same fore-aft balance over the full series', () => {
        const expected = fixture.stats.com2bb;
        const got = summariseScalar(result.balance.com2bb);
        expect(got.n).toBe(expected.n);
        expect(got.mean).toBeCloseTo(expected.mean, FIXTURE_PRECISION);
        expect(got.min).toBeCloseTo(expected.min, FIXTURE_PRECISION);
        expect(got.max).toBeCloseTo(expected.max, FIXTURE_PRECISION);
      });

      /*
       * The end-to-end acceptance criterion from the handoff: a fitter drops in
       * a file and reads this one number. Every stage above exists to produce
       * it, and the index carries it separately from the fixture body so this
       * check does not depend on the same file being right.
       */
      it('reports the headline number the index recorded', () => {
        expect(result.balance.mean).toBeCloseTo(entry.com2bbMean, FIXTURE_PRECISION);
      });

      /*
       * The fit is over-determined, so it can be checked against the physical
       * world rather than only against itself. Cranks come in a handful of
       * lengths between 165 and 175 mm; a fit that returned 300 would mean the
       * spindle offset or the marker frame was wrong, and nothing else in the
       * pipeline would notice.
       */
      it('recovers a crank length that exists on real bicycles', () => {
        expect(result.bottomBracket.crankLength).toBeGreaterThan(160);
        expect(result.bottomBracket.crankLength).toBeLessThan(185);
      });

      it('puts the rider forward of the bottom bracket by a plausible amount', () => {
        expect(result.balance.mean).toBeGreaterThan(50);
        expect(result.balance.mean).toBeLessThan(300);
      });
    });
  }
});

describe('pedalSpindle', () => {
  const track = (x: number[], y: number[]): Trajectory3 => ({
    x: Float64Array.from(x),
    y: Float64Array.from(y),
    z: new Float64Array(x.length),
  });

  it('applies the offset in the frame of the foot, not the world', () => {
    // Foot at the origin, heel directly behind it along +x.
    const foot = track([0, 0], [0, 0]);
    const heel = track([10, 0], [0, 10]);
    // Same rider, same offset — but the shoe has rotated a quarter turn
    // between the two frames, so the spindle must rotate with it.
    const got = pedalSpindle(foot, heel, 5, 0);
    expect(got.x[0]).toBeCloseTo(5, 12);
    expect(got.y[0]).toBeCloseTo(0, 12);
    expect(got.x[1]).toBeCloseTo(0, 12);
    expect(got.y[1]).toBeCloseTo(5, 12);
  });

  it('applies psoZ perpendicular to the foot-to-heel direction', () => {
    const foot = track([0], [0]);
    const heel = track([10], [0]);
    const got = pedalSpindle(foot, heel, 0, 7);
    expect(got.x[0]).toBeCloseTo(0, 12);
    expect(got.y[0]).toBeCloseTo(7, 12);
  });

  it('leaves the spindle on the foot marker when the offset is zero', () => {
    const foot = track([3, -8], [4, 2]);
    const heel = track([13, -8], [4, 12]);
    const got = pedalSpindle(foot, heel, 0, 0);
    expect(Array.from(got.x)).toEqual([3, -8]);
    expect(Array.from(got.y)).toEqual([4, 2]);
  });

  /*
   * The offset is a per-session calibration for a particular shoe, cleat and
   * pedal stack. The MATLAB original ignored it and used a flat 50 mm for every
   * rider — this asserts the file's own values actually reach the calculation,
   * which is the whole substance of that correction.
   */
  it('uses the calibration stored in the file', () => {
    const entry = fixtureIndex()[0];
    if (entry === undefined) throw new Error('no fixtures');
    const fixture = loadFixture(entry.name);
    const source = loadPoseSource(fixture.source);
    const asMeasured = analyse(source, { ...fixture.params, method: 'cubic' });

    expect(fixture.header.psoX).not.toBe(0);
    // Both fixtures carry a psoZ well away from the hardcoded 50 mm, so a fit
    // that ignored the file would land somewhere else entirely.
    const withFlatOffset = pedalSpindle(asMeasured.model.left.ft, asMeasured.model.left.he, 0, -50);
    expect(mean(withFlatOffset.x)).not.toBeCloseTo(mean(asMeasured.bottomBracket.spindle.x), 1);
  });
});
