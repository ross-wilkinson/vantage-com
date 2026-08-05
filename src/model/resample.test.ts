import { describe, expect, it } from 'vitest';
import { parsePose } from '../parsers/poseParser.ts';
import {
  FIXTURE_PRECISION,
  fixtureIndex,
  loadFixture,
  loadPoseSource,
  type Stats3,
} from '../test/fixtures.ts';
import { MARKERS } from './markers.ts';
import { DEFAULT_RATE, resample } from './resample.ts';
import { mean } from './stats.ts';
import type { Trajectory3 } from './types.ts';

const AXES = ['x', 'y', 'z'] as const;

function summarise(track: Trajectory3): Stats3 {
  const per = <T>(fn: (values: Float64Array) => T): [T, T, T] =>
    AXES.map((axis) => fn(track[axis])) as [T, T, T];
  return {
    n: track.x.length,
    mean: per(mean),
    min: per((v) => Math.min(...v)),
    max: per((v) => Math.max(...v)),
  };
}

describe('resample — against the golden fixtures', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const pose = parsePose(loadPoseSource(entry.source));
      const rs = resample(pose, {
        rate: fixture.params.rate,
        method: fixture.params.resampleMethod,
      });

      it('produces a grid of the expected length', () => {
        expect(rs.time.length).toBe(fixture.scalars.nResampled);
      });

      for (const marker of MARKERS) {
        it(`matches the reference ${marker} trajectory at every sampled frame`, () => {
          const expected = fixture.samples.resampled[marker];
          const track = rs.markers[marker];
          expect(expected.length).toBe(Math.ceil(rs.time.length / fixture.stride));

          expected.forEach((row, i) => {
            const k = i * fixture.stride;
            AXES.forEach((axis, a) => {
              expect(track[axis][k]).toBeCloseTo(row[a] ?? NaN, FIXTURE_PRECISION);
            });
          });
        });
      }

      /*
       * The sampled frames above check one frame in ten. These statistics are
       * computed by the reference over the whole series, so an error confined
       * to the nine frames in between still fails here.
       */
      for (const marker of MARKERS) {
        it(`matches the reference ${marker} statistics over the full series`, () => {
          const expected = fixture.stats.resampled[marker];
          const got = summarise(rs.markers[marker]);
          expect(got.n).toBe(expected.n);
          for (const key of ['mean', 'min', 'max'] as const) {
            AXES.forEach((_, a) => {
              expect(got[key][a]).toBeCloseTo(expected[key][a] ?? NaN, FIXTURE_PRECISION);
            });
          }
        });
      }
    });
  }
});

describe('resample — the shared time grid', () => {
  const entry = fixtureIndex()[0];
  if (entry === undefined) throw new Error('no fixtures');
  const pose = parsePose(loadPoseSource(entry.source));

  /*
   * The point of the whole stage. Vantage samples its markers sequentially, so
   * the raw file holds eight different timelines; after this they share one.
   */
  it('collapses eight marker timelines into one', () => {
    const rawStarts = new Set(MARKERS.map((m) => pose.markers[m].time[0]));
    expect(rawStarts.size).toBe(MARKERS.length);

    const rs = resample(pose);
    expect(rs.time.length).toBeGreaterThan(0);
    for (const marker of MARKERS) {
      expect(rs.markers[marker].x.length).toBe(rs.time.length);
    }
  });

  /*
   * The grid deliberately starts at the latest marker start and ends at the
   * earliest marker end. Any wider and some marker would be extrapolated, and
   * invented boundary data would flow into the crank-cycle peak detection.
   */
  it("never asks for a value outside a marker's own measured range", () => {
    const rs = resample(pose);
    const gridStart = rs.time[0] ?? NaN;
    const gridEnd = rs.time[rs.time.length - 1] ?? NaN;

    for (const marker of MARKERS) {
      const t = pose.markers[marker].time;
      expect(gridStart).toBeGreaterThanOrEqual(t[0] ?? NaN);
      expect(gridEnd).toBeLessThanOrEqual(t[t.length - 1] ?? NaN);
    }

    const latestStart = Math.max(...MARKERS.map((m) => pose.markers[m].time[0] ?? NaN));
    expect(gridStart).toBe(latestStart);
  });

  it('spaces samples at exactly the requested rate', () => {
    const rs = resample(pose, { rate: 100 });
    expect(rs.rate).toBe(100);
    for (let i = 1; i < rs.time.length; i += 1) {
      expect((rs.time[i] ?? NaN) - (rs.time[i - 1] ?? NaN)).toBeCloseTo(0.01, 12);
    }
  });

  it('produces roughly twice as many samples at twice the rate', () => {
    const slow = resample(pose, { rate: DEFAULT_RATE / 2 });
    const fast = resample(pose, { rate: DEFAULT_RATE });
    expect(fast.time.length).toBeGreaterThan(slow.time.length * 1.99);
    expect(fast.time.length).toBeLessThan(slow.time.length * 2.01);
  });

  /*
   * The sensitivity work found the interpolation choice moves the final result
   * by under half a millimetre, so linear is a legitimate option rather than a
   * degraded one. This asserts the two agree closely without being identical —
   * if they were identical, the method setting would not be wired up at all.
   */
  it('offers linear interpolation as a genuine alternative to the spline', () => {
    const cubic = resample(pose, { method: 'cubic' });
    const linear = resample(pose, { method: 'linear' });
    expect(linear.method).toBe('linear');

    let worst = 0;
    for (const marker of MARKERS) {
      for (let i = 0; i < cubic.time.length; i += 1) {
        worst = Math.max(
          worst,
          Math.abs((cubic.markers[marker].x[i] ?? 0) - (linear.markers[marker].x[i] ?? 0)),
        );
      }
    }
    expect(worst).toBeGreaterThan(0);
    expect(worst).toBeLessThan(50);
  });

  it('rejects a nonsensical rate', () => {
    expect(() => resample(pose, { rate: 0 })).toThrow(/positive number/);
    expect(() => resample(pose, { rate: -5 })).toThrow(/positive number/);
    expect(() => resample(pose, { rate: Number.NaN })).toThrow(/positive number/);
  });
});
