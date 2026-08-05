import { describe, expect, it } from 'vitest';
import { parsePose } from '../parsers/poseParser.ts';
import {
  FIXTURE_PRECISION,
  fixtureIndex,
  loadFixture,
  loadPoseSource,
  summarise,
} from '../test/fixtures.ts';
import { BSIP, SEGMENTS } from './anthropometry.ts';
import { buildBodyModel, resolveParams, type BodyParams } from './bodyModel.ts';
import { centreOfMass, segmentEndpoints } from './com.ts';
import { resample } from './resample.ts';
import { mean } from './stats.ts';

const AXES = ['x', 'y', 'z'] as const;

function modelFor(source: string, rate: number, method: 'cubic' | 'linear', params: BodyParams) {
  const pose = parsePose(loadPoseSource(source));
  return buildBodyModel(pose, resample(pose, { rate, method }), params);
}

describe('centreOfMass — against the golden fixtures', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const params = resolveParams(fixture.params);
      const model = modelFor(
        fixture.source,
        fixture.params.rate,
        fixture.params.resampleMethod,
        params,
      );
      const result = centreOfMass(model, params);

      it('matches the reference centre of mass at every sampled frame', () => {
        const expected = fixture.samples.com3d;
        expect(expected.length).toBe(Math.ceil(model.time.length / fixture.stride));

        expected.forEach((row, i) => {
          const k = i * fixture.stride;
          AXES.forEach((axis, a) => {
            expect(result.com[axis][k]).toBeCloseTo(row[a] ?? NaN, FIXTURE_PRECISION);
          });
        });
      });

      it('matches the reference centre of mass over the full series', () => {
        const expected = fixture.stats.com3d;
        const got = summarise(result.com);
        expect(got.n).toBe(expected.n);
        for (const stat of ['mean', 'min', 'max'] as const) {
          AXES.forEach((_, a) => {
            expect(got[stat][a]).toBeCloseTo(expected[stat][a] ?? NaN, FIXTURE_PRECISION);
          });
        }
      });
    });
  }
});

describe('centreOfMass — properties that must hold of any centre of mass', () => {
  const entry = fixtureIndex()[0];
  if (entry === undefined) throw new Error('no fixtures');
  const fixture = loadFixture(entry.name);
  const base = resolveParams(fixture.params);
  const build = (params: BodyParams): ReturnType<typeof centreOfMass> => {
    const model = modelFor(
      fixture.source,
      fixture.params.rate,
      fixture.params.resampleMethod,
      params,
    );
    return centreOfMass(model, params);
  };
  const result = build(base);

  /*
   * The defining property, and the one that catches a mis-weighted sum: a
   * centre of mass is a convex combination of the segment centres, so it can
   * never lie outside the box that contains them. A sign error, a fraction
   * above 1, or masses that do not sum to 1 all break this.
   */
  it('always lies within the box containing the segment centres', () => {
    for (let i = 0; i < result.time.length; i += 1) {
      for (const axis of AXES) {
        const values = result.segments.com.map((seg) => seg[axis][i]!);
        expect(result.com[axis][i]!).toBeGreaterThanOrEqual(Math.min(...values) - 1e-9);
        expect(result.com[axis][i]!).toBeLessThanOrEqual(Math.max(...values) + 1e-9);
      }
    }
  });

  it('produces one centre per segment, in the documented order', () => {
    expect(result.segments.com).toHaveLength(SEGMENTS.length);
    expect(result.segments.names).toEqual(SEGMENTS);
    for (const seg of result.segments.com) expect(seg.x).toHaveLength(result.time.length);
  });

  it('places each segment centre between its own two endpoints', () => {
    const model = modelFor(
      fixture.source,
      fixture.params.rate,
      fixture.params.resampleMethod,
      base,
    );
    const endpoints = segmentEndpoints(model);
    const fractions = BSIP[base.sex].com;

    endpoints.forEach(({ proximal, distal }, s) => {
      const i = 0;
      for (const axis of AXES) {
        const expected =
          proximal[axis][i]! + fractions[s]! * (distal[axis][i]! - proximal[axis][i]!);
        expect(result.segments.com[s]![axis][i]).toBeCloseTo(expected, 9);
      }
    });
  });

  /*
   * Segment lengths are the cheapest independent check that the endpoint table
   * is wired up correctly. Swap the thigh's distal marker for the ankle and the
   * fixtures would catch it — but so does this, in a form somebody can read
   * without a reference implementation to hand.
   */
  it('produces anatomically plausible segment lengths', () => {
    const model = modelFor(
      fixture.source,
      fixture.params.rate,
      fixture.params.resampleMethod,
      base,
    );
    const byName = new Map(segmentEndpoints(model).map((s) => [s.name, s]));
    const lengthOf = (name: (typeof SEGMENTS)[number]): number => {
      const { proximal, distal } = byName.get(name)!;
      const lengths = Float64Array.from(proximal.x, (_, i) =>
        Math.hypot(
          distal.x[i]! - proximal.x[i]!,
          distal.y[i]! - proximal.y[i]!,
          distal.z[i]! - proximal.z[i]!,
        ),
      );
      return mean(lengths);
    };

    // Millimetres, for an adult male of about 1.8 m.
    expect(lengthOf('rightThigh')).toBeGreaterThan(300);
    expect(lengthOf('rightThigh')).toBeLessThan(550);
    expect(lengthOf('rightShank')).toBeGreaterThan(300);
    expect(lengthOf('rightShank')).toBeLessThan(550);
    expect(lengthOf('rightUpperArm')).toBeGreaterThan(200);
    expect(lengthOf('rightUpperArm')).toBeLessThan(400);
    /*
     * Limbs are modelled as a mirrored pair, so they measure the same — but not
     * to the last bit. The two sides are read from windows half a pedal stroke
     * apart, and the reconstructed side mixes its neighbours' phases (see the
     * pinned inconsistency in bodyModel.test.ts), so the mean lengths agree to
     * a fraction of a millimetre rather than exactly.
     */
    expect(lengthOf('leftThigh')).toBeCloseTo(lengthOf('rightThigh'), 0);
    // The hand is deliberately zero-length: there is no hand marker.
    expect(lengthOf('rightHand')).toBe(0);
  });

  /*
   * The mass fractions are relative, so with no shoes the rider's mass cancels
   * out entirely. This is the check that the shoe correction is the *only*
   * route by which absolute mass enters the model — if anything else ever
   * starts depending on it, this fails.
   */
  it('is independent of the rider mass when they are barefoot', () => {
    const light = build({ ...base, mass: 55, shoeMass: 0 });
    const heavy = build({ ...base, mass: 95, shoeMass: 0 });
    expect(Array.from(heavy.com.x)).toEqual(Array.from(light.com.x));
    expect(Array.from(heavy.com.y)).toEqual(Array.from(light.com.y));
  });

  /*
   * And the physical statement of what the shoe correction is for. Up is -y in
   * Vantage coordinates, so mass moving onto the feet raises mean y.
   */
  it('draws the centre of mass toward the feet as the shoes get heavier', () => {
    const barefoot = mean(build({ ...base, shoeMass: 0 }).com.y);
    const shod = mean(build({ ...base, shoeMass: 1 }).com.y);
    const clogs = mean(build({ ...base, shoeMass: 2 }).com.y);
    expect(shod).toBeGreaterThan(barefoot);
    expect(clogs).toBeGreaterThan(shod);
    // A kilogram of shoe is worth a few millimetres, not a few centimetres.
    expect(shod - barefoot).toBeLessThan(10);
  });

  it('sits between the hip and the shoulder, as a seated rider must', () => {
    const model = modelFor(
      fixture.source,
      fixture.params.rate,
      fixture.params.resampleMethod,
      base,
    );
    const com = mean(result.com.y);
    expect(com).toBeLessThan(mean(model.midHip.y));
    expect(com).toBeGreaterThan(mean(model.midShoulder.y));
  });

  it('moves when the sacral angle changes, and by a documented amount', () => {
    const shallow = mean(build({ ...base, sacralAngle: 44 }).com.x);
    const steep = mean(build({ ...base, sacralAngle: 64 }).com.x);
    // The sensitivity analysis puts +/-10 degrees at a few millimetres of
    // fore-aft CoM. Big enough to matter, small enough not to dominate.
    expect(Math.abs(steep - shallow)).toBeGreaterThan(0.5);
    expect(Math.abs(steep - shallow)).toBeLessThan(30);
  });
});
