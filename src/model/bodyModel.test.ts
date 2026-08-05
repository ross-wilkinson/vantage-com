import { describe, expect, it } from 'vitest';
import { parsePose } from '../parsers/poseParser.ts';
import {
  FIXTURE_PRECISION,
  fixtureIndex,
  loadFixture,
  loadPoseSource,
  summarise,
  summariseScalar,
  type PoseFixture,
  type SideMarkerName,
  type VirtualName,
} from '../test/fixtures.ts';
import { buildBodyModel, resolveParams, type BodyModel } from './bodyModel.ts';
import { MARKERS, type MarkerName } from './markers.ts';
import { resample } from './resample.ts';
import type { Trajectory3 } from './types.ts';

const AXES = ['x', 'y', 'z'] as const;

/**
 * The reference names the left side unsuffixed and the right side `_r`; this
 * port groups them as `left` / `right`. One place to translate, so the mapping
 * is stated once and cannot drift between tests.
 */
function bySideKey(model: BodyModel, key: SideMarkerName): Trajectory3 {
  return key.endsWith('_r')
    ? model.right[key.slice(0, -2) as MarkerName]
    : model.left[key as MarkerName];
}

const VIRTUAL: Readonly<Record<VirtualName, (m: BodyModel) => Trajectory3>> = {
  hd: (m) => m.head,
  mt: (m) => m.midTrunk,
  lt: (m) => m.lowerTrunk,
  mid_sh: (m) => m.midShoulder,
  mid_hp: (m) => m.midHip,
};

function build(fixture: PoseFixture): BodyModel {
  const pose = parsePose(loadPoseSource(fixture.source));
  const rs = resample(pose, { rate: fixture.params.rate, method: fixture.params.resampleMethod });
  return buildBodyModel(pose, rs, resolveParams(fixture.params));
}

describe('buildBodyModel — against the golden fixtures', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const model = build(fixture);

      /*
       * The crank cycle drives everything else: the delay sets how many frames
       * are trimmed and how far the other side of the body is shifted, so an
       * error of a single frame here moves every reconstructed marker. Checking
       * the peak indices as well as the delay separates "found the wrong peaks"
       * from "averaged them wrongly".
       */
      it('measures the same crank cycle as the reference', () => {
        expect(model.peaks).toEqual(fixture.scalars.peakLocs);
        expect(model.delay).toBe(fixture.scalars.delay);
        expect(model.time.length).toBe(fixture.scalars.nSamples);
        expect(model.time.length).toBe(fixture.scalars.nResampled - fixture.scalars.delay);
      });

      it('reports a plausible pedalling cadence', () => {
        expect(model.cadence).toBeGreaterThan(50);
        expect(model.cadence).toBeLessThan(130);
      });

      for (const key of Object.keys(fixture.samples.markers) as SideMarkerName[]) {
        it(`matches the reference ${key} marker at every sampled frame`, () => {
          const expected = fixture.samples.markers[key];
          const track = bySideKey(model, key);
          expect(expected.length).toBe(Math.ceil(model.time.length / fixture.stride));

          expected.forEach((row, i) => {
            const k = i * fixture.stride;
            AXES.forEach((axis, a) => {
              expect(track[axis][k]).toBeCloseTo(row[a] ?? NaN, FIXTURE_PRECISION);
            });
          });
        });
      }

      // As in M4: the sampled frames above check one frame in ten, these cover
      // the nine in between.
      for (const key of Object.keys(fixture.stats.markers) as SideMarkerName[]) {
        it(`matches the reference ${key} statistics over the full series`, () => {
          const expected = fixture.stats.markers[key];
          const got = summarise(bySideKey(model, key));
          expect(got.n).toBe(expected.n);
          for (const stat of ['mean', 'min', 'max'] as const) {
            AXES.forEach((_, a) => {
              expect(got[stat][a]).toBeCloseTo(expected[stat][a] ?? NaN, FIXTURE_PRECISION);
            });
          }
        });
      }

      for (const key of Object.keys(VIRTUAL) as VirtualName[]) {
        it(`matches the reference ${key} virtual marker at every sampled frame`, () => {
          const expected = fixture.samples.virtual[key];
          const track = VIRTUAL[key](model);
          expected.forEach((row, i) => {
            const k = i * fixture.stride;
            AXES.forEach((axis, a) => {
              expect(track[axis][k]).toBeCloseTo(row[a] ?? NaN, FIXTURE_PRECISION);
            });
          });
        });
      }

      /*
       * Trunk length is the correction that mattered most: the MATLAB original
       * understated it by about 20%, which moved 40% of body mass. Checking the
       * full-series statistics rather than a sample is the point here.
       */
      it('matches the reference trunk length', () => {
        const expected = fixture.stats.trunkLength;
        const got = summariseScalar(model.trunkLength);
        expect(got.n).toBe(expected.n);
        expect(got.mean).toBeCloseTo(expected.mean, FIXTURE_PRECISION);
        expect(got.min).toBeCloseTo(expected.min, FIXTURE_PRECISION);
        expect(got.max).toBeCloseTo(expected.max, FIXTURE_PRECISION);
      });
    });
  }
});

describe('buildBodyModel — reconstructing the unseen side', () => {
  const entry = fixtureIndex()[0];
  if (entry === undefined) throw new Error('no fixtures');
  const fixture = loadFixture(entry.name);
  const model = build(fixture);
  const params = resolveParams(fixture.params);

  const measured = model.measuredSide === 'R' ? model.right : model.left;
  const reconstructed = model.measuredSide === 'R' ? model.left : model.right;

  // The stage this one was built from, for checking what came from where.
  const pose = parsePose(loadPoseSource(fixture.source));
  const rs = resample(pose, { rate: fixture.params.rate, method: fixture.params.resampleMethod });
  const forward = pose.forward[0];

  /*
   * The reconstruction is a lateral reflection, so the two sides must sit a
   * body's breadth apart across the bike — hips at bi-iliac breadth, shoulders
   * at biacromial breadth. This is the assumption stated as an assertion.
   */
  it('places the reconstructed hips and shoulders a body breadth across', () => {
    for (let i = 0; i < model.time.length; i += 1) {
      expect(Math.abs(measured.hp.z[i]! - reconstructed.hp.z[i]!)).toBeCloseTo(params.hpWidth, 9);
      expect(Math.abs(measured.sh.z[i]! - reconstructed.sh.z[i]!)).toBeCloseTo(params.shWidth, 9);
    }
  });

  it('puts the trunk midline half a shoulder width in from the measured side', () => {
    for (let i = 0; i < model.time.length; i += 1) {
      const midline = (measured.sh.z[i]! + reconstructed.sh.z[i]!) / 2;
      expect(model.head.z[i]).toBeCloseTo(midline, 9);
      expect(model.midTrunk.z[i]).toBeCloseTo(midline, 9);
      expect(model.lowerTrunk.z[i]).toBeCloseTo(midline, 9);
      expect(model.midShoulder.z[i]).toBeCloseTo(midline, 9);
    }
  });

  /*
   * The most important limitation to be able to point at. Fore-aft and vertical
   * motion on the reconstructed side is the measured side replayed `delay`
   * samples later — not independent data. Anything a user might read as
   * left-versus-right asymmetry in those two axes is an artefact of the method,
   * which is why the viewer draws that side differently. If this test ever
   * fails, the claim in the UI has stopped being true.
   */
  it('carries no independent information on the reconstructed side', () => {
    for (const marker of MARKERS) {
      for (let i = 0; i < model.time.length; i += 1) {
        // The measured side leads the window by `delay`; the reconstructed side
        // is the same source read from the start of it.
        expect(measured[marker].x[i]).toBeCloseTo(
          rs.markers[marker].x[i + model.delay]! * forward,
          9,
        );
        expect(reconstructed[marker].x[i]).toBeCloseTo(rs.markers[marker].x[i]! * forward, 9);
        expect(reconstructed[marker].y[i]).toBeCloseTo(rs.markers[marker].y[i]!, 9);
      }
    }
  });

  /*
   * The mirroring reads the near side's shoulder and hip and writes the far
   * side's whole limb. Because the two windows are offset reads of one signal,
   * sharing storage instead of copying would let those writes land back in
   * samples still to be read — the mistake the Python reference guards against
   * with an explicit `.copy()`. A corrupted near side would still produce a
   * smooth, plausible-looking trajectory, so it is worth an assertion rather
   * than a comment alone.
   */
  it('leaves the measured side untouched by the mirroring', () => {
    for (const marker of MARKERS) {
      for (let i = 0; i < model.time.length; i += 1) {
        expect(measured[marker].z[i]).toBeCloseTo(
          rs.markers[marker].z[i + model.delay]! * forward,
          9,
        );
      }
    }
  });

  /*
   * The phase-consistency assertion, and the reason this test file is worth
   * reading before touching the mirroring. The reconstructed leg's lateral
   * offset from its hip is the measured leg's offset when the measured leg was
   * at *this* leg's crank phase — source frame `i`, the same frame its fore-aft
   * and vertical coordinates already come from — reflected across the midline.
   *
   * The 2021 MATLAB took that offset at source frame `i + delay` instead: the
   * measured leg's position at the current instant, which is half a revolution
   * out. A knee tracking toward the midline on the downstroke had its
   * reconstructed partner do the same on the upstroke. The second assertion
   * below is what makes this test load-bearing rather than a tautology — it
   * pins that the two really are different, so a regression to the old
   * behaviour fails here instead of passing quietly.
   */
  it('reflects the reconstructed knee at its own crank phase, not the measured one', () => {
    let worst = 0;
    for (let i = 0; i < model.time.length; i += 1) {
      const built = reconstructed.kn.z[i]! - reconstructed.hp.z[i]!;

      // Source frame `i` — the reconstructed leg's own phase.
      const atOwnPhase = -(rs.markers.kn.z[i]! - rs.markers.hp.z[i]!) * forward;
      expect(built).toBeCloseTo(atOwnPhase, 9);

      // Source frame `i + delay` — the measured leg now, half a revolution out.
      const atMeasuredPhase = -(measured.kn.z[i]! - measured.hp.z[i]!);
      worst = Math.max(worst, Math.abs(built - atMeasuredPhase));
    }
    expect(worst).toBeGreaterThan(10);
  });

  /*
   * The pelvis and thorax are single rigid bodies, so they have no near and far
   * phase to choose between: the far hip sits across from the near hip at the
   * current instant. Only limb offsets are phase-dependent. Getting this the
   * other way round would swing the whole trunk — over 40% of body mass — from
   * side to side once per revolution.
   */
  it('places the reconstructed pelvis and thorax at the current instant', () => {
    let phaseDifference = 0;
    for (let i = 0; i < model.time.length; i += 1) {
      // Derived from the measured landmark now — source frame `i + delay`.
      const now = rs.markers.hp.z[i + model.delay]!;
      expect(reconstructed.hp.z[i]).toBeCloseTo((now - params.hpWidth) * forward, 9);
      expect(reconstructed.sh.z[i]).toBeCloseTo(
        (rs.markers.sh.z[i + model.delay]! - params.shWidth) * forward,
        9,
      );
      phaseDifference = Math.max(phaseDifference, Math.abs(now - rs.markers.hp.z[i]!));
    }
    // Not a tautology: the two windows genuinely disagree about where the hip is.
    expect(phaseDifference).toBeGreaterThan(1);
  });
});

describe('buildBodyModel — parameters', () => {
  const entry = fixtureIndex()[0];
  if (entry === undefined) throw new Error('no fixtures');
  const fixture = loadFixture(entry.name);
  const pose = parsePose(loadPoseSource(fixture.source));
  const rs = resample(pose, { rate: fixture.params.rate, method: fixture.params.resampleMethod });

  it('fills in defaults from the tables for that sex', () => {
    expect(resolveParams()).toEqual({
      sex: 'male',
      mass: 78.05,
      sacralAngle: 54.0,
      headTilt: 0,
      shWidth: 411.0,
      hpWidth: 296.0,
      shoeMass: 1.0,
    });
    expect(resolveParams({ sex: 'female' }).shWidth).toBe(367.0);
    expect(resolveParams({ sex: 'female', shWidth: 380 }).shWidth).toBe(380);
  });

  it('rejects a sex with no table behind it', () => {
    expect(() => resolveParams({ sex: 'other' as unknown as 'male' })).toThrow(/must be 'male'/);
  });

  /*
   * Wiring checks. Each of these parameters is exposed in the UI, and a
   * parameter that silently does nothing is worse than one that is missing —
   * the user believes they have accounted for something they have not.
   */
  it('moves the trunk when the sacral angle changes', () => {
    const flat = buildBodyModel(pose, rs, resolveParams({ sacralAngle: 30 }));
    const steep = buildBodyModel(pose, rs, resolveParams({ sacralAngle: 70 }));
    expect(flat.lowerTrunk.y[0]).not.toBeCloseTo(steep.lowerTrunk.y[0]!, 3);
    // A steeper sacrum drops the lower trunk further below the hip. Up is -y.
    expect(steep.lowerTrunk.y[0]!).toBeLessThan(flat.lowerTrunk.y[0]!);
  });

  /*
   * The head is eight percent of body mass placed by a regression fitted from
   * video of other people, and it is the one segment with no marker anywhere
   * near it. The offset has to reach the geometry or the slider is a placebo —
   * and it has to leave the *shape* of the fit alone, because the part that is
   * real is the head coming up as the trunk does.
   */
  it('tucks the head forward when the pitch offset is raised', () => {
    const level = buildBodyModel(pose, rs, resolveParams({ headTilt: 0 }));
    const tucked = buildBodyModel(pose, rs, resolveParams({ headTilt: 15 }));
    const lifted = buildBodyModel(pose, rs, resolveParams({ headTilt: -15 }));
    /*
     * Forward is +x once the model is in its own coordinates, whichever way the
     * file faced. That normalisation is the reason the offset carries a sign
     * correction; this is the assertion that would have caught its absence.
     */
    expect(tucked.head.x[0]!).toBeGreaterThan(level.head.x[0]!);
    expect(lifted.head.x[0]!).toBeLessThan(level.head.x[0]!);
  });

  it('offsets the fitted head angle rather than replacing it', () => {
    const level = buildBodyModel(pose, rs, resolveParams({ headTilt: 0 }));
    const tucked = buildBodyModel(pose, rs, resolveParams({ headTilt: 10 }));
    // A rotation about the shoulder: the neck does not get longer.
    const reach = (m: BodyModel, i: number) => {
      const sh = m.measuredSide === 'R' ? m.right.sh : m.left.sh;
      return Math.hypot(m.head.x[i]! - sh.x[i]!, m.head.y[i]! - sh.y[i]!);
    };
    // The head still tracks the trunk, so the two differ by a constant angle
    // rather than by an amount that wanders over the capture.
    const angleAt = (m: BodyModel, i: number) => {
      const sh = m.measuredSide === 'R' ? m.right.sh : m.left.sh;
      return Math.atan2(m.head.y[i]! - sh.y[i]!, m.head.x[i]! - sh.x[i]!);
    };
    const first = angleAt(tucked, 0) - angleAt(level, 0);
    for (const i of [10, 100, 300]) {
      expect(reach(tucked, i)).toBeCloseTo(reach(level, i), 9);
      expect(angleAt(tucked, i) - angleAt(level, i)).toBeCloseTo(first, 9);
    }
  });

  it('widens the body when the breadths change', () => {
    const narrow = buildBodyModel(pose, rs, resolveParams({ hpWidth: 200 }));
    const wide = buildBodyModel(pose, rs, resolveParams({ hpWidth: 400 }));
    const spread = (m: BodyModel): number => Math.abs(m.left.hp.z[0]! - m.right.hp.z[0]!);
    expect(spread(narrow)).toBeCloseTo(200, 9);
    expect(spread(wide)).toBeCloseTo(400, 9);
  });

  it('leaves trunk length independent of the anthropometric tables', () => {
    // Trunk length is measured from the markers, not looked up, so the sex
    // table must not change it — only the fractions it is divided into.
    const male = buildBodyModel(pose, rs, resolveParams({ sex: 'male' }));
    const female = buildBodyModel(pose, rs, resolveParams({ sex: 'female' }));
    expect(Array.from(female.trunkLength)).toEqual(Array.from(male.trunkLength));
    expect(female.lowerTrunk.y[0]).not.toBeCloseTo(male.lowerTrunk.y[0]!, 6);
  });
});
