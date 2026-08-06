import { describe, expect, it } from 'vitest';
import { analyse } from '../model/analyse.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { detentsFor, project } from './projection.ts';
import { polyline, prepareScene, projectScene } from './scene.ts';

const DETENTS = detentsFor('left');
const sagittal = DETENTS[0]!.camera;
const frontal = DETENTS[1]!.camera;

describe('prepareScene', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const analysis = analyse(loadPoseSource(fixture.source), {
        ...fixture.params,
        method: fixture.params.resampleMethod,
      });
      const source = prepareScene(analysis);

      it('draws all sixteen segments', () => {
        expect(source.bones).toHaveLength(16);
      });

      /*
       * The classification that the whole visual language rests on: eight limb
       * segments were seen by the camera, eight are the phase-shifted mirror of
       * those, and four carry no markers at all. If this ever came out wrong the
       * viewer would be presenting inference as measurement, which is the one
       * thing it exists not to do.
       */
      it('separates what was measured from what was inferred', () => {
        const counts = { measured: 0, reconstructed: 0, inferred: 0 };
        for (const bone of source.bones) counts[bone.kind] += 1;
        expect(counts).toEqual({ measured: 6, reconstructed: 6, inferred: 4 });
      });

      it('marks the measured limbs as the side the camera saw', () => {
        for (const bone of source.bones) {
          if (bone.kind === 'measured') expect(bone.side).toBe(source.measuredSide);
          if (bone.kind === 'reconstructed') expect(bone.side).not.toBe(source.measuredSide);
          if (bone.kind === 'inferred') expect(bone.side).toBe('centre');
        }
      });

      it('frames a box containing the rider, the cranks and the bottom bracket', () => {
        const { bounds, bottomBracket, com } = source;
        expect(bottomBracket.x).toBeGreaterThanOrEqual(bounds.min.x);
        expect(bottomBracket.x).toBeLessThanOrEqual(bounds.max.x);
        expect(bottomBracket.y).toBeGreaterThanOrEqual(bounds.min.y);
        expect(bottomBracket.y).toBeLessThanOrEqual(bounds.max.y);
        for (let i = 0; i < com.x.length; i += 1) {
          expect(com.x[i]).toBeGreaterThanOrEqual(bounds.min.x);
          expect(com.x[i]).toBeLessThanOrEqual(bounds.max.x);
        }
      });

      /*
       * A sanity check on the whole pipeline, expressed in a unit anyone can
       * argue with: the box around a seated cyclist and their cranks should be
       * something like a metre in each direction, not ten metres or ten
       * centimetres. A units error anywhere upstream lands here.
       */
      it('produces a rider-sized scene', () => {
        const { bounds } = source;
        for (const axis of ['x', 'y', 'z'] as const) {
          const extent = bounds.max[axis] - bounds.min[axis];
          expect(extent).toBeGreaterThan(100);
          expect(extent).toBeLessThan(2500);
        }
      });

      /*
       * `model.left` unconditionally, which this test asserted for two
       * milestones, is the measured foot only on a left-side capture. On a
       * right-side one it hung the crank circle off the reconstructed leg. The
       * test named the right property and checked the wrong side of the rider,
       * which is a good reminder that a passing assertion is only as good as
       * the noun in it.
       */
      it('gives the spindle the measured foot lateral position', () => {
        const measured = analysis.model.measuredSide === 'L' ? 'left' : 'right';
        expect(Array.from(source.spindle.z)).toEqual(Array.from(analysis.model[measured].ft.z));
      });
    });
  }
});

describe('projectScene', () => {
  const entry = fixtureIndex()[0]!;
  const fixture = loadFixture(entry.name);
  const analysis = analyse(loadPoseSource(fixture.source), {
    ...fixture.params,
    method: fixture.params.resampleMethod,
  });
  const source = prepareScene(analysis);

  /*
   * Painter's algorithm. Without a depth sort the reconstructed leg draws over
   * the measured one roughly half the time, decided by nothing more principled
   * than the order the segments are listed in.
   */
  it('orders segments far to near, so nearer parts draw on top', () => {
    for (const camera of [sagittal, frontal, { azimuth: 0.9, elevation: 0.4 }]) {
      const scene = projectScene(source, 120, camera);
      for (let i = 1; i < scene.bones.length; i += 1) {
        expect(scene.bones[i]!.depth).toBeGreaterThanOrEqual(scene.bones[i - 1]!.depth);
      }
    }
  });

  /*
   * In the sagittal view the camera sits on the measured side, so the measured
   * limbs must be the ones nearest. This is the assertion that would catch a
   * sign error putting the camera on the wrong side of the rider â€” which would
   * otherwise look completely plausible.
   */
  it('puts the measured limbs nearest the camera in the sagittal view', () => {
    const scene = projectScene(source, 120, sagittal);
    const depth = (kind: string) => {
      const bones = scene.bones.filter((b) => b.kind === kind);
      return bones.reduce((total, b) => total + b.depth, 0) / bones.length;
    };
    expect(depth('measured')).toBeGreaterThan(depth('inferred'));
    expect(depth('inferred')).toBeGreaterThan(depth('reconstructed'));
  });

  it('projects every segment to finite coordinates', () => {
    const scene = projectScene(source, 0, frontal);
    for (const bone of scene.bones) {
      for (const value of [bone.a.x, bone.a.y, bone.b.x, bone.b.y]) {
        expect(Number.isFinite(value)).toBe(true);
      }
    }
  });

  it('keeps the framing identical from frame to frame', () => {
    const first = projectScene(source, 0, sagittal).viewBox.attr;
    const later = projectScene(source, 300, sagittal).viewBox.attr;
    expect(later).toBe(first);
  });

  it('holds the playhead inside the capture', () => {
    const past = projectScene(source, 99999, sagittal);
    const last = projectScene(source, source.frameCount - 1, sagittal);
    expect(past.com).toEqual(last.com);
    expect(projectScene(source, -20, sagittal).com).toEqual(projectScene(source, 0, sagittal).com);
  });

  /*
   * The trail is the last three quarters of a revolution, so it must grow from
   * the start of the capture and then hold a constant length â€” a trail that
   * kept growing would end up drawing the whole capture and showing nothing.
   */
  it('grows the trail to three quarters of a revolution and then holds it', () => {
    const expected = Math.round(source.halfRevolution * 1.5) + 1;
    expect(projectScene(source, 3, sagittal).comTrail).toHaveLength(4);
    expect(projectScene(source, 400, sagittal).comTrail).toHaveLength(expected);
    expect(projectScene(source, 700, sagittal).comTrail).toHaveLength(expected);
  });

  it('ends the trail at the current position', () => {
    const scene = projectScene(source, 250, sagittal);
    expect(scene.comTrail.at(-1)).toEqual({
      x: scene.com.x,
      y: scene.com.y,
      depth: scene.com.depth,
    });
  });

  it('draws the whole centre-of-mass path and spindle path once per frame', () => {
    const scene = projectScene(source, 10, sagittal);
    expect(scene.comPath).toHaveLength(source.frameCount);
    expect(scene.spindlePath).toHaveLength(source.frameCount);
  });

  /*
   * The crank turns in a plane. Seen along that plane's normal it is a circle
   * of crank length; seen edge on it collapses to a line about twice the crank
   * length across. Both are checked because between them they pin the spindle
   * path's orientation in space, which nothing else in the viewer does.
   */
  it('shows the crank orbit as a circle in sagittal and edge-on in frontal', () => {
    const radius = analysis.bottomBracket.crankLength;
    const side = projectScene(source, 0, sagittal);
    for (const point of side.spindlePath) {
      const r = Math.hypot(point.x - side.bottomBracket.x, point.y - side.bottomBracket.y);
      expect(r).toBeGreaterThan(radius * 0.9);
      expect(r).toBeLessThan(radius * 1.1);
    }

    const front = projectScene(source, 0, frontal);
    const spread =
      Math.max(...front.spindlePath.map((p) => p.x)) -
      Math.min(...front.spindlePath.map((p) => p.x));
    expect(spread).toBeLessThan(radius * 0.5);
  });

  it('places the current spindle position on its own path', () => {
    const frame = 137;
    const scene = projectScene(source, frame, sagittal);
    expect(scene.spindle.x).toBeCloseTo(scene.spindlePath[frame]!.x, 9);
    expect(scene.spindle.y).toBeCloseTo(scene.spindlePath[frame]!.y, 9);
  });

  /*
   * The centre of mass must land in the rider's torso, not down by their knees
   * or out past the handlebars â€” the failure mode of a sign error or a wrong
   * mass table, which would otherwise draw a perfectly smooth dot in a
   * completely wrong place.
   *
   * The band is the shoulder-to-hip span with 50 mm of slack at each end. A
   * seated cyclist's centre of mass sits close to the hip line and crosses it
   * during the stroke, so demanding it stay strictly between the two would be
   * asserting a precision the biomechanics does not have. 50 mm is loose enough
   * to be true of any real rider and tight enough that "somewhere near the
   * knees" still fails.
   */
  it('puts the centre of mass in the torso', () => {
    const camera = sagittal;
    const at = (track: (typeof analysis.model)['midHip'], frame: number) =>
      project({ x: track.x[frame]!, y: track.y[frame]!, z: track.z[frame]! }, camera);

    for (const frame of [0, 200, 500]) {
      const scene = projectScene(source, frame, camera);
      const shoulder = at(analysis.model.midShoulder, frame);
      const hip = at(analysis.model.midHip, frame);
      expect(scene.com.y).toBeGreaterThan(shoulder.y - 50);
      expect(scene.com.y).toBeLessThan(hip.y + 50);
      // And it must be nearer the trunk than the span is long, horizontally.
      const span = Math.hypot(shoulder.x - hip.x, shoulder.y - hip.y);
      expect(Math.abs(scene.com.x - (shoulder.x + hip.x) / 2)).toBeLessThan(span);
    }
  });
});

describe('polyline', () => {
  it('writes an SVG path through the points', () => {
    expect(
      polyline([
        { x: 1, y: 2 },
        { x: 3, y: 4 },
      ]),
    ).toBe('M 1 2 L 3 4');
  });

  it('writes nothing for no points', () => {
    expect(polyline([])).toBe('');
  });
});
