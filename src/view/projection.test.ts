import { describe, expect, it } from 'vitest';
import type { Trajectory3 } from '../model/types.ts';
import {
  angleDelta,
  basis,
  boundsOf,
  clampElevation,
  detentsFor,
  DETENT_SNAP,
  detentDistance,
  frameAt,
  nearestDetent,
  project,
  snapCamera,
  viewBox,
  type Camera,
  type Vec3,
} from './projection.ts';

const DETENTS = detentsFor('left');

const cross = (a: Vec3, b: Vec3): Vec3 => ({
  x: a.y * b.z - a.z * b.y,
  y: a.z * b.x - a.x * b.z,
  z: a.x * b.y - a.y * b.x,
});
const dot = (a: Vec3, b: Vec3): number => a.x * b.x + a.y * b.y + a.z * b.z;
const length = (a: Vec3): number => Math.sqrt(dot(a, a));

/** A spread of cameras, including the detents and a set of awkward angles. */
const CAMERAS: Camera[] = [
  ...DETENTS.map((d) => d.camera),
  { azimuth: 0.7, elevation: 0.3 },
  { azimuth: -2.1, elevation: -0.9 },
  { azimuth: 3.9, elevation: 1.5 },
  { azimuth: -0.4, elevation: 0 },
];

describe('the camera basis', () => {
  /*
   * The three axes must be unit length and mutually perpendicular. If they are
   * not, the projection stretches or shears the picture by an amount that
   * depends on direction â€” and a view that silently scales one axis is a view
   * you cannot measure anything on.
   */
  it('is orthonormal at every angle', () => {
    for (const camera of CAMERAS) {
      const { right, up, toward } = basis(camera);
      expect(length(right)).toBeCloseTo(1, 12);
      expect(length(up)).toBeCloseTo(1, 12);
      expect(length(toward)).toBeCloseTo(1, 12);
      expect(dot(right, up)).toBeCloseTo(0, 12);
      expect(dot(right, toward)).toBeCloseTo(0, 12);
      expect(dot(up, toward)).toBeCloseTo(0, 12);
    }
  });

  /*
   * Handedness. `right Ã— up = toward` means the picture is a rotation of the
   * scene; the other sign means it is a rotation *and a reflection*, which
   * swaps the rider's left and right. On a near-symmetric subject that looks
   * completely normal, so nothing but this assertion would catch it.
   */
  it('is right-handed, so the view is never mirrored', () => {
    for (const camera of CAMERAS) {
      const { right, up, toward } = basis(camera);
      const handed = cross(right, up);
      expect(handed.x).toBeCloseTo(toward.x, 12);
      expect(handed.y).toBeCloseTo(toward.y, 12);
      expect(handed.z).toBeCloseTo(toward.z, 12);
    }
  });

  it('keeps the horizon level at every angle', () => {
    for (const camera of CAMERAS) {
      expect(basis(camera).right.y).toBeCloseTo(0, 12);
    }
  });
});

describe('project', () => {
  /*
   * The defining property of an orthographic projection, and the reason it is
   * used here: moving a point toward or away from the camera must not change
   * where it lands on screen. A perspective projection would move it, which is
   * how a picture becomes an illustration rather than a measurement.
   */
  it('does not move a point on screen when it moves in depth', () => {
    for (const camera of CAMERAS) {
      const { toward } = basis(camera);
      const point: Vec3 = { x: 120, y: -900, z: 40 };
      const shifted: Vec3 = {
        x: point.x + toward.x * 250,
        y: point.y + toward.y * 250,
        z: point.z + toward.z * 250,
      };
      const a = project(point, camera);
      const b = project(shifted, camera);
      expect(b.x).toBeCloseTo(a.x, 9);
      expect(b.y).toBeCloseTo(a.y, 9);
      // It must, however, register as nearer the camera.
      expect(b.depth - a.depth).toBeCloseTo(250, 9);
    }
  });

  /*
   * Equal lengths must draw equal, at any depth and in any direction within the
   * screen plane. This is what lets a fitter read a distance off the picture.
   */
  it('preserves lengths that lie in the screen plane', () => {
    for (const camera of CAMERAS) {
      const { right, up } = basis(camera);
      const origin: Vec3 = { x: 10, y: -800, z: -30 };
      for (const [dx, dy] of [
        [1, 0],
        [0, 1],
        [0.6, -0.8],
      ] as const) {
        const far: Vec3 = {
          x: origin.x + (right.x * dx + up.x * dy) * 100,
          y: origin.y + (right.y * dx + up.y * dy) * 100,
          z: origin.z + (right.z * dx + up.z * dy) * 100,
        };
        const a = project(origin, camera);
        const b = project(far, camera);
        expect(Math.hypot(b.x - a.x, b.y - a.y)).toBeCloseTo(100, 9);
      }
    }
  });

  it('puts screen y downward, so higher points draw higher up', () => {
    // Model "up" is negative y, so this point is 500 mm above the other.
    const high = project({ x: 0, y: -1500, z: 0 }, { azimuth: 0, elevation: 0 });
    const low = project({ x: 0, y: -1000, z: 0 }, { azimuth: 0, elevation: 0 });
    expect(high.y).toBeLessThan(low.y);
  });

  /*
   * The three detents, checked as the pictures they claim to be rather than as
   * matrices. Each of these is a statement a user could contradict by looking
   * at the screen.
   */
  describe('at the detents', () => {
    const sagittal = DETENTS[0]!.camera;
    const frontal = DETENTS[1]!.camera;
    const transverse = DETENTS[2]!.camera;

    it('sagittal: the bike points screen-left and the measured side is nearest', () => {
      const rear = project({ x: 0, y: -900, z: 0 }, sagittal);
      const front = project({ x: 400, y: -900, z: 0 }, sagittal);
      expect(front.x).toBeLessThan(rear.x);

      // Left-side view coordinates: the measured side sits at larger z.
      const near = project({ x: 0, y: -900, z: 100 }, sagittal);
      const far = project({ x: 0, y: -900, z: -100 }, sagittal);
      expect(near.depth).toBeGreaterThan(far.depth);
    });

    it('frontal: the camera is in front, so the rider left appears screen-right', () => {
      const left = project({ x: 0, y: -900, z: 150 }, frontal);
      const right = project({ x: 0, y: -900, z: -150 }, frontal);
      expect(left.x).toBeGreaterThan(right.x);

      // In front of the bike, looking back: the front of the bike is nearest.
      expect(project({ x: 400, y: -900, z: 0 }, frontal).depth).toBeGreaterThan(
        project({ x: 0, y: -900, z: 0 }, frontal).depth,
      );
    });

    it('transverse: looking down, so the head draws over the feet', () => {
      const head = project({ x: 0, y: -1500, z: 0 }, transverse);
      const foot = project({ x: 0, y: -300, z: 0 }, transverse);
      expect(head.depth).toBeGreaterThan(foot.depth);
      // Fore-aft still runs left-right, matching the sagittal view beside it.
      expect(project({ x: 400, y: -900, z: 0 }, transverse).x).toBeLessThan(
        project({ x: 0, y: -900, z: 0 }, transverse).x,
      );
    });

    it('keeps vertical on screen in both level views', () => {
      for (const camera of [sagittal, frontal]) {
        const high = project({ x: 30, y: -1500, z: 20 }, camera);
        const low = project({ x: 30, y: -1000, z: 20 }, camera);
        expect(high.y).toBeLessThan(low.y);
        expect(high.x).toBeCloseTo(low.x, 9);
      }
    });
  });
});

describe('boundsOf', () => {
  const track = (x: number[], y: number[], z: number[]): Trajectory3 => ({
    x: Float64Array.from(x),
    y: Float64Array.from(y),
    z: Float64Array.from(z),
  });

  it('contains every point of every trajectory', () => {
    const bounds = boundsOf([track([1, 5], [-9, -2], [3, 3]), track([-4, 0], [-1, -7], [8, -2])]);
    expect(bounds.min).toEqual({ x: -4, y: -9, z: -2 });
    expect(bounds.max).toEqual({ x: 5, y: -1, z: 8 });
  });

  it('refuses to frame nothing', () => {
    expect(() => boundsOf([])).toThrow(RangeError);
  });
});

describe('viewBox', () => {
  const bounds = { min: { x: -100, y: -1600, z: -200 }, max: { x: 500, y: -100, z: 200 } };

  /*
   * The framing must hold every corner of the model box at every camera angle.
   * Because the projection is linear, checking the corners is sufficient â€” but
   * the point of the test is that no interior point can escape either, so it
   * samples the interior as well.
   */
  it('contains the whole capture at every angle', () => {
    for (const camera of CAMERAS) {
      const box = viewBox(bounds, camera);
      for (let i = 0; i <= 4; i += 1) {
        for (let j = 0; j <= 4; j += 1) {
          for (let k = 0; k <= 4; k += 1) {
            const p = project(
              {
                x: bounds.min.x + ((bounds.max.x - bounds.min.x) * i) / 4,
                y: bounds.min.y + ((bounds.max.y - bounds.min.y) * j) / 4,
                z: bounds.min.z + ((bounds.max.z - bounds.min.z) * k) / 4,
              },
              camera,
            );
            expect(p.x).toBeGreaterThanOrEqual(box.x);
            expect(p.x).toBeLessThanOrEqual(box.x + box.width);
            expect(p.y).toBeGreaterThanOrEqual(box.y);
            expect(p.y).toBeLessThanOrEqual(box.y + box.height);
          }
        }
      }
    }
  });

  /*
   * The framing depends only on the capture and the camera â€” never on which
   * frame is showing. A view that retightened around the current pose would
   * make a pedalling rider appear to grow and shrink, and no movement could be
   * judged against a frame of reference that is itself moving.
   */
  it('is the same for every frame of a capture', () => {
    const camera = { azimuth: 0.4, elevation: 0.2 };
    expect(viewBox(bounds, camera).attr).toBe(viewBox(bounds, camera).attr);
  });

  it('never produces a degenerate box, even for a motionless point', () => {
    const flat = { min: { x: 5, y: -900, z: 2 }, max: { x: 5, y: -900, z: 2 } };
    for (const camera of CAMERAS) {
      const box = viewBox(flat, camera);
      expect(box.width).toBeGreaterThan(0);
      expect(box.height).toBeGreaterThan(0);
      expect(box.attr).not.toMatch(/NaN/);
    }
  });

  it('formats an SVG viewBox attribute', () => {
    const box = viewBox(bounds, DETENTS[0]!.camera, 0);
    expect(box.attr).toBe(`${box.x} ${box.y} ${box.width} ${box.height}`);
  });
});

describe('angleDelta', () => {
  it('takes the short way round', () => {
    expect(angleDelta(0.1, 0.4)).toBeCloseTo(0.3, 12);
    expect(angleDelta(0.4, 0.1)).toBeCloseTo(-0.3, 12);
    // Just under a full turn apart is a small step, not a nearly-complete one.
    expect(angleDelta(0.1, 0.1 + Math.PI * 2 - 0.2)).toBeCloseTo(-0.2, 12);
    expect(Math.abs(angleDelta(-Math.PI + 0.05, Math.PI - 0.05))).toBeCloseTo(0.1, 12);
  });

  it('never reports more than half a turn', () => {
    for (let a = -10; a < 10; a += 0.37) {
      for (let b = -10; b < 10; b += 0.53) {
        expect(Math.abs(angleDelta(a, b))).toBeLessThanOrEqual(Math.PI + 1e-12);
      }
    }
  });
});

describe('detents', () => {
  it('reports zero distance when the camera is on a detent', () => {
    for (const detent of DETENTS) {
      expect(detentDistance(detent.camera, detent)).toBeCloseTo(0, 12);
      expect(nearestDetent(detent.camera, DETENTS).detent.id).toBe(detent.id);
    }
  });

  it('is unmoved by describing the same camera a full turn round', () => {
    const spun = { azimuth: Math.PI * 2, elevation: 0 };
    expect(nearestDetent(spun, DETENTS).detent.id).toBe('sagittal');
    expect(nearestDetent(spun, DETENTS).distance).toBeCloseTo(0, 12);
  });

  it('snaps a camera that is close to a plane', () => {
    const nudged = { azimuth: DETENT_SNAP * 0.8, elevation: 0 };
    expect(snapCamera(nudged, DETENTS).azimuth).toBe(0);
  });

  /*
   * The label under the view names an anatomical plane. If a camera five
   * degrees off frontal were snapped and labelled "Frontal", the picture would
   * be claiming a measurement it is not making. Outside the threshold the
   * camera must be left exactly where the user put it.
   */
  it('leaves a camera alone when it is not in a plane', () => {
    const off = { azimuth: DETENT_SNAP * 1.5, elevation: 0.3 };
    expect(snapCamera(off, DETENTS)).toEqual(off);
  });

  it('holds the camera between straight down and straight up', () => {
    expect(clampElevation(3)).toBeCloseTo(Math.PI / 2, 12);
    expect(clampElevation(-3)).toBeCloseTo(-Math.PI / 2, 12);
    expect(clampElevation(0.3)).toBe(0.3);
  });

  it('gives every detent a distinct camera, label and purpose', () => {
    expect(new Set(DETENTS.map((d) => d.id)).size).toBe(DETENTS.length);
    expect(new Set(DETENTS.map((d) => `${d.camera.azimuth},${d.camera.elevation}`)).size).toBe(
      DETENTS.length,
    );
    for (const detent of DETENTS) {
      expect(detent.label.length).toBeGreaterThan(0);
      expect(detent.reads.length).toBeGreaterThan(0);
      expect(detent.axes).toHaveLength(2);
    }
  });

  /*
   * No detent may be within snapping distance of another, or the camera could
   * land in a plane the user was not aiming at and be labelled as such.
   */
  it('keeps the detents further apart than the snap threshold', () => {
    for (const a of DETENTS) {
      for (const b of DETENTS) {
        if (a.id === b.id) continue;
        expect(detentDistance(a.camera, b)).toBeGreaterThan(DETENT_SNAP * 2);
      }
    }
  });
});

describe('frameAt', () => {
  it('reads one frame out of a trajectory', () => {
    const track: Trajectory3 = {
      x: Float64Array.from([1, 2, 3]),
      y: Float64Array.from([4, 5, 6]),
      z: Float64Array.from([7, 8, 9]),
    };
    expect(frameAt(track, 1)).toEqual({ x: 2, y: 5, z: 8 });
  });
});
