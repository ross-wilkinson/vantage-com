import { describe, expect, it } from 'vitest';
import { analyse } from '../model/analyse.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { kneeTravel } from './kneeTravel.ts';
import { detentsFor, project, type Camera, type ViewSide } from './projection.ts';
import { prepareScene, projectScene } from './scene.ts';

/**
 * Which way round the rider is drawn.
 *
 * This file exists because of a bug that survived every other test in the
 * project. The geometry was right, the projection was orthonormal and
 * right-handed, the anatomy was labelled correctly — and a drive-side capture
 * was still shown from the non-drive side, with the bike pointing backwards
 * and the measured limb hidden behind the reconstructed one invented from it.
 *
 * Nothing caught it because every check was internal. The projection was tested
 * for consistency with itself, and it was perfectly consistent. What was
 * missing was a test that knew something about bicycles.
 *
 * So these assertions are anchored outside the code. Model coordinates are
 * `+x` forward, `-y` up, `+z` the rider's left, and those facts are used to ask
 * questions with answers that come from the world: does the bike point the way
 * the rider is facing, is the camera where the camera stood, does a crank turn
 * the way a crank turns.
 */

const SAGITTAL = 0;
const FRONTAL = 1;
const TOP = 2;

/** A metre along each model axis, so a projection can be read as a direction. */
const FORWARD = { x: 1000, y: 0, z: 0 };
const UP = { x: 0, y: -1000, z: 0 };
const RIDERS_LEFT = { x: 0, y: 0, z: 1000 };
const RIDERS_RIGHT = { x: 0, y: 0, z: -1000 };

const cameraFor = (side: ViewSide, index: number): Camera => detentsFor(side)[index]!.camera;

describe('where the camera stands', () => {
  describe.each(['left', 'right'] as const)('a capture filmed from the %s', (side) => {
    it('shows the sagittal view from the side the camera was on', () => {
      const camera = cameraFor(side, SAGITTAL);
      const toward = project(RIDERS_LEFT, camera).depth;
      // Depth grows toward the camera, so the rider's left is nearest only when
      // the camera is on it. This is what puts the measured limb in front.
      if (side === 'left') expect(toward).toBeGreaterThan(0);
      else expect(toward).toBeLessThan(0);
    });

    /*
     * Stand on someone's right and they face your right; stand on their left
     * and they face your left. It is the single most visible property of the
     * whole viewer and the one that was wrong.
     */
    it('points the bicycle the way a viewer on that side would see it', () => {
      const screenX = project(FORWARD, cameraFor(side, SAGITTAL)).x;
      if (side === 'right') expect(screenX).toBeGreaterThan(0);
      else expect(screenX).toBeLessThan(0);
    });

    it('keeps the sky at the top in every plane', () => {
      for (const index of [SAGITTAL, FRONTAL, TOP]) {
        // Screen y grows downward, so up must project negative.
        expect(project(UP, cameraFor(side, index)).y).toBeLessThan(0);
      }
    });

    /*
     * The frontal detent does not follow the capture side, whichever way that
     * makes the screen come out. Frontal plane knee tracking is read from in
     * front of the rider and the bike — that is where a fitter stands — and a
     * view taken from behind would be misnamed however carefully captioned.
     *
     * This assertion was briefly relaxed to keep the measured limb on the
     * viewer's right in every view, which put a drive-side capture's "frontal"
     * camera behind the rider. Tidier, and wrong. It is pinned here so it
     * cannot happen again by accident.
     */
    it('takes the frontal view from in front, on both capture sides', () => {
      expect(project(FORWARD, cameraFor(side, FRONTAL)).depth).toBeGreaterThan(0);
    });

    /* A frontal view looks along the fore-aft axis, so travel has no screen
       extent at all — that is what makes it the frontal *plane* rather than a
       three-quarter view of one. */
    it('looks straight along the direction of travel in the frontal view', () => {
      expect(Math.abs(project(FORWARD, cameraFor(side, FRONTAL)).x)).toBeLessThan(1e-9);
    });

    /*
     * And it mirrors the rider the way standing in front of a person does:
     * their left hand is on your right. So a drive-side capture shows its
     * measured limb on the viewer's left, which is correct rather than
     * inconsistent.
     */
    it('mirrors the rider in the frontal view, as meeting someone does', () => {
      const camera = cameraFor(side, FRONTAL);
      expect(project(RIDERS_LEFT, camera).x).toBeGreaterThan(project(RIDERS_RIGHT, camera).x);
    });

    it('takes the top view from above', () => {
      expect(project(UP, cameraFor(side, TOP)).depth).toBeGreaterThan(0);
    });

    /*
     * And the same anchor from overhead. Elevating from the sagittal view rolls
     * the near side of the rider — the filmed one — down to the bottom of the
     * frame, so that is where it stays.
     */
    it('keeps the measured side at the bottom of the frame in the top view', () => {
      const camera = cameraFor(side, TOP);
      const measured = side === 'left' ? RIDERS_LEFT : RIDERS_RIGHT;
      const other = side === 'left' ? RIDERS_RIGHT : RIDERS_LEFT;
      // Screen y grows downward, so "at the bottom" is the larger y.
      expect(project(measured, camera).y).toBeGreaterThan(project(other, camera).y);
    });

    /*
     * Looking down must not reverse the direction of travel. Two views of the
     * same rider that disagree about which way the bike points are worse than
     * either alone, because nothing on screen says which one to believe.
     */
    it('agrees with the sagittal view about which way is forward', () => {
      const sagittal = project(FORWARD, cameraFor(side, SAGITTAL)).x;
      const top = project(FORWARD, cameraFor(side, TOP)).x;
      expect(Math.sign(sagittal)).toBe(Math.sign(top));
    });
  });
});

describe.each(fixtureIndex())('$name, drawn', (entry) => {
  const analysis = analyse(loadPoseSource(loadFixture(entry.name).source));
  const source = prepareScene(analysis);
  const detents = detentsFor(source.measuredSide === 'right' ? 'right' : 'left');
  const scene = projectScene(source, 0, detents[SAGITTAL]!.camera);

  /*
   * The measured limb is the only thing on screen that is data. Drawing it
   * behind the limb that was synthesised from it — which is what a camera on
   * the wrong side does — inverts the whole point of the viewer.
   */
  it('puts the limb that was actually measured in front', () => {
    const depth = (kind: string) => {
      const bones = scene.bones.filter((bone) => bone.kind === kind);
      return bones.reduce((total, bone) => total + bone.depth, 0) / bones.length;
    };
    expect(depth('measured')).toBeGreaterThan(depth('reconstructed'));
  });

  /*
   * The bottom bracket is behind the rider's hands and in front of nothing much,
   * but the crank spindle sweeps a circle whose sense is fixed by physics: seen
   * from the drive side a chainring turns clockwise. Screen y grows downward, so
   * a clockwise loop encloses positive area.
   */
  it('turns the cranks the way cranks turn, seen from this side', () => {
    const path = scene.spindlePath;
    let area = 0;
    for (let i = 0; i + 1 < path.length; i += 1) {
      area += path[i]!.x * path[i + 1]!.y - path[i + 1]!.x * path[i]!.y;
    }
    const clockwise = area > 0;
    expect(clockwise).toBe(source.measuredSide === 'right');
  });

  /*
   * The crank circle is the most legible thing in the picture, so it is what a
   * reader uses to decide which leg they are looking at. Hanging it off the
   * reconstructed foot — which is what taking the left foot unconditionally
   * did — puts the strongest cue in the drawing on the limb that is inference.
   * Invisible in the sagittal view, where lateral position is depth, and plainly
   * wrong the moment the camera moves.
   */
  it('hangs the pedal path off the limb that was measured', () => {
    const near = source.measuredSide === 'left' ? analysis.model.left : analysis.model.right;
    const far = source.measuredSide === 'left' ? analysis.model.right : analysis.model.left;
    const meanZ = (track: { z: Float64Array }) =>
      track.z.reduce((total, value) => total + value, 0) / track.z.length;
    expect(Math.abs(meanZ(source.spindle) - meanZ(near.ft))).toBeLessThan(
      Math.abs(meanZ(source.spindle) - meanZ(far.ft)),
    );
  });

  it('draws the rider facing the way the sagittal view claims', () => {
    const nose = project(FORWARD, detents[SAGITTAL]!.camera).x;
    expect(Math.sign(nose)).toBe(source.measuredSide === 'right' ? 1 : -1);
  });

  /*
   * The knee panel and the rider's frontal view are two pictures of one plane,
   * shown at the same time on the same screen. A reader compares them without
   * being asked to, so they have to move the same way — and they did not: the
   * panel normalised its horizontal axis to "away from the body midline", which
   * matches the frontal view on a non-drive-side capture and mirrors it on a
   * drive-side one.
   *
   * Nothing internal could see it. Both pictures were self-consistent, the
   * excursion in millimetres was right either way, and the flip only exists in
   * the relationship between two components that never call each other. It was
   * found by looking at the screen.
   *
   * So the assertion is the relationship itself: multiply the panel's value by
   * the frontal view's screen offset, frame by frame, and sum. Agreement makes
   * every term positive. A mirrored axis makes every term negative — there is
   * no way to be half right.
   */
  it('moves the knee the same way in the panel as in the frontal view', () => {
    const travel = kneeTravel(analysis);
    const camera = detents[FRONTAL]!.camera;
    const knee = analysis.model[travel.side].kn;
    const hip = analysis.model.midHip;

    let agreement = 0;
    for (let i = 0; i < travel.lateral.length; i += 1) {
      const at = (track: { x: Float64Array; y: Float64Array; z: Float64Array }) =>
        project({ x: track.x[i]!, y: track.y[i]!, z: track.z[i]! }, camera).x;
      agreement += travel.lateral[i]! * (at(knee) - at(hip));
    }
    expect(agreement).toBeGreaterThan(0);
  });

  /* And the same for the vertical axis, which shares the frame with it. */
  it('puts the knee below the hip in the panel and in the frontal view', () => {
    const travel = kneeTravel(analysis);
    const camera = detents[FRONTAL]!.camera;
    const at = (track: { x: Float64Array; y: Float64Array; z: Float64Array }, i: number) =>
      project({ x: track.x[i]!, y: track.y[i]!, z: track.z[i]! }, camera).y;

    for (let i = 0; i < travel.height.length; i += 1) {
      // Screen y grows downward, so below the hip is the larger y.
      expect(at(analysis.model[travel.side].kn, i)).toBeGreaterThan(at(analysis.model.midHip, i));
      expect(travel.height[i]).toBeLessThan(0);
    }
  });
});
