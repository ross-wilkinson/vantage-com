import { describe, expect, it } from 'vitest';
import { analyse } from '../model/analyse.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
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
     * The frontal detent does not follow the capture side, because the front of
     * a bicycle is not a matter of opinion. Viewed from there the rider's left
     * falls on the viewer's right, exactly as it does when you stand in front
     * of a person.
     */
    it('takes the frontal view from in front, with the rider mirrored as a person is', () => {
      const camera = cameraFor(side, FRONTAL);
      expect(project(FORWARD, camera).depth).toBeGreaterThan(0);
      expect(project(RIDERS_LEFT, camera).x).toBeGreaterThan(0);
    });

    it('takes the top view from above', () => {
      expect(project(UP, cameraFor(side, TOP)).depth).toBeGreaterThan(0);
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

  it('draws the rider facing the way the sagittal view claims', () => {
    const nose = project(FORWARD, detents[SAGITTAL]!.camera).x;
    expect(Math.sign(nose)).toBe(source.measuredSide === 'right' ? 1 : -1);
  });
});
