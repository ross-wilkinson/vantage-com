import { describe, expect, it } from 'vitest';
import { analyse } from '../model/analyse.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { kneeTravel } from './kneeTravel.ts';
import { detentsFor, project } from './projection.ts';

/** Index of the frontal plane in a detent set. */
const FRONTAL = 1;

const frameOf = (track: { x: Float64Array; y: Float64Array; z: Float64Array }, i: number) => ({
  x: track.x[i]!,
  y: track.y[i]!,
  z: track.z[i]!,
});

describe('kneeTravel', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const analysis = analyse(loadPoseSource(fixture.source), {
        ...fixture.params,
        method: fixture.params.resampleMethod,
      });
      const travel = kneeTravel(analysis);

      it('reports the side the camera actually saw', () => {
        expect(travel.side).toBe(analysis.model.measuredSide === 'L' ? 'left' : 'right');
      });

      it('has one value per frame', () => {
        expect(travel.lateral).toHaveLength(analysis.model.time.length);
        expect(travel.height).toHaveLength(analysis.model.time.length);
      });

      /*
       * Reads only measured markers. If this ever picked up the reconstructed
       * limb the excursion would be identical by construction — the mirrored
       * knee has the measured knee's excursion and nothing else — so the panel
       * would look right while measuring nothing.
       */
      it('takes the knee from the measured side, through the frontal camera', () => {
        const camera = detentsFor(travel.side)[FRONTAL]!.camera;
        const measured = analysis.model[travel.side];
        for (let i = 0; i < travel.lateral.length; i += 1) {
          const knee = project(frameOf(measured.kn, i), camera).x;
          const hip = project(frameOf(analysis.model.midHip, i), camera).x;
          expect(travel.lateral[i]).toBeCloseTo(knee - hip, 9);
        }
      });

      /*
       * The sign is anchored outside the code, in what a frontal view *is*.
       * Standing in front of someone mirrors them — their left hand is on your
       * right — and screen x grows rightward, so a non-drive-side capture's
       * knee sits at positive x throughout and a drive-side one at negative.
       *
       * A knee is outboard of the body midline for the whole stroke, so there
       * is no ambiguous middle: get the convention backwards and every frame
       * has the wrong sign. That is what makes it testable at all.
       *
       * This replaced an assertion that every frame was positive on both sides,
       * which encoded a normalisation that quietly mirrored the panel against
       * the rider view on half of all captures.
       */
      it('mirrors the knee the way standing in front of the rider does', () => {
        for (let i = 0; i < travel.lateral.length; i += 1) {
          if (travel.side === 'left') expect(travel.lateral[i]).toBeGreaterThan(0);
          else expect(travel.lateral[i]).toBeLessThan(0);
        }
      });

      it('puts the knee below the hip, as a seated rider has it', () => {
        for (let i = 0; i < travel.height.length; i += 1) {
          expect(travel.height[i]).toBeLessThan(0);
        }
      });

      /*
       * Sanity against the physical world rather than against the reference.
       * Medio-lateral knee travel on a pedalling cyclist is a few tens of
       * millimetres: single figures would mean the signal had been flattened,
       * and hundreds would mean a units or axis error.
       */
      it('reports an excursion a real rider could produce', () => {
        expect(travel.excursion).toBeGreaterThan(5);
        expect(travel.excursion).toBeLessThan(150);
      });

      it('finds several complete revolutions to overlay', () => {
        expect(travel.cycles.length).toBeGreaterThanOrEqual(2);
        for (const cycle of travel.cycles) {
          expect(cycle.points.length).toBeGreaterThan(2);
        }
      });

      /*
       * Each overlaid trace must be one revolution. The body model already
       * knows how long half a revolution is, so a cycle that came out at half
       * or double that length would mean the peak detection had found the
       * wrong thing — a plot of two strokes on top of each other looks much
       * like a plot of one.
       */
      it('cuts cycles a revolution long', () => {
        const revolution = analysis.model.delay * 2;
        for (const cycle of travel.cycles) {
          expect(cycle.points.length).toBeGreaterThan(revolution * 0.7);
          expect(cycle.points.length).toBeLessThan(revolution * 1.3);
        }
      });

      it('keeps every cycle inside the overall excursion', () => {
        const min = Math.min(...travel.lateral);
        const max = Math.max(...travel.lateral);
        for (const cycle of travel.cycles) {
          for (const point of cycle.points) {
            expect(point.x).toBeGreaterThanOrEqual(min);
            expect(point.x).toBeLessThanOrEqual(max);
          }
        }
      });

      /*
       * Cycle-to-cycle spread cannot exceed the total spread: the revolutions
       * are drawn from the same data. If it did, the repeatability figure would
       * be comparing cycles against something other than each other.
       */
      it('reports a repeatability no larger than the excursion', () => {
        expect(travel.repeatability).toBeGreaterThanOrEqual(0);
        expect(travel.repeatability).toBeLessThanOrEqual(travel.excursion + 1e-9);
      });

      it('reports ankle travel as context for the knee', () => {
        expect(travel.ankleExcursion).toBeGreaterThan(0);
        expect(travel.ankleExcursion).toBeLessThan(150);
      });
    });
  }

  /*
   * A capture too short to contain a revolution still has a knee path worth
   * drawing; it just has nothing to overlay. Cycle detection throws on data it
   * cannot find a stroke in, so the panel has to survive that rather than take
   * the page down with it — and an untested catch block is exactly the kind
   * that turns out not to work.
   */
  it('survives a capture with no complete revolution', () => {
    const flat = (values: number[]) => Float64Array.from(values);
    const track = (values: number[]) => ({ x: flat(values), y: flat(values), z: flat(values) });
    const limb = { kn: track([1, 2, 3]), an: track([1, 2, 3]), ft: track([1, 1, 1]) };
    const stub = {
      model: {
        time: flat([0, 1, 2]),
        measuredSide: 'L',
        left: limb,
        right: limb,
        midHip: track([0, 0, 0]),
      },
      resampled: { rate: 200 },
    } as unknown as Parameters<typeof kneeTravel>[0];

    const travel = kneeTravel(stub);
    expect(travel.cycles).toEqual([]);
    expect(travel.repeatability).toBe(0);
    expect(travel.lateral).toHaveLength(3);
  });
});
