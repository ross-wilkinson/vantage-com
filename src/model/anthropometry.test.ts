import { describe, expect, it } from 'vitest';
import {
  BSIP,
  DEFAULTS,
  N_SEGMENTS,
  SEGMENTS,
  isSex,
  segmentMasses,
  type Sex,
} from './anthropometry.ts';

const SEXES = ['male', 'female'] as const;

const sum = (values: ArrayLike<number>): number => {
  let total = 0;
  for (let i = 0; i < values.length; i += 1) total += values[i]!;
  return total;
};

describe('the de Leva tables', () => {
  for (const sex of SEXES) {
    describe(sex, () => {
      it('has one mass and one centre-of-mass fraction per segment', () => {
        expect(BSIP[sex].mass).toHaveLength(N_SEGMENTS);
        expect(BSIP[sex].com).toHaveLength(N_SEGMENTS);
      });

      /*
       * The single most important property of the table: if the fractions did
       * not sum to 1 the weighted average below would not be a centre of mass
       * at all, it would be a centre of mass scaled by however much the table
       * was off. de Leva's published values round to 0.9999 for the female set,
       * so three decimals is the honest tolerance rather than a loose one.
       */
      it('accounts for the whole body and no more', () => {
        expect(sum(BSIP[sex].mass)).toBeCloseTo(1, 3);
      });

      it('places every segment centre of mass between its two endpoints', () => {
        for (const fraction of BSIP[sex].com) {
          expect(fraction).toBeGreaterThan(0);
          expect(fraction).toBeLessThan(1);
        }
      });

      it('is symmetric in mass between left and right limbs', () => {
        const half = N_SEGMENTS - 6;
        expect(BSIP[sex].mass.slice(4, half)).toEqual(BSIP[sex].mass.slice(half));
      });

      it('subdivides the trunk into fractions that leave something over', () => {
        expect(BSIP[sex].lowerTrunkFrac).toBeGreaterThan(0);
        expect(BSIP[sex].lowerTrunkFrac).toBeLessThan(1);
        expect(BSIP[sex].middleTrunkFrac).toBeGreaterThan(0);
        expect(BSIP[sex].middleTrunkFrac).toBeLessThan(1);
      });

      it('has plausible fallback anthropometrics', () => {
        expect(DEFAULTS[sex].mass).toBeGreaterThan(40);
        expect(DEFAULTS[sex].mass).toBeLessThan(120);
        expect(DEFAULTS[sex].shWidth).toBeGreaterThan(DEFAULTS[sex].hpWidth * 0.9);
      });
    });
  }

  /*
   * Documents a known defect rather than asserting the model is right. The
   * female left forearm and hand differ from the right, which a symmetric body
   * model should not. See the note in anthropometry.ts: it is reproduced from
   * the 2021 source deliberately, and this test will fail the moment somebody
   * corrects it — at which point they should be reading that note.
   */
  it('carries a known left/right asymmetry in the female centre-of-mass table', () => {
    const { com } = BSIP.female;
    expect(com[5]).toBe(0.4592);
    expect(com[11]).toBe(0.4559);
    expect(com[6]).toBe(0.7534);
    expect(com[12]).toBe(0.7474);
    // Male, by contrast, is symmetric throughout.
    expect(BSIP.male.com.slice(4, 10)).toEqual(BSIP.male.com.slice(10));
  });
});

describe('segmentMasses', () => {
  it('still accounts for exactly one body once shoes are added', () => {
    const bare = sum(segmentMasses('male', 78.05, 0));
    const shod = sum(segmentMasses('male', 78.05, 1));
    expect(shod).toBeCloseTo(bare, 12);
  });

  it('leaves the table untouched when the rider is barefoot', () => {
    expect(Array.from(segmentMasses('male', 78.05, 0))).toEqual(BSIP.male.mass);
  });

  /*
   * The correction the 2021 notebook got wrong: a shoe is *moved* onto the
   * foot, not added to it. Each foot gains half a shoe, and the mass to pay for
   * it comes evenly off all sixteen segments — including the feet themselves,
   * which is why the gain is slightly under half a shoe.
   */
  it('moves shoe mass onto the feet at the expense of everything else', () => {
    const mass = 78.05;
    const shoe = 1.0;
    const relative = shoe / mass;
    const got = segmentMasses('male', mass, shoe);
    const feet = [SEGMENTS.indexOf('rightFoot'), SEGMENTS.indexOf('leftFoot')];

    for (let i = 0; i < N_SEGMENTS; i += 1) {
      const base = BSIP.male.mass[i]!;
      const expected = feet.includes(i)
        ? base - relative / N_SEGMENTS + relative / 2
        : base - relative / N_SEGMENTS;
      expect(got[i]).toBeCloseTo(expected, 12);
    }

    for (const foot of feet) expect(got[foot]!).toBeGreaterThan(BSIP.male.mass[foot]!);
    expect(got[0]!).toBeLessThan(BSIP.male.mass[0]!);
  });

  it('scales the correction with the ratio of shoe to rider', () => {
    const light = segmentMasses('male', 100, 1);
    const heavy = segmentMasses('male', 50, 1);
    const foot = SEGMENTS.indexOf('leftFoot');
    // The same shoe is twice the burden on half the rider.
    expect(heavy[foot]! - BSIP.male.mass[foot]!).toBeCloseTo(
      2 * (light[foot]! - BSIP.male.mass[foot]!),
      12,
    );
  });

  it('rejects inputs that cannot describe a rider', () => {
    expect(() => segmentMasses('male', 0, 1)).toThrow(/positive number of kilograms/);
    expect(() => segmentMasses('male', -78, 1)).toThrow(/positive number of kilograms/);
    expect(() => segmentMasses('male', Number.NaN, 1)).toThrow(/positive number of kilograms/);
    expect(() => segmentMasses('male', 78.05, -1)).toThrow(/zero or more kilograms/);
    expect(() => segmentMasses('other' as unknown as Sex, 78.05, 1)).toThrow(/must be 'male'/);
  });

  /*
   * A silly shoe mass would drive the lightest segment negative. Left
   * unchecked, a negative mass produces a centre of mass that looks entirely
   * plausible — inside the rider, moving smoothly — while being wrong, which is
   * the worst kind of failure for a tool somebody makes fitting decisions with.
   */
  it('refuses a shoe heavy enough to leave a segment with no mass', () => {
    // The hand is the lightest segment, so it is the first to be exhausted.
    expect(() => segmentMasses('male', 78.05, 20)).toThrow(
      /too large for a 78.05 kg rider: it leaves the rightHand segment with no mass/,
    );
  });
});

describe('isSex', () => {
  it('accepts only the two tables that exist', () => {
    expect(isSex('male')).toBe(true);
    expect(isSex('female')).toBe(true);
    expect(isSex('Male')).toBe(false);
    expect(isSex('')).toBe(false);
  });
});
