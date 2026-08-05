import { describe, expect, it } from 'vitest';
import { crankCycle, findPeaks, roundHalfToEven } from './findPeaks.ts';

describe('findPeaks', () => {
  it('finds an isolated local maximum', () => {
    expect(findPeaks([0, 1, 5, 1, 0], 1)).toEqual([2]);
  });

  it('ignores the endpoints, which have no neighbour to be higher than', () => {
    expect(findPeaks([9, 1, 5, 1, 9], 1)).toEqual([2]);
  });

  /*
   * Peaks are taken tallest first, not left to right. On this signal the small
   * bump at index 2 comes first but is shorter than the true peak at index 5,
   * and they are closer together than the minimum spacing. Left-to-right would
   * keep the ripple and discard the peak; height-first keeps the peak.
   */
  it('keeps the taller of two peaks that are too close together', () => {
    expect(findPeaks([0, 1, 3, 2, 4, 9, 2, 0], 4)).toEqual([5]);
  });

  it('keeps both peaks once they are far enough apart', () => {
    const y = [0, 3, 0, 0, 0, 0, 0, 0, 0, 5, 0];
    expect(findPeaks(y, 4)).toEqual([1, 9]);
    expect(findPeaks(y, 9)).toEqual([9]);
  });

  /*
   * A flat top is one peak, not several. The test is asymmetric — strictly
   * greater on the left, greater-or-equal on the right — which reports the
   * first sample of the plateau.
   */
  it('reports a flat top once, at its leading edge', () => {
    expect(findPeaks([0, 1, 4, 4, 4, 1, 0], 1)).toEqual([2]);
  });

  it('finds nothing in a signal that only rises', () => {
    expect(findPeaks([0, 1, 2, 3, 4], 1)).toEqual([]);
  });

  it('finds nothing in a signal too short to have an interior', () => {
    expect(findPeaks([1, 2], 1)).toEqual([]);
    expect(findPeaks([], 1)).toEqual([]);
  });

  it('returns peaks in ascending order however tall they are', () => {
    const y = [0, 9, 0, 0, 0, 1, 0, 0, 0, 5, 0];
    expect(findPeaks(y, 3)).toEqual([1, 5, 9]);
  });

  it('rejects a spacing that would admit every sample', () => {
    expect(() => findPeaks([0, 1, 0], 0)).toThrow(/at least 1 sample/);
    expect(() => findPeaks([0, 1, 0], Number.NaN)).toThrow(/at least 1 sample/);
  });
});

describe('roundHalfToEven', () => {
  /*
   * The rule Python and numpy use, and the reason it is here rather than
   * `Math.round`: the half-cycle is a mean of integer frame gaps divided by
   * two, so it lands exactly on .5 whenever that mean is even. The two rules
   * then disagree by one frame, which would shift the reconstructed side of the
   * body by 5 ms against the reference.
   */
  it('sends exact halves to the nearer even integer', () => {
    expect(roundHalfToEven(64.5)).toBe(64);
    expect(roundHalfToEven(65.5)).toBe(66);
    expect(roundHalfToEven(0.5)).toBe(0);
    expect(roundHalfToEven(1.5)).toBe(2);
    expect(roundHalfToEven(-2.5)).toBe(-2);
  });

  it('rounds everything else to the nearest integer', () => {
    expect(roundHalfToEven(64.4)).toBe(64);
    expect(roundHalfToEven(64.6)).toBe(65);
    expect(roundHalfToEven(-64.6)).toBe(-65);
    expect(roundHalfToEven(7)).toBe(7);
  });

  it('differs from Math.round exactly on the halves', () => {
    expect(roundHalfToEven(64.5)).not.toBe(Math.round(64.5));
    expect(roundHalfToEven(64.6)).toBe(Math.round(64.6));
  });
});

describe('crankCycle', () => {
  /** A foot marker's fore-aft trace: one peak per revolution. */
  const pedalling = (cycles: number, rate: number, rpm: number): Float64Array => {
    const samplesPerRev = (rate * 60) / rpm;
    const n = Math.round(cycles * samplesPerRev);
    return Float64Array.from({ length: n }, (_, i) => Math.cos((2 * Math.PI * i) / samplesPerRev));
  };

  it('recovers the cadence it was given', () => {
    const cycle = crankCycle(pedalling(10, 200, 90), 200);
    expect(cycle.cadence).toBeCloseTo(90, 0);
    expect(cycle.period).toBeCloseTo(60 / 90, 2);
  });

  /*
   * The whole reason peak detection is in this project: the delay is half a
   * revolution, which is the offset between the rider's two legs.
   */
  it('reports half a revolution as the contralateral delay', () => {
    const rate = 200;
    const rpm = 90;
    const cycle = crankCycle(pedalling(10, rate, rpm), rate);
    const samplesPerRev = (rate * 60) / rpm;
    expect(cycle.delay).toBeCloseTo(samplesPerRev / 2, 0);
  });

  it('is unmoved by a slow drift in rider position', () => {
    const rate = 200;
    const clean = pedalling(10, rate, 90);
    const drifting = Float64Array.from(clean, (v, i) => v + i * 0.002);
    expect(crankCycle(drifting, rate).delay).toBe(crankCycle(clean, rate).delay);
  });

  it('refuses a capture with fewer than two pedal strokes', () => {
    expect(() => crankCycle(pedalling(1, 200, 90), 200)).toThrow(/pedalling cycle/);
    expect(() => crankCycle(new Float64Array(400), 200)).toThrow(/pedalling cycle/);
  });

  it('rejects a nonsensical sample rate', () => {
    expect(() => crankCycle(pedalling(10, 200, 90), 0)).toThrow(/positive number/);
  });
});
