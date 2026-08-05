/**
 * Peak detection, used to measure the crank cycle.
 *
 * Only one side of the rider is recorded. The other side is reconstructed by
 * exploiting the fact that pedalling is periodic and the two legs are exactly
 * half a revolution apart — so the contralateral limb is simply the measured
 * limb, replayed with a time offset of half a crank cycle. Finding that offset
 * means finding the period, and the period is the spacing between successive
 * peaks in the foot marker's fore-aft position.
 */

/**
 * Round half to even, matching Python's `round` and numpy's rounding.
 *
 * Ordinary `Math.round` rounds halves upward. That difference is invisible
 * almost everywhere, but the half-cycle below is a mean of integer frame counts
 * divided by two, so it lands exactly on `.5` whenever the mean spacing is an
 * even number of frames — and then the two rules disagree by a whole frame.
 * Matching the reference here is what keeps the port exact rather than
 * usually-exact.
 */
export function roundHalfToEven(value: number): number {
  const floor = Math.floor(value);
  const fraction = value - floor;
  if (fraction > 0.5) return floor + 1;
  if (fraction < 0.5) return floor;
  return floor % 2 === 0 ? floor : floor + 1;
}

/**
 * Indices of local maxima at least `minDistance` samples apart.
 *
 * Equivalent to MATLAB's `findpeaks(y, 'minPeakDistance', d)` for this use.
 * A sample qualifies if it is strictly above its left neighbour and at least
 * its right neighbour, so a flat top reports its first sample rather than
 * every sample along it.
 *
 * Candidates are then taken tallest first and kept only if they clear the
 * spacing requirement against everything already kept. Taking them in height
 * order rather than left to right matters: it means a small ripple next to a
 * true peak is discarded, instead of claiming the slot and pushing the real
 * peak out.
 */
export function findPeaks(y: ArrayLike<number>, minDistance: number): number[] {
  if (!Number.isFinite(minDistance) || minDistance < 1) {
    throw new RangeError(`Minimum peak distance must be at least 1 sample, got ${minDistance}.`);
  }

  const candidates: number[] = [];
  for (let i = 1; i < y.length - 1; i += 1) {
    if (y[i]! > y[i - 1]! && y[i]! >= y[i + 1]!) candidates.push(i);
  }

  // Tallest first; ties broken by position so the result never depends on sort
  // implementation details.
  candidates.sort((a, b) => y[b]! - y[a]! || a - b);

  const kept: number[] = [];
  for (const i of candidates) {
    if (kept.every((j) => Math.abs(i - j) >= minDistance)) kept.push(i);
  }

  return kept.sort((a, b) => a - b);
}

export interface CrankCycle {
  /** Half a crank revolution, in samples. */
  readonly delay: number;
  /** Indices of the detected fore-aft peaks, ascending. */
  readonly peaks: readonly number[];
  /** Mean crank revolution, in seconds. */
  readonly period: number;
  /** Mean pedalling cadence, revolutions per minute. */
  readonly cadence: number;
}

/**
 * Minimum separation between peaks, as a fraction of the sample rate.
 *
 * 0.3 s is a floor of 200 rpm, which nobody sustains on a fit bike — generous
 * enough never to reject a real pedal stroke, tight enough to suppress the
 * secondary bumps that appear in the fore-aft trace when the rider's foot rolls
 * through the top of the stroke.
 */
const MIN_PEAK_SEPARATION_S = 0.3;

/**
 * Measure the crank cycle from the foot marker's fore-aft trajectory.
 *
 * The foot travels a circle around the bottom bracket, so its fore-aft
 * coordinate is very close to a sinusoid at the pedalling frequency: one peak
 * per revolution, at the point in the stroke where the foot is furthest
 * forward. Half the mean peak spacing is the offset to the other leg.
 */
export function crankCycle(footForeAft: ArrayLike<number>, rate: number): CrankCycle {
  if (!Number.isFinite(rate) || rate <= 0) {
    throw new RangeError(`Sample rate must be a positive number, got ${rate}.`);
  }

  const peaks = findPeaks(footForeAft, roundHalfToEven(MIN_PEAK_SEPARATION_S * rate));
  if (peaks.length < 2) {
    throw new RangeError(
      'Could not detect a pedalling cycle in the foot marker. ' +
        'The capture may be too short, or the rider may not have been pedalling.',
    );
  }

  let spacing = 0;
  for (let i = 1; i < peaks.length; i += 1) spacing += peaks[i]! - peaks[i - 1]!;
  const meanSpacing = spacing / (peaks.length - 1);

  return {
    delay: roundHalfToEven(meanSpacing / 2),
    peaks,
    period: meanSpacing / rate,
    cadence: (60 * rate) / meanSpacing,
  };
}
