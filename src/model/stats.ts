/**
 * Numerically stable summary statistics.
 *
 * A naive accumulating sum loses precision in proportion to the number of terms
 * and their magnitude. Marker coordinates are around 2000 mm and a capture is
 * around a thousand samples, which puts the error of a plain loop at roughly
 * 4e-7 mm — harmless in itself, but the same order as the 1e-6 tolerance the
 * golden fixtures are compared at. Rather than accept a check that sits on the
 * edge of its own tolerance, the summation is compensated.
 */

/**
 * Mean, using Neumaier's compensated summation.
 *
 * Each addition loses low-order bits; Neumaier's variant tracks that lost
 * remainder in a second accumulator and folds it back at the end, which holds
 * the error near a single rounding regardless of how many terms are summed. It
 * is the small refinement of Kahan summation that also stays accurate when a
 * term is larger than the running total.
 */
export function mean(values: ArrayLike<number> & Iterable<number>): number {
  let sum = 0;
  let compensation = 0;
  let n = 0;

  for (const value of values) {
    const next = sum + value;
    // Whichever operand is larger keeps its bits; the smaller one is what got
    // truncated, so recover the difference from that side.
    compensation += Math.abs(sum) >= Math.abs(value) ? sum - next + value : value - next + sum;
    sum = next;
    n += 1;
  }

  if (n === 0) return Number.NaN;
  return (sum + compensation) / n;
}
