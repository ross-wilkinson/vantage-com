import type { Analysis } from '../model/analyse.ts';

/**
 * Telling the user when the capture, not the model, is the problem.
 *
 * Every stage of this pipeline will produce a smooth, confident, entirely
 * plausible answer from bad input. A capture with half its samples dropped
 * still yields a centre of mass; a rider who stopped pedalling still yields a
 * crank fit. Nothing downstream complains, because nothing downstream can tell.
 *
 * These checks are the part of the tool that can. They deliberately test things
 * with **known physical answers** — a crank is 165 to 175 mm, a person pedals
 * between 50 and 120 rpm — rather than statistical properties of the output,
 * because a check that only knows what the data usually looks like cannot tell
 * unusual from wrong.
 *
 * Findings are shown whatever their level, including the good ones. A quality
 * panel that appears only on failure teaches users that no news is no news;
 * one that always reports teaches them what it is checking.
 */

export type FindingLevel = 'ok' | 'warn';

export interface Finding {
  readonly id: string;
  readonly level: FindingLevel;
  readonly label: string;
  /** The measured value, phrased for a human. */
  readonly value: string;
  /** What it means, and what to do — only when there is something to say. */
  readonly note?: string;
}

/** Every crank length a road or track bike is sold with, in millimetres. */
const STANDARD_CRANKS = [165, 167.5, 170, 172.5, 175, 177.5, 180] as const;

function nearestStandardCrank(fitted: number): number {
  return STANDARD_CRANKS.reduce((best, length) =>
    Math.abs(length - fitted) < Math.abs(best - fitted) ? length : best,
  );
}

/** Above this fraction of flagged samples, the capture is worth questioning. */
const FLAGGED_LIMIT = 0.02;
/** Crank lengths outside this range mean the spindle frame is wrong, not the bike. */
const CRANK_MIN = 160;
const CRANK_MAX = 185;
/** Fewer complete revolutions than this and the average is a small sample. */
const REVOLUTIONS_WANTED = 5;

export function assess(analysis: Analysis): Finding[] {
  const { pose, model, bottomBracket, resampled } = analysis;
  const findings: Finding[] = [];

  const flagged = pose.frameCount === 0 ? 0 : pose.flaggedSamples / (pose.frameCount * 8);
  findings.push({
    id: 'dropout',
    level: flagged > FLAGGED_LIMIT ? 'warn' : 'ok',
    label: 'Marker tracking',
    value:
      pose.flaggedSamples === 0
        ? 'No dropped samples'
        : `${(flagged * 100).toFixed(1)}% of samples flagged`,
    note:
      flagged > FLAGGED_LIMIT
        ? 'Vantage marked these samples as dropped or reconstructed. The gaps are ' +
          'interpolated across, so the motion will look smooth whether or not the ' +
          'marker was really seen.'
        : undefined,
  });

  /*
   * The crank length is the free check. Nothing downstream uses it, so it can
   * be compared against the physical world: cranks come in a handful of lengths
   * between 165 and 175 mm. A wrong pedal-spindle offset would move the fitted
   * bottom bracket somewhere plausible and go unnoticed — but it puts the
   * radius somewhere it cannot be.
   */
  const crank = bottomBracket.crankLength;
  const plausible = crank >= CRANK_MIN && crank <= CRANK_MAX;
  const nearest = nearestStandardCrank(crank);
  findings.push({
    id: 'crank',
    level: plausible ? 'ok' : 'warn',
    /*
     * Reported as the nearest length anyone actually sells, with the raw fit
     * beside it. Cranks are manufactured in 2.5 mm steps, so a fit of 173.4 mm
     * is not a 173.4 mm crank — it is a 172.5 mm crank plus about a millimetre
     * of marker placement and circle fitting. Printing the fit alone invites
     * the reader to believe a precision the method does not have; printing the
     * rounded value alone hides how far off it was, which is the part that
     * says whether to trust the bottom bracket. Both, or neither.
     */
    label: 'Crank length',
    value: plausible ? `${nearest} mm (fitted ${crank.toFixed(1)})` : `${crank.toFixed(1)} mm`,
    note: plausible
      ? undefined
      : 'No crank is this length. The pedal spindle offset in the file, or the ' +
        'foot and heel markers, are probably not what the model assumes — which ' +
        'would also move the bottom bracket the fore-aft number is measured from.',
  });

  const revolutions = model.peaks.length - 1;
  findings.push({
    id: 'revolutions',
    level: revolutions >= REVOLUTIONS_WANTED ? 'ok' : 'warn',
    label: 'Pedal revolutions',
    value: `${Math.max(0, revolutions)} captured`,
    note:
      revolutions >= REVOLUTIONS_WANTED
        ? undefined
        : 'The reported figure is the mean over the whole capture, so a short ' +
          'capture averages over few strokes and moves more from run to run.',
  });

  /*
   * The rpm itself is on the headline card, so this check reports its verdict
   * rather than repeating the number — printing "85 rpm" twice in one card
   * invites the reader to look for a difference between two copies of one
   * measurement. The number does come back when it is the finding: an
   * implausible cadence has to say what it was.
   */
  const steady = model.cadence >= 40 && model.cadence <= 130;
  findings.push({
    id: 'cadence',
    level: steady ? 'ok' : 'warn',
    label: 'Cadence',
    value: steady
      ? 'Within the range the model assumes'
      : `${model.cadence.toFixed(0)} rpm — outside it`,
    note: steady
      ? undefined
      : 'Outside the range this model was built on. The contralateral limb is ' +
        'placed half a revolution behind the measured one, and that assumption ' +
        'is least safe when the rider is not turning a steady cadence.',
  });

  findings.push({
    id: 'rate',
    level: 'ok',
    label: 'Capture rate',
    value: `${pose.sampleRate.toFixed(0)} Hz, resampled to ${resampled.rate} Hz`,
  });

  return findings;
}
