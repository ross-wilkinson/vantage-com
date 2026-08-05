import { MARKERS, isMarkerName, type MarkerName } from '../model/markers.ts';
import { PoseParseError } from './errors.ts';

/**
 * One marker's trajectory, stored as parallel arrays rather than an array of
 * points. Every downstream stage — resampling, spline fitting, peak finding —
 * works one axis at a time against `time`, so this is the layout they want and
 * it avoids rebuilding a temporary per-axis array on each pass.
 */
export interface MarkerTrack {
  /** Seconds since the start of the Vantage session. Strictly increasing. */
  readonly time: Float64Array;
  /** Millimetres, in the file's own coordinate frame (see `upward`/`forward`). */
  readonly x: Float64Array;
  readonly y: Float64Array;
  readonly z: Float64Array;
}

export interface Pose {
  readonly title: string;
  readonly dateTime: string;
  /** Unit vector for "up" in file coordinates. Vantage writes (0, -1, 0). */
  readonly upward: readonly [number, number, number];
  /** Unit vector for "forward" in file coordinates. */
  readonly forward: readonly [number, number, number];
  /** Which side of the rider the camera saw, and therefore actually measured. */
  readonly viewedSide: 'L' | 'R';
  /**
   * Pedal spindle offset, millimetres. Recorded per fit session and describing
   * the shoe/cleat/pedal stack, so it varies between captures of the same rider.
   * Treating it as a constant is what put the original port 14 mm out; see
   * docs/M0-reconciliation.md.
   */
  readonly psoX: number;
  readonly psoZ: number;
  readonly markers: Readonly<Record<MarkerName, MarkerTrack>>;
  readonly frameCount: number;
  /** Frames per second, derived from the foot marker's own timestamps. */
  readonly sampleRate: number;
  /**
   * Samples whose status flag was not `s`. Vantage writes a per-sample status
   * character; anything else suggests the point was dropped or reconstructed.
   * Surfaced rather than discarded so the UI can warn on a degraded capture.
   */
  readonly flaggedSamples: number;
}

/** Minimum frames needed to establish a sample rate at all. */
const MIN_FRAMES = 2;

function parseNumber(raw: string, what: string): number {
  const value = Number(raw);
  if (!Number.isFinite(value)) {
    throw new PoseParseError(`${what} is not a number (found "${raw}").`);
  }
  return value;
}

/**
 * Parse the text of a Retul Vantage `.pose` file.
 *
 * Takes a string rather than a `File` so it stays pure and testable; reading the
 * file is the caller's job.
 *
 * @throws {PoseParseError} on anything that would otherwise yield a confidently
 * wrong result.
 */
export function parsePose(xml: string): Pose {
  const doc = new DOMParser().parseFromString(xml, 'text/xml');

  // DOMParser never throws. On malformed input it hands back a document whose
  // content is a <parsererror> element, so the check has to be explicit.
  if (doc.querySelector('parsererror') !== null) {
    throw new PoseParseError(
      'This file is not valid XML, so it cannot be a Vantage .pose capture.',
    );
  }

  const root = doc.documentElement;
  if (root.tagName !== 'Motion') {
    throw new PoseParseError(
      `Expected a <Motion> document but found <${root.tagName}>. This does not look like a .pose file.`,
    );
  }

  const text = (tag: string): string | null => {
    const el = root.querySelector(`:scope > ${tag}`);
    return el?.textContent?.trim() ?? null;
  };

  const required = (tag: string): string => {
    const value = text(tag);
    if (value === null || value === '') {
      throw new PoseParseError(`This capture is missing its <${tag}> value.`);
    }
    return value;
  };

  const vec3 = (tag: string): [number, number, number] => {
    const parts = required(tag).split(/\s+/);
    if (parts.length !== 3) {
      throw new PoseParseError(`<${tag}> should hold three numbers, found ${parts.length}.`);
    }
    return [
      parseNumber(parts[0] ?? '', `<${tag}> x`),
      parseNumber(parts[1] ?? '', `<${tag}> y`),
      parseNumber(parts[2] ?? '', `<${tag}> z`),
    ];
  };

  // The whole header is validated before any frame is touched, so a file with a
  // bad header is reported as such rather than as an error deep in the samples.
  const title = text('title') ?? '';
  const dateTime = text('dateTime') ?? '';
  const upward = vec3('upward');
  const forward = vec3('forward');

  const viewedSide = required('viewedSide').toUpperCase();
  if (viewedSide !== 'L' && viewedSide !== 'R') {
    throw new PoseParseError(`<viewedSide> should be "L" or "R", found "${viewedSide}".`);
  }

  // Deliberately required, not defaulted to zero. These encode the shoe/cleat
  // stack for this particular fit session; silently assuming zero would shift
  // the bottom bracket and bias every result by over a centimetre.
  const psoX = parseNumber(required('psoX'), '<psoX>');
  const psoZ = parseNumber(required('psoZ'), '<psoZ>');

  const frames = root.querySelectorAll(':scope > stxyz');
  const frameCount = frames.length;
  if (frameCount < MIN_FRAMES) {
    throw new PoseParseError(
      frameCount === 0
        ? 'This capture contains no motion frames.'
        : `This capture contains only ${frameCount} frame, too few to analyse.`,
    );
  }

  const markers = Object.fromEntries(
    MARKERS.map((m) => [
      m,
      {
        time: new Float64Array(frameCount),
        x: new Float64Array(frameCount),
        y: new Float64Array(frameCount),
        z: new Float64Array(frameCount),
      },
    ]),
  ) as Record<MarkerName, MarkerTrack & { time: Float64Array }>;

  let flaggedSamples = 0;

  for (let f = 0; f < frameCount; f += 1) {
    const frame = frames[f];
    if (frame === undefined) continue;

    const seen = new Set<MarkerName>();
    for (const point of frame.children) {
      const tag = point.tagName;
      if (!isMarkerName(tag)) continue;
      if (seen.has(tag)) {
        throw new PoseParseError(`Frame ${f} lists marker "${tag}" more than once.`);
      }
      seen.add(tag);

      // "<flag> <time> <x> <y> <z>" — the flag is a status character.
      const parts = (point.textContent ?? '').trim().split(/\s+/);
      if (parts.length !== 5) {
        throw new PoseParseError(
          `Frame ${f}, marker "${tag}": expected a status flag and four numbers, found ${parts.length} values.`,
        );
      }
      if (parts[0] !== 's') flaggedSamples += 1;

      const track = markers[tag];
      track.time[f] = parseNumber(parts[1] ?? '', `frame ${f}, marker "${tag}" time`);
      track.x[f] = parseNumber(parts[2] ?? '', `frame ${f}, marker "${tag}" x`);
      track.y[f] = parseNumber(parts[3] ?? '', `frame ${f}, marker "${tag}" y`);
      track.z[f] = parseNumber(parts[4] ?? '', `frame ${f}, marker "${tag}" z`);
    }

    if (seen.size !== MARKERS.length) {
      const missing = MARKERS.filter((m) => !seen.has(m));
      throw new PoseParseError(`Frame ${f} is missing marker(s): ${missing.join(', ')}.`);
    }
  }

  // Derived from the foot marker because it is the one the crank-cycle peak
  // detection later runs on, so this is the rate that matters for the model.
  const footTime = markers.ft.time;
  const first = footTime[0] ?? 0;
  const last = footTime[frameCount - 1] ?? 0;
  const span = last - first;
  if (span <= 0) {
    throw new PoseParseError('Marker timestamps do not advance, so no sample rate can be derived.');
  }

  return {
    title,
    dateTime,
    upward,
    forward,
    viewedSide,
    psoX,
    psoZ,
    markers,
    frameCount,
    sampleRate: (frameCount - 1) / span,
    flaggedSamples,
  };
}
