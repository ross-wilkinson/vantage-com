import type { Pose } from '../parsers/poseParser.ts';
import { linearInterpolate, naturalCubicSpline } from './interpolate.ts';
import { MARKERS, type MarkerName } from './markers.ts';
import type { Trajectory3 } from './types.ts';

export type ResampleMethod = 'cubic' | 'linear';

/**
 * 200 Hz, matching the MATLAB original.
 *
 * MATLAB got there by upsampling with an integer factor of `round(200 / rate)`,
 * which for an ~18 Hz capture is 11 and lands on ~199 Hz rather than exactly
 * 200. We build the grid directly at the requested rate instead: the difference
 * is far below any tolerance that matters here, and an exact grid is easier to
 * reason about than one whose true rate depends on the input.
 */
export const DEFAULT_RATE = 200;

export interface ResampleOptions {
  /** Samples per second of the output grid. */
  rate?: number;
  method?: ResampleMethod;
}

export interface Resampled {
  /** The shared time grid, seconds. Every marker is evaluated at these instants. */
  readonly time: Float64Array;
  readonly rate: number;
  readonly method: ResampleMethod;
  readonly markers: Readonly<Record<MarkerName, Trajectory3>>;
}

/**
 * Put every marker on one common time grid.
 *
 * This is the stage that actually removes the Vantage capture skew. The system
 * samples its eight markers in sequence rather than simultaneously, roughly
 * 4.6 ms apart, so the raw file has eight different timelines and a "frame"
 * spans about 32 ms. Evaluating all eight at a shared set of instants is what
 * makes them contemporaneous — which is why the parser was so careful to keep
 * the individual timestamps intact rather than collapsing them earlier.
 *
 * The grid runs from the **latest** marker start to the **earliest** marker
 * end. Interpolation is only ever asked for values inside every marker's own
 * measured range, so nothing is extrapolated. The cost is losing about one
 * frame at each end, which is the right trade: invented data at the boundary
 * would flow into the crank-cycle peak detection downstream.
 */
export function resample(pose: Pose, options: ResampleOptions = {}): Resampled {
  const { rate = DEFAULT_RATE, method = 'cubic' } = options;

  if (!Number.isFinite(rate) || rate <= 0) {
    throw new RangeError(`Resample rate must be a positive number, got ${rate}.`);
  }

  let start = -Infinity;
  let end = Infinity;
  for (const marker of MARKERS) {
    const t = pose.markers[marker].time;
    start = Math.max(start, t[0] ?? NaN);
    end = Math.min(end, t[t.length - 1] ?? NaN);
  }

  const count = Math.floor((end - start) * rate) + 1;
  if (!Number.isFinite(count) || count < 2) {
    throw new RangeError(
      'The markers in this capture do not overlap in time for long enough to resample.',
    );
  }

  const time = new Float64Array(count);
  for (let i = 0; i < count; i += 1) time[i] = start + i / rate;

  const interpolate = method === 'cubic' ? naturalCubicSpline : linearInterpolate;

  const markers = Object.fromEntries(
    MARKERS.map((marker) => {
      const src = pose.markers[marker];
      return [
        marker,
        {
          x: interpolate(src.time, src.x, time),
          y: interpolate(src.time, src.y, time),
          z: interpolate(src.time, src.z, time),
        },
      ];
    }),
  ) as Record<MarkerName, Trajectory3>;

  return { time, rate, method, markers };
}
