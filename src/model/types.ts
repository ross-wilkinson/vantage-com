/**
 * Millimetre coordinates over time, one array per axis.
 *
 * Structure-of-arrays rather than an array of points: every stage of the model
 * works on a single axis against a time vector, so this is the layout they all
 * want and it avoids rebuilding a per-axis scratch array on each pass. The
 * closest thing you may have met is a numpy array with named columns.
 */
export interface Trajectory3 {
  readonly x: Float64Array;
  readonly y: Float64Array;
  readonly z: Float64Array;
}

/**
 * A trajectory that carries its own timestamps.
 *
 * Only raw parsed markers need this: Vantage samples the eight markers
 * sequentially, so each arrives on its own timeline. Once resampled onto a
 * shared grid the timestamps are held once for the whole set, not per marker.
 */
export interface MarkerTrack extends Trajectory3 {
  /** Seconds since the start of the Vantage session. Strictly increasing. */
  readonly time: Float64Array;
}
