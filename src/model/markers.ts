/**
 * The eight markers a Retul Vantage capture records, in the order they appear
 * within each `<stxyz>` frame.
 *
 * The order is not cosmetic. Vantage samples the markers sequentially rather
 * than simultaneously, so each carries its own timestamp roughly 4.6 ms after
 * the one before it. A frame is therefore a short sweep, not an instant, which
 * is why every marker's timestamps are preserved through parsing and only
 * reconciled later on a shared time grid.
 */
export const MARKERS = ['ft', 'he', 'an', 'kn', 'hp', 'sh', 'el', 'wr'] as const;

export type MarkerName = (typeof MARKERS)[number];

/** Human-readable anatomical landmark for each marker, for labels and errors. */
export const MARKER_LABELS: Readonly<Record<MarkerName, string>> = {
  ft: 'Foot',
  he: 'Heel',
  an: 'Ankle',
  kn: 'Knee',
  hp: 'Hip',
  sh: 'Shoulder',
  el: 'Elbow',
  wr: 'Wrist',
};

export function isMarkerName(tag: string): tag is MarkerName {
  return (MARKERS as readonly string[]).includes(tag);
}
