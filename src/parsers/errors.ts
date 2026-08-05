/**
 * User-facing `.pose` parsing failure — malformed XML, wrong file type, missing
 * calibration fields, or an incomplete frame.
 *
 * Every message is written to be shown directly in the UI, so it names the
 * offending frame and marker where it can. A capture that fails here is one we
 * would otherwise analyse into a plausible-looking but wrong answer.
 */
export class PoseParseError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'PoseParseError';
  }
}
