import type { Pose } from '../parsers/poseParser.ts';
import type { BodyModel } from './bodyModel.ts';
import { fitCircle } from './circleFit.ts';
import { mean } from './stats.ts';
import type { Trajectory3 } from './types.ts';

/**
 * Locating the bottom bracket, and measuring the rider against it.
 *
 * The bottom bracket is the axle the cranks turn on — the fixed point of the
 * whole bike, and the only sensible origin for "how far forward is this rider
 * sitting". Vantage does not record it. But the pedal spindle orbits it exactly
 * once per revolution, so a circle fitted to the spindle's path has its centre
 * at the bottom bracket and its radius equal to the crank length.
 */

export interface BottomBracket {
  /** Fitted centre in the fore-aft axis, mm. */
  readonly x: number;
  /** Fitted centre in the vertical axis, mm. */
  readonly y: number;
  /** Fitted radius, mm — the crank length, and a free sanity check. */
  readonly crankLength: number;
  /** The spindle path the fit was made to. */
  readonly spindle: { readonly x: Float64Array; readonly y: Float64Array };
}

/**
 * Reconstruct the pedal spindle's path from the foot and heel markers.
 *
 * The spindle sits at a fixed offset from the foot marker in the frame of the
 * shoe — a bike fitter measures that offset once for a given shoe, cleat and
 * pedal stack, and Vantage stores it in the file as `psoX` and `psoZ`. So the
 * offset is applied along the foot-to-heel direction and perpendicular to it,
 * which rotates with the foot as the ankle plantarflexes through the stroke.
 *
 * (The MATLAB original ignored `psoX`/`psoZ` and used a flat 50 mm
 * perpendicular offset for every rider — a per-session calibration replaced
 * with a constant. Restoring it is one of the corrections this port carries.)
 */
export function pedalSpindle(
  foot: Trajectory3,
  heel: Trajectory3,
  psoX: number,
  psoZ: number,
): { x: Float64Array; y: Float64Array } {
  const n = foot.x.length;
  const x = new Float64Array(n);
  const y = new Float64Array(n);

  for (let i = 0; i < n; i += 1) {
    const dx = heel.x[i]! - foot.x[i]!;
    const dy = heel.y[i]! - foot.y[i]!;
    const length = Math.hypot(dx, dy);
    // Unit vector foot → heel, and the same rotated a quarter turn.
    const ux = dx / length;
    const uy = dy / length;
    x[i] = foot.x[i]! + ux * psoX + -uy * psoZ;
    y[i] = foot.y[i]! + uy * psoX + ux * psoZ;
  }

  return { x, y };
}

/**
 * Fit the bottom bracket from the modelled rider.
 *
 * Note which foot this uses: the left one, whichever side was actually
 * measured. That reads oddly but is right — the reconstructed side's fore-aft
 * and vertical coordinates *are* measured data, just read from a different part
 * of the window, so the spindle path is genuine either way. The circle is the
 * same circle whichever end of the capture you trace it from.
 */
export function bottomBracket(model: BodyModel, pose: Pose): BottomBracket {
  const spindle = pedalSpindle(model.left.ft, model.left.he, pose.psoX, pose.psoZ);
  const { cx, cy, r } = fitCircle(spindle.x, spindle.y);
  return { x: cx, y: cy, crankLength: r, spindle };
}

export interface ForeAftBalance {
  /** Fore-aft centre of mass relative to the bottom bracket, mm, per frame. */
  readonly com2bb: Float64Array;
  /** Its mean over the capture — the headline number this tool exists for. */
  readonly mean: number;
}

/**
 * How far in front of the bottom bracket the rider's mass sits.
 *
 * Positive is forward. This is the number a fitter acts on: it says how the
 * rider's weight is distributed between the hands and the saddle, which is what
 * a saddle fore-aft adjustment or a stem change is really moving.
 */
export function foreAftBalance(com: Trajectory3, bb: BottomBracket): ForeAftBalance {
  const com2bb = Float64Array.from(com.x, (v) => v - bb.x);
  return { com2bb, mean: mean(com2bb) };
}
