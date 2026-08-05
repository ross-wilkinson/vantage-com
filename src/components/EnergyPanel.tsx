import { useMemo } from 'react';
import type { MechanicalEnergy } from '../model/energy.ts';
import { polyline } from '../view/scene.ts';

/**
 * Potential against kinetic energy, over one pedal revolution.
 *
 * The panel is a single stroke rather than the whole capture because the
 * question is a phase question. Twenty seconds of this trace is a picket fence;
 * one revolution shows what a fitter actually wants to know — that the rider
 * rises twice per turn of the cranks, and where in the stroke the mass is
 * moving fastest.
 *
 * **The kinetic trace is multiplied, and the factor is printed on it.** On a
 * trainer the centre of mass rises and falls twenty-odd millimetres while
 * drifting at something like a tenth of a metre per second, so potential energy
 * swings by well over ten joules and kinetic energy by a fraction of one. Drawn
 * honestly on a shared axis the kinetic line is indistinguishable from the axis
 * itself, and the shape — which is the whole reason to draw it — is lost.
 *
 * Scaling a series is normally a way to mislead, so it is done here under two
 * conditions: the multiplier is written into the legend where the line is
 * named, and the real magnitudes are printed in joules beside the picture. The
 * chart is for the shape; the numbers are for the size. That split is the same
 * one the knee panel makes, and for the same reason.
 */

export interface EnergyPanelProps {
  readonly energy: MechanicalEnergy;
  /** Frame indices bounding the revolution to draw. */
  readonly from: number;
  readonly to: number;
  /** Current playhead, for the marker. */
  readonly frame: number;
  readonly className?: string;
}

const WIDTH = 220;
const HEIGHT = 72;
const PAD = 3;

export function EnergyPanel({ energy, from, to, frame, className }: EnergyPanelProps) {
  const view = useMemo(() => {
    const lo = Math.max(0, Math.min(from, energy.potential.length - 1));
    const hi = Math.max(lo + 1, Math.min(to, energy.potential.length));
    const span = hi - lo;

    /*
     * The multiplier is chosen from the 1-2-5 ladder rather than being exactly
     * the ratio of the two ranges. A round factor is one a reader can undo in
     * their head — a line drawn at ×20 that peaks at the top of the panel is
     * telling you something you can convert back. "×23.4" is not.
     */
    const ratio = energy.kineticRange > 0 ? energy.potentialRange / energy.kineticRange : 1;
    const gain = ratio <= 1.5 ? 1 : niceFactor(ratio);

    let min = Infinity;
    let max = -Infinity;
    for (let i = lo; i < hi; i += 1) {
      const p = energy.potential[i]!;
      const k = energy.kinetic[i]! * gain;
      min = Math.min(min, p, k);
      max = Math.max(max, p, k);
    }
    const range = Math.max(max - min, 1e-6);

    const toPoint = (i: number, value: number) => ({
      x: PAD + ((i - lo) / (span - 1 || 1)) * (WIDTH - PAD * 2),
      // Screen y grows downward, so more energy sits higher.
      y: PAD + (1 - (value - min) / range) * (HEIGHT - PAD * 2),
    });

    const potential: { x: number; y: number }[] = [];
    const kinetic: { x: number; y: number }[] = [];
    for (let i = lo; i < hi; i += 1) {
      potential.push(toPoint(i, energy.potential[i]!));
      kinetic.push(toPoint(i, energy.kinetic[i]! * gain));
    }

    return { lo, hi, gain, potential, kinetic, toPoint };
  }, [energy, from, to]);

  const at = Math.max(view.lo, Math.min(frame, view.hi - 1));
  const marker = view.toPoint(at, energy.potential[at] ?? 0);

  return (
    <div className={className}>
      <svg
        viewBox={`0 0 ${WIDTH} ${HEIGHT}`}
        className="w-full"
        role="img"
        aria-label={
          `Mechanical energy of the centre of mass over one pedal revolution. ` +
          `Potential energy swings ${energy.potentialRange.toFixed(1)} joules, ` +
          `kinetic energy ${energy.kineticRange.toFixed(2)} joules.`
        }
      >
        <path
          d={polyline(view.kinetic)}
          fill="none"
          stroke="var(--color-fg-muted)"
          strokeWidth={1.2}
          strokeDasharray="4 3"
        />
        <path
          d={polyline(view.potential)}
          fill="none"
          stroke="var(--color-accent)"
          strokeWidth={1.8}
          strokeLinejoin="round"
        />
        <line
          x1={marker.x}
          y1={PAD}
          x2={marker.x}
          y2={HEIGHT - PAD}
          stroke="var(--color-fg-subtle)"
          strokeWidth={0.8}
        />
        <circle cx={marker.x} cy={marker.y} r={2.4} fill="var(--color-accent)" />
      </svg>

      <ul className="mt-2 flex flex-wrap gap-x-4 gap-y-1 text-xs">
        <li className="flex items-center gap-1.5">
          <span className="h-0.5 w-4 shrink-0 bg-accent" aria-hidden="true" />
          <span className="text-fg">Potential</span>
          <span className="tabular-nums text-fg-subtle">{energy.potentialRange.toFixed(1)} J</span>
        </li>
        <li className="flex items-center gap-1.5">
          <span
            className="h-0.5 w-4 shrink-0 bg-fg-muted"
            style={{
              maskImage: 'repeating-linear-gradient(90deg,#000 0 4px,transparent 4px 7px)',
            }}
            aria-hidden="true"
          />
          <span className="text-fg">Kinetic{view.gain > 1 ? ` ×${view.gain}` : ''}</span>
          <span className="tabular-nums text-fg-subtle">{energy.kineticRange.toFixed(2)} J</span>
        </li>
      </ul>
    </div>
  );
}

/** Nearest round number from the 1-2-5 ladder, at or below the ratio. */
function niceFactor(ratio: number): number {
  const decade = 10 ** Math.floor(Math.log10(ratio));
  for (const step of [5, 2, 1]) {
    if (step * decade <= ratio) return step * decade;
  }
  return 1;
}
