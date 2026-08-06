import { useMemo } from 'react';
import type { MechanicalEnergy } from '../model/energy.ts';
import { polyline } from '../view/scene.ts';

/**
 * Mechanical energy of the centre of mass, over one pedal revolution.
 *
 * The panel is a single stroke rather than the whole capture because the
 * question is a phase question. Twenty seconds of this trace is a picket fence;
 * one revolution shows what a fitter actually wants to know — that the rider
 * rises twice per turn of the cranks, and where in the stroke the mass is
 * moving fastest.
 *
 * **All three traces share one scale, and total is the one drawn boldly.** An
 * earlier version made kinetic energy the co-star and multiplied it by twenty to
 * make its shape visible. That was a mistake, and an instructive one: it drew
 * two curves of apparently comparable size, which is the picture that invites
 * the commonest misreading in the whole subject — that potential and kinetic
 * energy trade off against each other, pendulum fashion, so the centre of mass
 * cannot be losing mechanical energy at all.
 *
 * It is not a pendulum. A rider on a bicycle is an open system with a chemical
 * fuel supply, and the exchange between the two terms is nothing like complete:
 * potential energy swings by ten or twenty joules a stroke while kinetic energy
 * swings by a fraction of one, so their sum swings very nearly as hard as
 * potential alone. Drawn at one scale the eye reads that immediately — total
 * tracks potential, kinetic is a flat line near zero, nothing cancels. The
 * energy to lift the mass twice per revolution comes from the legs, and what is
 * not recovered on the way down is lost.
 *
 * So the honest chart is also the clearer one here, which is not always how it
 * goes. The cost is that the kinetic trace has almost no visible shape. Its
 * magnitude is printed beside it in joules instead, which is the number that
 * carries the argument anyway.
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
const HEIGHT = 84;
const PAD = 4;

export function EnergyPanel({ energy, from, to, frame, className }: EnergyPanelProps) {
  const view = useMemo(() => {
    const lo = Math.max(0, Math.min(from, energy.potential.length - 1));
    const hi = Math.max(lo + 1, Math.min(to, energy.potential.length));
    const span = hi - lo;

    /*
     * The extent covers all three series and zero. Including zero is what makes
     * the kinetic line's flatness mean something: without it the axis would
     * close in around a term that never leaves a tenth of a joule and magnify
     * it back into significance by the back door.
     */
    let min = 0;
    let max = 0;
    for (let i = lo; i < hi; i += 1) {
      for (const value of [energy.potential[i]!, energy.kinetic[i]!, energy.total[i]!]) {
        min = Math.min(min, value);
        max = Math.max(max, value);
      }
    }
    const range = Math.max(max - min, 1e-6);

    const toPoint = (i: number, value: number) => ({
      x: PAD + ((i - lo) / (span - 1 || 1)) * (WIDTH - PAD * 2),
      // Screen y grows downward, so more energy sits higher.
      y: PAD + (1 - (value - min) / range) * (HEIGHT - PAD * 2),
    });

    const potential: { x: number; y: number }[] = [];
    const kinetic: { x: number; y: number }[] = [];
    const total: { x: number; y: number }[] = [];
    for (let i = lo; i < hi; i += 1) {
      potential.push(toPoint(i, energy.potential[i]!));
      kinetic.push(toPoint(i, energy.kinetic[i]!));
      total.push(toPoint(i, energy.total[i]!));
    }

    return { lo, hi, potential, kinetic, total, zero: toPoint(lo, 0).y, toPoint };
  }, [energy, from, to]);

  const at = Math.max(view.lo, Math.min(frame, view.hi - 1));
  const marker = view.toPoint(at, energy.total[at] ?? 0);

  return (
    <div className={className}>
      <svg
        viewBox={`0 0 ${WIDTH} ${HEIGHT}`}
        className="w-full"
        role="img"
        aria-label={
          `Mechanical energy of the centre of mass over one pedal revolution, all on one scale. ` +
          `Total swings ${energy.totalRange.toFixed(1)} joules, ` +
          `potential ${energy.potentialRange.toFixed(1)} joules, ` +
          `kinetic ${energy.kineticRange.toFixed(2)} joules.`
        }
      >
        {/* Mean height, and the floor of the kinetic term. */}
        <line
          x1={PAD}
          y1={view.zero}
          x2={WIDTH - PAD}
          y2={view.zero}
          stroke="var(--color-border-strong)"
          strokeWidth={0.6}
          strokeDasharray="3 3"
        />
        <path
          d={polyline(view.potential)}
          fill="none"
          stroke="var(--color-fg-muted)"
          strokeWidth={1}
          strokeOpacity={0.55}
        />
        <path
          d={polyline(view.kinetic)}
          fill="none"
          stroke="var(--color-fg-muted)"
          strokeWidth={1}
          strokeOpacity={0.55}
          strokeDasharray="4 3"
        />
        <path
          d={polyline(view.total)}
          fill="none"
          stroke="var(--color-accent)"
          strokeWidth={2}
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

      <ul className="mt-2 space-y-1 text-xs">
        <Key
          label="Total"
          value={`${energy.totalRange.toFixed(1)} J`}
          swatch={<span className="h-[3px] w-4 shrink-0 rounded-full bg-accent" />}
        />
        <Key
          label="Potential"
          value={`${energy.potentialRange.toFixed(1)} J`}
          swatch={<span className="h-px w-4 shrink-0 bg-fg-muted opacity-60" />}
        />
        <Key
          label="Kinetic"
          value={`${energy.kineticRange.toFixed(2)} J`}
          swatch={
            <span
              className="h-px w-4 shrink-0 bg-fg-muted opacity-60"
              style={{
                maskImage: 'repeating-linear-gradient(90deg,#000 0 4px,transparent 4px 7px)',
              }}
            />
          }
        />
      </ul>
    </div>
  );
}

/** One line of the key: swatch, name, and the peak-to-peak swing it stands for. */
function Key({ label, value, swatch }: { label: string; value: string; swatch: React.ReactNode }) {
  return (
    <li className="flex items-center gap-2">
      <span aria-hidden="true" className="flex w-4 justify-center">
        {swatch}
      </span>
      <span className="text-fg">{label}</span>
      <span className="ml-auto tabular-nums text-fg-subtle">{value}</span>
    </li>
  );
}
