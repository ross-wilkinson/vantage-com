import { useMemo } from 'react';
import type { Point2 } from '../view/projection.ts';
import { polyline } from '../view/scene.ts';

/**
 * The centre of mass, magnified.
 *
 * This panel exists because of something the main view cannot show. Over a
 * pedal stroke the whole-body centre of mass moves about 20 mm vertically and
 * 6 mm fore-aft, inside a figure 1600 mm tall. Drawn to scale in the rider view
 * that path is five pixels across — a slightly fuzzy dot. So the rider view
 * shows *where* the mass is, which is what the fore-aft number is about, and
 * this shows *how it moves*, which needs roughly fifty times the magnification.
 *
 * That the path is this small is the finding, not a problem to be hidden: a
 * rider whose mass stays within a couple of centimetres while their legs swing
 * through half a metre is doing something quite impressive, and it is invisible
 * without a panel that says so in millimetres.
 *
 * It follows the main view's camera, so orbiting turns both. A magnified inset
 * pointing somewhere other than the thing it magnifies would be worse than no
 * inset at all.
 */

export interface ComPanelProps {
  /** The whole capture's centre-of-mass path, projected through the current camera. */
  readonly path: readonly Point2[];
  /** The recent portion of it, oldest first. */
  readonly trail: readonly Point2[];
  readonly className?: string;
}

const SIZE = 100;
const MARGIN = 10;

export function ComPanel({ path, trail, className }: ComPanelProps) {
  const view = useMemo(() => {
    let minX = Infinity;
    let maxX = -Infinity;
    let minY = Infinity;
    let maxY = -Infinity;
    for (const p of path) {
      minX = Math.min(minX, p.x);
      maxX = Math.max(maxX, p.x);
      minY = Math.min(minY, p.y);
      maxY = Math.max(maxY, p.y);
    }
    if (!Number.isFinite(minX)) return undefined;

    /*
     * One scale for both axes, unlike the knee panel. The knee's two axes
     * measure different things and are read separately; here both are
     * displacement of the same point, so squashing one would invent a shape the
     * mass does not trace. The path is roughly as wide as it is tall, so a
     * shared scale costs nothing.
     */
    const span = Math.max(maxX - minX, maxY - minY, 1);
    const inner = SIZE - MARGIN * 2;
    const scale = inner / span;
    const cx = (minX + maxX) / 2;
    const cy = (minY + maxY) / 2;

    return {
      scale,
      widthMm: maxX - minX,
      heightMm: maxY - minY,
      to: (p: Point2): Point2 => ({
        x: SIZE / 2 + (p.x - cx) * scale,
        y: SIZE / 2 + (p.y - cy) * scale,
      }),
    };
  }, [path]);

  if (view === undefined) return null;

  const here = trail.at(-1);

  /*
   * A scale bar rather than axis labels. The magnification changes with the
   * camera and with the rider, so a fixed "10 mm" bar is the only honest way to
   * say how big the picture is — and it stays correct when someone screenshots
   * the panel out of the page.
   */
  const barMm = view.widthMm > 40 ? 20 : view.widthMm > 12 ? 10 : 5;

  return (
    <div className={className}>
      <svg viewBox={`0 0 ${SIZE} ${SIZE}`} role="img" aria-label={comLabel(view)}>
        <path
          d={polyline(path.map(view.to))}
          fill="none"
          stroke="var(--color-accent)"
          strokeWidth={0.7}
          strokeOpacity={0.3}
        />
        <path
          d={polyline(trail.map(view.to))}
          fill="none"
          stroke="var(--color-accent)"
          strokeWidth={1.6}
          strokeLinecap="round"
          strokeLinejoin="round"
        />
        {here && (
          <circle
            cx={view.to(here).x}
            cy={view.to(here).y}
            r={3}
            fill="var(--color-accent)"
            stroke="var(--color-surface)"
            strokeWidth={1.2}
          />
        )}
        <g stroke="var(--color-fg-subtle)" strokeWidth={0.8}>
          <line
            x1={MARGIN / 2}
            y1={SIZE - MARGIN / 2}
            x2={MARGIN / 2 + barMm * view.scale}
            y2={SIZE - MARGIN / 2}
          />
        </g>
        <text
          x={MARGIN / 2}
          y={SIZE - MARGIN / 2 - 3}
          fontSize={6}
          fill="var(--color-fg-subtle)"
          className="tabular-nums"
        >
          {barMm} mm
        </text>
      </svg>
    </div>
  );
}

function comLabel(view: { widthMm: number; heightMm: number }): string {
  return (
    `Path of the whole-body centre of mass, magnified. It travels ` +
    `${view.widthMm.toFixed(0)} millimetres across and ${view.heightMm.toFixed(0)} up and down.`
  );
}
