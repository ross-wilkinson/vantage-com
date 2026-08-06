import { useMemo } from 'react';
import type { KneeTravel } from '../view/kneeTravel.ts';
import type { Point2 } from '../view/projection.ts';
import { polyline } from '../view/scene.ts';

/**
 * Frontal-plane knee path, every revolution overlaid.
 *
 * Overlaying the strokes rather than animating one is the whole point. A single
 * stroke tells you the shape of the path; all of them together tell you whether
 * the rider does the same thing twice, and that is the question worth asking. A
 * tight bundle is a stable rider; a broad smear is not, and no single-stroke
 * plot can show the difference.
 *
 * Drawn as its own small panel rather than by rotating the main view to the
 * frontal plane, because the two answer different questions and a fitter wants
 * both at once: the rider in the sagittal plane, where fore-aft balance is
 * read, and the knee path beside it. Making one the other's camera angle would
 * mean giving up the first to see the second.
 *
 * **Only the measured knee.** The contralateral one is available — the body
 * model reconstructs it — and is deliberately left out. It is this path phase
 * shifted half a revolution, so drawing the two together would put a matched
 * pair on screen and invite the reading that the rider tracks symmetrically.
 * That would not be a finding; it would be the construction, reflected. The
 * card's title says which side this is, which is the whole claim.
 */

export interface KneePanelProps {
  readonly travel: KneeTravel;
  readonly frame: number;
  readonly className?: string;
}

/** The panel draws into a fixed square, with a margin so paths never touch the frame. */
const SIZE = 100;
const MARGIN = 6;

interface Normalise {
  readonly to: (point: Point2) => Point2;
  readonly ok: boolean;
  /** viewBox units per millimetre, separately per axis — they differ, hugely. */
  readonly perMmX: number;
  readonly perMmY: number;
  readonly spanX?: number;
  readonly spanY?: number;
}

/**
 * A round number of millimetres that fills a useful part of the panel.
 *
 * The two axes of this panel are scaled by factors that differ by an order of
 * magnitude, so no single bar can serve both and no fixed length can serve
 * either. Picking from the 1-2-5 sequence — the same ladder a map scale or an
 * oscilloscope timebase uses — gives a bar that is always a number you can do
 * arithmetic with in your head.
 */
function niceBar(spanMm: number): number {
  const target = spanMm / 3;
  const decade = 10 ** Math.floor(Math.log10(target));
  for (const step of [1, 2, 5]) {
    if (step * decade >= target) return step * decade;
  }
  return 10 * decade;
}

export function KneePanel({ travel, frame, className }: KneePanelProps) {
  /*
   * Both axes are normalised into the same square, which stretches the
   * horizontal axis relative to the vertical — the one place in this app where
   * a picture is deliberately not to scale. The knee travels perhaps 30 mm
   * sideways while moving 400 mm up and down, so drawn true to scale the path
   * collapses into a vertical line and the panel shows nothing at all.
   *
   * Doing it by rescaling the coordinates rather than with
   * `preserveAspectRatio="none"` matters: a non-uniform viewport scale would
   * stretch the stroke widths too, drawing a path that is thick on one axis and
   * thin on the other. And because the picture is not to scale, every number
   * that matters is printed beside it in millimetres — the reading never comes
   * off the shape.
   */
  const normalise = useMemo<Normalise>(() => {
    let minX = Infinity;
    let maxX = -Infinity;
    let minY = Infinity;
    let maxY = -Infinity;
    for (let i = 0; i < travel.lateral.length; i += 1) {
      minX = Math.min(minX, travel.lateral[i]!);
      maxX = Math.max(maxX, travel.lateral[i]!);
      minY = Math.min(minY, travel.height[i]!);
      maxY = Math.max(maxY, travel.height[i]!);
    }
    const spanX = maxX - minX;
    const spanY = maxY - minY;
    if (!Number.isFinite(minX) || spanX <= 0 || spanY <= 0) {
      return { to: () => ({ x: SIZE / 2, y: SIZE / 2 }), ok: false, perMmX: 0, perMmY: 0 };
    }
    const inner = SIZE - MARGIN * 2;
    return {
      ok: true,
      perMmX: inner / spanX,
      perMmY: inner / spanY,
      spanX,
      spanY,
      to: (point) => ({
        x: MARGIN + ((point.x - minX) / spanX) * inner,
        // Screen y grows downward, so a higher knee gets a smaller y.
        y: MARGIN + (1 - (point.y - minY) / spanY) * inner,
      }),
    };
  }, [travel]);

  const paths = useMemo(
    () => travel.cycles.map((cycle) => polyline(cycle.points.map(normalise.to))),
    [travel.cycles, normalise],
  );

  const guide = useMemo(() => {
    let total = 0;
    for (let i = 0; i < travel.lateral.length; i += 1) total += travel.lateral[i]!;
    const mean = travel.lateral.length === 0 ? 0 : total / travel.lateral.length;
    return normalise.to({ x: mean, y: 0 }).x;
  }, [travel.lateral, normalise]);

  const at = Math.max(0, Math.min(frame, travel.lateral.length - 1));
  const current = travel.cycles.findIndex((cycle) => at >= cycle.from && at < cycle.to);
  const here = normalise.to({ x: travel.lateral[at] ?? 0, y: travel.height[at] ?? 0 });
  const stroke = travel.side === 'left' ? 'var(--color-side-left)' : 'var(--color-side-right)';

  return (
    <svg
      viewBox={`0 0 ${SIZE} ${SIZE}`}
      className={className}
      role="img"
      aria-label={
        `Frontal-plane path of the ${travel.side} knee over ${travel.cycles.length} pedal ` +
        `revolutions. Medio-lateral travel ${Math.round(travel.excursion)} millimetres, ` +
        `varying ${Math.round(travel.repeatability)} millimetres between revolutions.`
      }
    >
      {/* Vertical guide at the knee's mean lateral position: the line it would
          trace if it tracked perfectly straight up and down. How far the path
          departs from this line, and in which part of the stroke, is what the
          panel is for. */}
      {normalise.ok && (
        <line
          x1={guide}
          y1={MARGIN}
          x2={guide}
          y2={SIZE - MARGIN}
          stroke="var(--color-border)"
          strokeWidth={0.6}
          strokeDasharray="3 3"
        />
      )}

      {/* Every revolution, faint. */}
      <g fill="none" stroke={stroke} strokeOpacity={0.3} strokeWidth={0.9}>
        {paths.map((d, i) => (
          <path key={travel.cycles[i]!.index} d={d} />
        ))}
      </g>

      {/* The one the playhead is in, picked out. */}
      {current >= 0 && paths[current] && (
        <path
          d={paths[current]}
          fill="none"
          stroke={stroke}
          strokeWidth={1.8}
          strokeLinecap="round"
          strokeLinejoin="round"
        />
      )}

      <circle
        cx={here.x}
        cy={here.y}
        r={2.8}
        fill={stroke}
        stroke="var(--color-surface)"
        strokeWidth={1.1}
      />

      {/*
        Two scale bars, because this panel has two scales.

        Everywhere else in the app a picture is drawn to one scale and a single
        bar would do. Here the axes are stretched independently — 30 mm sideways
        against 400 mm up and down, or the path would be a vertical line — so a
        single bar would be a lie in one direction. Showing both makes the
        distortion itself legible: the horizontal bar is visibly worth a tenth
        of the vertical one, which is the fact the reader needs in order to not
        over-read the shape.
      */}
      {normalise.ok && <ScaleBars normalise={normalise} />}
    </svg>
  );
}

function ScaleBars({ normalise }: { normalise: Normalise }) {
  const barX = niceBar(normalise.spanX ?? 0);
  const barY = niceBar(normalise.spanY ?? 0);
  const foot = SIZE - 2;

  return (
    <g fill="var(--color-fg-subtle)" fontSize={5.5} className="tabular-nums">
      <g stroke="var(--color-fg-subtle)" strokeWidth={0.7}>
        <line x1={MARGIN} y1={foot} x2={MARGIN + barX * normalise.perMmX} y2={foot} />
        <line x1={2.5} y1={foot} x2={2.5} y2={foot - barY * normalise.perMmY} />
      </g>
      <text x={MARGIN} y={foot - 1.8}>
        {barX} mm
      </text>
      <text x={5} y={foot - barY * normalise.perMmY + 4} writingMode="vertical-rl">
        {barY} mm
      </text>
    </g>
  );
}
