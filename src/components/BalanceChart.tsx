import { useMemo } from 'react';
import {
  CartesianGrid,
  Line,
  LineChart,
  ReferenceLine,
  ResponsiveContainer,
  XAxis,
  YAxis,
} from 'recharts';
import type { BikeGeometry } from '../model/wheelLoad.ts';

/**
 * Fore-aft balance over time, with the playhead the rest of the view is on.
 *
 * The chart and the rider are two views of one instant, and the playhead is
 * what says so. Watching the dot climb the curve while the rider's leg comes
 * over the top is how the number stops being a number: it is the moment you can
 * see *that* the mass surges forward, and see *when*.
 *
 * The mean is drawn as a reference line because it is the headline figure — the
 * single number a fitter writes down — and a chart that showed the wobble
 * without showing what it averages to would bury the answer in its own detail.
 *
 * **Two axes, one line.** The right-hand axis reads the same curve as the share
 * of the rider's weight carried by the front wheel. It is a second axis rather
 * than a second series because that is what it honestly is: the wheel split is
 * an affine function of the fore-aft position — a lever arm divided by a
 * wheelbase — so plotting it as its own line would draw a curve identical in
 * every feature to the one already there and invite the reader to look for a
 * relationship between them. There is no relationship to find. They are the
 * same measurement in different units, and a shared axis says so.
 *
 * Both axes are given the same domain and the same tick positions, and differ
 * only in how those ticks are labelled. Letting each pick its own would leave
 * two sets of gridlines that almost line up, which is worse than either alone.
 */

export interface BalanceChartProps {
  readonly time: Float64Array;
  readonly com2bb: Float64Array;
  readonly mean: number;
  readonly frame: number;
  /** Geometry for the second axis: the same curve, read as wheel load. */
  readonly bike: BikeGeometry;
  /** Called when the user clicks or drags on the chart to scrub. */
  readonly onSeek?: (frame: number) => void;
  readonly className?: string;
}

/**
 * One point per pixel is plenty; a 30-second capture at 200 Hz is 6000 samples.
 *
 * Recharts renders an SVG element per point, so handing it everything would
 * build six thousand nodes to fill about six hundred pixels — most of them
 * landing on top of each other. Striding keeps the shape and the extremes,
 * because the signal is smooth at this scale: it is a body moving, not a spike
 * train, so nothing is hiding between samples.
 */
const MAX_POINTS = 900;

/**
 * A domain on round numbers, and the ticks to go with it.
 *
 * Computed here rather than left to Recharts because two axes have to share
 * them exactly. Recharts picks pleasant ticks per axis, and two axes given the
 * same data would each pick their own — producing gridlines a pixel or two
 * apart, which reads as a rendering fault rather than as two scales.
 */
function axis(lo: number, hi: number): { domain: [number, number]; ticks: number[] } {
  const step = niceStep((hi - lo) / 4 || 1);
  const from = Math.floor(lo / step) * step;
  const to = Math.ceil(hi / step) * step;
  const ticks: number[] = [];
  // Accumulated in integer steps: adding `step` repeatedly to a float would
  // drift, and a tick at 59.999999 formats as 60 but does not equal the domain.
  for (let i = 0; from + i * step <= to + step / 2; i += 1) ticks.push(from + i * step);
  return { domain: [from, to], ticks };
}

function niceStep(target: number): number {
  const decade = 10 ** Math.floor(Math.log10(target));
  for (const step of [1, 2, 5]) {
    if (step * decade >= target) return step * decade;
  }
  return 10 * decade;
}

export function BalanceChart({
  time,
  com2bb,
  mean,
  frame,
  bike,
  onSeek,
  className,
}: BalanceChartProps) {
  const { data, stride, domain, ticks } = useMemo(() => {
    const step = Math.max(1, Math.ceil(com2bb.length / MAX_POINTS));
    const points: { t: number; value: number; frame: number }[] = [];
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < com2bb.length; i += step) {
      points.push({ t: time[i]!, value: com2bb[i]!, frame: i });
      lo = Math.min(lo, com2bb[i]!);
      hi = Math.max(hi, com2bb[i]!);
    }
    if (!Number.isFinite(lo)) {
      lo = 0;
      hi = 1;
    }
    return { data: points, stride: step, ...axis(lo, hi) };
  }, [time, com2bb]);

  const at = Math.max(0, Math.min(frame, com2bb.length - 1));
  const frontShare = (mm: number) => ((mm + bike.bbToRearAxle) / bike.wheelbase) * 100;

  return (
    <div className={className}>
      <ResponsiveContainer width="100%" height="100%">
        <LineChart
          data={data}
          margin={{ top: 8, right: 12, bottom: 4, left: 4 }}
          // Recharts types this index as `number | TooltipIndex | null`, so it
          // is narrowed rather than asserted: a string index would otherwise
          // multiply into `NaN` and seek the playhead nowhere.
          onClick={(state) => {
            const index = state.activeTooltipIndex;
            if (onSeek && typeof index === 'number') onSeek(index * stride);
          }}
        >
          <CartesianGrid stroke="var(--color-border)" strokeDasharray="3 3" vertical={false} />
          <XAxis
            dataKey="t"
            type="number"
            domain={['dataMin', 'dataMax']}
            tickFormatter={(value: number) => `${value.toFixed(0)}s`}
            stroke="var(--color-fg-subtle)"
            tick={{ fontSize: 11 }}
            tickLine={false}
          />
          <YAxis
            yAxisId="mm"
            width={48}
            domain={domain}
            ticks={ticks}
            stroke="var(--color-fg-subtle)"
            tick={{ fontSize: 11 }}
            tickLine={false}
            tickFormatter={(value: number) => `${value.toFixed(0)}`}
            label={{
              value: 'mm',
              position: 'insideTopLeft',
              fill: 'var(--color-fg-subtle)',
              fontSize: 11,
            }}
          />
          {/* The same scale, relabelled — see the note at the top of this file. */}
          <YAxis
            yAxisId="load"
            orientation="right"
            width={52}
            domain={domain}
            ticks={ticks}
            stroke="var(--color-fg-subtle)"
            tick={{ fontSize: 11 }}
            tickLine={false}
            tickFormatter={(value: number) => `${frontShare(value).toFixed(0)}%`}
            label={{
              value: 'front',
              position: 'insideTopRight',
              fill: 'var(--color-fg-subtle)',
              fontSize: 11,
            }}
          />
          <ReferenceLine
            yAxisId="mm"
            y={mean}
            stroke="var(--color-accent)"
            strokeDasharray="6 4"
            strokeOpacity={0.7}
          />
          {/* The playhead. `ifOverflow="extendDomain"` is deliberately not set:
              it must never widen the axis, or scrubbing would make the chart
              breathe. */}
          <ReferenceLine
            yAxisId="mm"
            x={time[at]}
            stroke="var(--color-fg-muted)"
            strokeWidth={1.5}
          />
          <Line
            yAxisId="mm"
            type="monotone"
            dataKey="value"
            stroke="var(--color-accent)"
            strokeWidth={1.8}
            dot={false}
            isAnimationActive={false}
          />
          {/* Recharts only lays out an axis that some series is bound to, so the
              wheel-load axis needs one even though the whole point is that it
              describes the line already drawn. This one is the same data with
              no stroke: it registers the axis and paints nothing. */}
          <Line
            yAxisId="load"
            dataKey="value"
            stroke="none"
            dot={false}
            activeDot={false}
            isAnimationActive={false}
          />
        </LineChart>
      </ResponsiveContainer>
    </div>
  );
}
