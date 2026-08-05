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
 */

export interface BalanceChartProps {
  readonly time: Float64Array;
  readonly com2bb: Float64Array;
  readonly mean: number;
  readonly frame: number;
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

export function BalanceChart({ time, com2bb, mean, frame, onSeek, className }: BalanceChartProps) {
  const { data, stride } = useMemo(() => {
    const step = Math.max(1, Math.ceil(com2bb.length / MAX_POINTS));
    const points: { t: number; value: number; frame: number }[] = [];
    for (let i = 0; i < com2bb.length; i += step) {
      points.push({ t: time[i]!, value: com2bb[i]!, frame: i });
    }
    return { data: points, stride: step };
  }, [time, com2bb]);

  const at = Math.max(0, Math.min(frame, com2bb.length - 1));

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
            width={48}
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
          <ReferenceLine
            y={mean}
            stroke="var(--color-accent)"
            strokeDasharray="6 4"
            strokeOpacity={0.7}
          />
          {/* The playhead. `ifOverflow="extendDomain"` is deliberately not set:
              it must never widen the axis, or scrubbing would make the chart
              breathe. */}
          <ReferenceLine x={time[at]} stroke="var(--color-fg-muted)" strokeWidth={1.5} />
          <Line
            type="monotone"
            dataKey="value"
            stroke="var(--color-accent)"
            strokeWidth={1.8}
            dot={false}
            isAnimationActive={false}
          />
        </LineChart>
      </ResponsiveContainer>
    </div>
  );
}
