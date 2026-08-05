import { render, screen } from '@testing-library/react';
import { describe, expect, it } from 'vitest';
import { DEFAULT_BIKE } from '../model/wheelLoad.ts';
import { BalanceChart } from './BalanceChart.tsx';

/*
 * Recharts measures its own container, and jsdom computes no layout at all, so
 * `ResponsiveContainer` would render nothing and every assertion here would
 * pass against an empty div. The size stub and the ResizeObserver that make
 * this file capable of failing live in `src/test/setupTests.ts`, applied to
 * every test — deliberately in one place, because patching a prototype from
 * inside a test file leaks into whichever file the worker runs next.
 */

const time = Float64Array.from({ length: 200 }, (_, i) => i / 200);
const com2bb = Float64Array.from({ length: 200 }, (_, i) => 60 + 10 * Math.sin(i / 8));

function chart() {
  return render(
    <BalanceChart
      time={time}
      com2bb={com2bb}
      mean={60}
      frame={0}
      bike={DEFAULT_BIKE}
      className="h-56 w-full"
    />,
  );
}

describe('BalanceChart', () => {
  it('draws the fore-aft trace in millimetres', () => {
    chart();
    expect(screen.getByText('mm')).toBeInTheDocument();
    expect(screen.getByText('60')).toBeInTheDocument();
  });

  /*
   * The second axis is the whole reason this component takes a bicycle. A road
   * position sits a little behind the midpoint of the wheelbase, so the front
   * wheel reads somewhere in the forties.
   */
  it('reads the same trace as the share on the front wheel', () => {
    chart();
    expect(screen.getByText('front')).toBeInTheDocument();
    expect(screen.getAllByText(/^4\d%$/).length).toBeGreaterThan(0);
  });

  /*
   * Two axes given the same data each pick their own pleasant round numbers,
   * leaving two sets of gridlines a pixel or two apart — which reads as a
   * rendering fault rather than as two scales. They must share tick positions
   * exactly, and the only way to see that is to count them.
   */
  it('puts the two axes on the same gridlines', () => {
    const { container } = chart();
    const ticks = [...container.querySelectorAll('.recharts-cartesian-axis-tick-value')];
    const left = ticks.filter((t) => /^-?\d+$/.test(t.textContent ?? ''));
    const right = ticks.filter((t) => (t.textContent ?? '').endsWith('%'));
    expect(right.length).toBe(left.length);
    expect(left.length).toBeGreaterThan(2);
  });
});
