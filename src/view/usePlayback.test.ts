import { act, renderHook } from '@testing-library/react';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { usePlayback, usePrefersReducedMotion } from './usePlayback.ts';

/**
 * Time and animation frames are both faked here, and driven together, so a test
 * can say "advance one second" and mean it.
 */
let now = 0;
let callbacks: Map<number, FrameRequestCallback>;
let nextHandle: number;

function advance(seconds: number, steps = 6) {
  for (let i = 0; i < steps; i += 1) {
    now += (seconds * 1000) / steps;
    const due = [...callbacks.entries()];
    callbacks.clear();
    act(() => {
      for (const [, callback] of due) callback(now);
    });
  }
}

function setReducedMotion(matches: boolean) {
  vi.stubGlobal(
    'matchMedia',
    vi.fn((query: string) => ({
      matches,
      media: query,
      addEventListener: vi.fn(),
      removeEventListener: vi.fn(),
      addListener: vi.fn(),
      removeListener: vi.fn(),
      dispatchEvent: vi.fn(),
      onchange: null,
    })),
  );
}

beforeEach(() => {
  now = 0;
  callbacks = new Map();
  nextHandle = 1;
  vi.stubGlobal('performance', { now: () => now });
  vi.stubGlobal('requestAnimationFrame', (callback: FrameRequestCallback) => {
    const handle = nextHandle++;
    callbacks.set(handle, callback);
    return handle;
  });
  vi.stubGlobal('cancelAnimationFrame', (handle: number) => {
    callbacks.delete(handle);
  });
  setReducedMotion(false);
});

afterEach(() => {
  vi.unstubAllGlobals();
});

describe('usePlayback', () => {
  const options = { frameCount: 400, rate: 200 };

  it('starts at the first frame and plays by default', () => {
    const { result } = renderHook(() => usePlayback(options));
    expect(result.current.frame).toBe(0);
    expect(result.current.playing).toBe(true);
  });

  /*
   * The headline property: playback runs at the speed the capture was ridden.
   * One second of wall clock is `rate` frames, so a fitter counting pedal
   * strokes on screen counts the cadence the rider actually turned.
   */
  it('advances at the capture rate, in real time', () => {
    const { result } = renderHook(() => usePlayback(options));
    advance(1);
    expect(result.current.frame).toBeCloseTo(200, -1);
  });

  /*
   * And it must do so *regardless of the display*. Counting one frame per
   * animation callback would run this capture at half speed on a 60 Hz screen
   * and full speed on a 120 Hz one -- the cadence on screen would be a property
   * of the monitor. Same elapsed time, wildly different callback counts, same
   * answer.
   */
  it('lands in the same place however often the display refreshes', () => {
    const slow = renderHook(() => usePlayback(options));
    advance(1, 30);
    const sixty = slow.result.current.frame;

    now = 0;
    callbacks.clear();
    const fast = renderHook(() => usePlayback(options));
    advance(1, 120);
    expect(fast.result.current.frame).toBeCloseTo(sixty, -1);
  });

  it('honours the speed multiplier', () => {
    const { result } = renderHook(() => usePlayback(options));
    act(() => result.current.setSpeed(0.5));
    advance(1);
    expect(result.current.frame).toBeCloseTo(100, -1);
  });

  /*
   * At a quarter speed the playhead moves less than one frame per callback.
   * Discarding the fraction each time rather than carrying it would round every
   * step down to zero and the rider would sit perfectly still.
   */
  it('still moves at speeds below one frame per callback', () => {
    const { result } = renderHook(() => usePlayback({ frameCount: 400, rate: 30 }));
    act(() => result.current.setSpeed(0.25));
    advance(2, 120);
    expect(result.current.frame).toBeGreaterThan(5);
  });

  it('loops back to the start rather than stopping at the end', () => {
    const { result } = renderHook(() => usePlayback({ frameCount: 100, rate: 200 }));
    advance(1);
    expect(result.current.frame).toBeLessThan(100);
    expect(result.current.playing).toBe(true);
  });

  /*
   * A backgrounded tab delivers no animation frames, then one with a huge
   * elapsed time. Without a cap the playhead would leap an arbitrary distance
   * on return -- so the capture is treated as paused across the gap.
   */
  it('does not leap forward after the tab was backgrounded', () => {
    const { result } = renderHook(() => usePlayback(options));
    advance(0.1, 1);
    const before = result.current.frame;
    advance(120, 1);
    expect(result.current.frame - before).toBeLessThan(200);
  });

  it('pauses, resumes and toggles', () => {
    const { result } = renderHook(() => usePlayback(options));
    act(() => result.current.pause());
    expect(result.current.playing).toBe(false);

    const parked = result.current.frame;
    advance(1);
    expect(result.current.frame).toBe(parked);

    act(() => result.current.toggle());
    expect(result.current.playing).toBe(true);
    advance(0.5);
    expect(result.current.frame).not.toBe(parked);
  });

  it('seeks to a frame and stops, the way dragging a scrub bar does', () => {
    const { result } = renderHook(() => usePlayback(options));
    act(() => result.current.seek(137));
    expect(result.current.frame).toBe(137);
    expect(result.current.playing).toBe(false);
  });

  it('clamps a seek to the capture', () => {
    const { result } = renderHook(() => usePlayback(options));
    act(() => result.current.seek(-40));
    expect(result.current.frame).toBe(0);
    act(() => result.current.seek(99999));
    expect(result.current.frame).toBe(399);
  });

  /*
   * Loading a shorter capture while parked near the end of a longer one must
   * not leave the playhead past the end of the new data: every trajectory read
   * would return undefined and the rider would vanish instead of restarting.
   */
  it('returns to the start when a new capture is loaded', () => {
    const { result, rerender } = renderHook((props: { frameCount: number }) =>
      usePlayback({ ...options, ...props }),
    );
    act(() => result.current.seek(390));
    expect(result.current.frame).toBe(390);

    rerender({ frameCount: 50 });
    expect(result.current.frame).toBe(0);
  });

  it('never reports a frame outside a capture', () => {
    const { result } = renderHook(() => usePlayback({ frameCount: 1, rate: 200 }));
    advance(1);
    expect(result.current.frame).toBe(0);
    expect(result.current.playing).toBe(false);
  });

  it('refuses to play a capture with nothing to show', () => {
    const { result } = renderHook(() => usePlayback({ frameCount: 0, rate: 200 }));
    act(() => result.current.play());
    expect(result.current.playing).toBe(false);
    expect(result.current.frame).toBe(0);
  });
});

describe('reduced motion', () => {
  /*
   * "Reduce motion" is a request not to be moved at unexpectedly, not a ban on
   * animation. So the playhead starts still and every control still works --
   * a visitor who wants to watch the stroke can press play and get it. Removing
   * the feature would take the analysis away rather than the surprise.
   */
  it('does not start playing on its own', () => {
    setReducedMotion(true);
    const { result } = renderHook(() => usePlayback({ frameCount: 400, rate: 200 }));
    expect(result.current.playing).toBe(false);
    expect(result.current.reducedMotion).toBe(true);
    advance(1);
    expect(result.current.frame).toBe(0);
  });

  it('still plays when the visitor asks for it', () => {
    setReducedMotion(true);
    const { result } = renderHook(() => usePlayback({ frameCount: 400, rate: 200 }));
    act(() => result.current.play());
    advance(1);
    expect(result.current.frame).toBeGreaterThan(0);
  });

  it('reports no preference when the browser cannot be asked', () => {
    vi.stubGlobal('matchMedia', undefined);
    const { result } = renderHook(() => usePrefersReducedMotion());
    expect(result.current).toBe(false);
  });
});
