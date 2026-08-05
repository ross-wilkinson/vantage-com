import { useCallback, useEffect, useRef, useState, useSyncExternalStore } from 'react';

/**
 * Driving the playhead.
 *
 * The animation exists because the numbers this tool produces are numbers about
 * *movement*. A still frame of a pedal stroke tells you almost nothing: the
 * question a fitter is asking — does the rider's mass stay put, or surge fore
 * and aft twice per revolution? — only has an answer over time. So the viewer
 * plays, and everything on screen is driven from one playhead so that the
 * skeleton, the centre of mass and the charts can never disagree about which
 * instant they are showing.
 */

const REDUCED_MOTION_QUERY = '(prefers-reduced-motion: reduce)';

/**
 * Whether the visitor has asked their system for less animation.
 *
 * `useSyncExternalStore` rather than an effect and a piece of state: this is
 * exactly the shape it exists for — a value that lives outside React, can
 * change without React's involvement, and must be read consistently during
 * render. It also gets the server/no-`matchMedia` case right by construction,
 * via the third argument, instead of by a guard that is easy to forget.
 */
export function usePrefersReducedMotion(): boolean {
  const subscribe = useCallback((notify: () => void) => {
    if (typeof window.matchMedia !== 'function') return () => {};
    const query = window.matchMedia(REDUCED_MOTION_QUERY);
    query.addEventListener('change', notify);
    return () => query.removeEventListener('change', notify);
  }, []);

  return useSyncExternalStore(
    subscribe,
    () =>
      typeof window.matchMedia === 'function' && window.matchMedia(REDUCED_MOTION_QUERY).matches,
    () => false,
  );
}

export interface PlaybackOptions {
  /** Number of frames in the capture. */
  readonly frameCount: number;
  /** Samples per second, so playback can run at the speed it was ridden. */
  readonly rate: number;
  /** Start playing as soon as a capture is loaded. Overridden by reduced motion. */
  readonly autoPlay?: boolean;
}

export interface Playback {
  readonly frame: number;
  readonly playing: boolean;
  /** Playback rate as a multiple of real time. */
  readonly speed: number;
  readonly reducedMotion: boolean;
  play(): void;
  pause(): void;
  toggle(): void;
  /** Jump to a frame. Clamped, and stops playback the way a scrub bar does. */
  seek(frame: number): void;
  setSpeed(speed: number): void;
}

/** Ignore gaps longer than this: the tab was backgrounded, not the rider slow. */
const MAX_STEP_S = 0.25;

export const SPEEDS = [0.25, 0.5, 1, 2] as const;

export function usePlayback({ frameCount, rate, autoPlay = true }: PlaybackOptions): Playback {
  const reducedMotion = usePrefersReducedMotion();
  const shouldPlay = autoPlay && !reducedMotion && frameCount > 1;

  const [frame, setFrame] = useState(0);
  const [speed, setSpeed] = useState(1);
  const [playing, setPlaying] = useState(shouldPlay);
  const [loaded, setLoaded] = useState(frameCount);

  /*
   * A new capture resets the playhead. Without this, loading a shorter file
   * while parked near the end of a longer one would leave the playhead past
   * the end — every trajectory read would return undefined and the rider would
   * vanish rather than restart.
   *
   * Adjusted during render rather than in an effect. An effect would render
   * once with the old playhead against the new capture, then immediately render
   * again to correct it — a cascading render, and a frame where the two
   * disagree. React's own guidance is to compare against the previous value and
   * set state during render; it restarts the render before committing anything,
   * so nothing is ever shown in the intermediate state.
   *
   * Reduced motion is honoured here rather than by refusing to animate at all.
   * The request is "do not move things at me unasked", not "never move": the
   * playhead starts still and every control still works, so a visitor who wants
   * the animation can press play and get it.
   */
  if (loaded !== frameCount) {
    setLoaded(frameCount);
    setFrame(0);
    setPlaying(shouldPlay);
  }

  /*
   * The loop advances by *elapsed time*, not one frame per callback.
   *
   * Counting callbacks would tie playback speed to the display: the same
   * capture would run at half speed on a 60 Hz laptop and full speed on a
   * 120 Hz one, and the cadence read off the screen would be a property of the
   * monitor. Accumulating real elapsed seconds and converting to frames means
   * one second of wall clock is one second of capture on any display, and the
   * fractional remainder is carried rather than discarded so slow speeds do not
   * quietly round down to a standstill.
   */
  const carry = useRef(0);
  useEffect(() => {
    if (!playing || frameCount < 2) return;

    let handle = 0;
    let last = performance.now();
    carry.current = 0;

    const tick = (now: number) => {
      const elapsed = Math.min((now - last) / 1000, MAX_STEP_S);
      last = now;
      carry.current += elapsed * rate * speed;

      const whole = Math.floor(carry.current);
      if (whole > 0) {
        carry.current -= whole;
        setFrame((current) => (current + whole) % frameCount);
      }
      handle = requestAnimationFrame(tick);
    };

    handle = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(handle);
  }, [playing, frameCount, rate, speed]);

  const seek = useCallback(
    (next: number) => {
      setPlaying(false);
      setFrame(Math.max(0, Math.min(frameCount - 1, Math.round(next))));
    },
    [frameCount],
  );

  const play = useCallback(() => setPlaying(frameCount > 1), [frameCount]);
  const pause = useCallback(() => setPlaying(false), []);
  const toggle = useCallback(() => setPlaying((p) => !p && frameCount > 1), [frameCount]);

  return {
    // Guards the render between a new capture arriving and the effect above
    // running, when `frame` still belongs to the previous file.
    frame: Math.min(frame, Math.max(0, frameCount - 1)),
    playing,
    speed,
    reducedMotion,
    play,
    pause,
    toggle,
    seek,
    setSpeed,
  };
}
