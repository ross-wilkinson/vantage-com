import '@testing-library/jest-dom/vitest';
import { configure } from '@testing-library/react';
import { beforeEach } from 'vitest';

/*
 * Testing Library gives `findBy*` one second to settle. That is generous for a
 * component and tight for this page: dropping a capture runs the entire model —
 * parse, resample, sixteen segments, a circle fit, energy over several thousand
 * samples — before React has anything to render, and the suite runs its files
 * in parallel across every core the machine has.
 *
 * The result was a test that passed alone and failed about one run in three
 * alongside its neighbours, which is the worst possible outcome: nobody trusts
 * a suite that cries wolf, and a real failure hiding among flakes goes unread.
 *
 * Four seconds is not papering over slowness. The work genuinely takes tens of
 * milliseconds; what varies is how long this file waits for a core. A timeout
 * should be long enough that only a *hang* trips it, and the guard against
 * genuine slowness is a benchmark, not an impatient assertion.
 */
configure({ asyncUtilTimeout: 4000 });

// HashRouter reads the real jsdom window.location, which otherwise persists
// across tests within a file (each test only remounts the React tree, not the
// browser location) -- reset it so every test starts at "/".
beforeEach(() => {
  window.location.hash = '';
});

// jsdom never computes layout (every element reports clientWidth/Height of 0)
// and has no ResizeObserver at all. Recharts' <ResponsiveContainer> waits for a
// ResizeObserver callback reporting a non-zero size before rendering children,
// so without this stub every chart test would silently assert against an empty
// <div>. The stub reports a fixed, plausible size synchronously on observe().
Object.defineProperty(HTMLElement.prototype, 'clientWidth', { configurable: true, value: 600 });
Object.defineProperty(HTMLElement.prototype, 'clientHeight', { configurable: true, value: 400 });

class ResizeObserverStub implements ResizeObserver {
  #callback: ResizeObserverCallback;

  constructor(callback: ResizeObserverCallback) {
    this.#callback = callback;
  }

  observe(target: Element) {
    const { clientWidth, clientHeight } = target as HTMLElement;
    const entry = {
      target,
      contentRect: {
        width: clientWidth,
        height: clientHeight,
        top: 0,
        left: 0,
        bottom: 0,
        right: 0,
        x: 0,
        y: 0,
      },
    } as ResizeObserverEntry;
    this.#callback([entry], this);
  }

  unobserve() {}
  disconnect() {}
}

globalThis.ResizeObserver ??= ResizeObserverStub;
