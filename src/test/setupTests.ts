import '@testing-library/jest-dom/vitest';
import { beforeEach } from 'vitest';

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
