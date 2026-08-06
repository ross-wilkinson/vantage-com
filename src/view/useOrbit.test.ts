import { act, renderHook } from '@testing-library/react';
import { describe, expect, it, vi } from 'vitest';
import type { KeyboardEvent, PointerEvent } from 'react';
import { detentsFor, DETENT_SNAP } from './projection.ts';

const DETENTS = detentsFor('left');
import { useOrbit } from './useOrbit.ts';

/** A pointer event carrying just the parts the hook reads. */
function pointer(x: number, y: number, overrides: Record<string, unknown> = {}) {
  const target = {
    setPointerCapture: vi.fn(),
    releasePointerCapture: vi.fn(),
    hasPointerCapture: vi.fn(() => true),
  };
  return {
    button: 0,
    ctrlKey: false,
    metaKey: false,
    pointerId: 1,
    clientX: x,
    clientY: y,
    currentTarget: target,
    ...overrides,
  } as unknown as PointerEvent<Element>;
}

function key(name: string, shiftKey = false) {
  return { key: name, shiftKey, preventDefault: vi.fn() } as unknown as KeyboardEvent<Element>;
}

describe('useOrbit', () => {
  it('starts in the sagittal plane', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    expect(result.current.camera).toEqual(DETENTS[0]!.camera);
    expect(result.current.plane?.id).toBe('sagittal');
  });

  it('orbits while the pointer drags', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.handlers.onPointerDown(pointer(0, 0)));
    expect(result.current.dragging).toBe(true);
    act(() => result.current.handlers.onPointerMove(pointer(100, 0)));
    expect(result.current.camera.azimuth).not.toBe(0);
  });

  /*
   * Angles are taken from where the drag started, not accumulated from each
   * move. Accumulating would let rounding and any dropped event drift the
   * camera away from the pointer over a long drag â€” so the same gesture
   * delivered in one big step and in many small ones must land identically.
   */
  it('lands in the same place however the drag is delivered', () => {
    const coarse = renderHook(() => useOrbit(DETENTS));
    act(() => coarse.result.current.handlers.onPointerDown(pointer(0, 0)));
    act(() => coarse.result.current.handlers.onPointerMove(pointer(240, 60)));
    const inOneStep = coarse.result.current.camera;

    const fine = renderHook(() => useOrbit(DETENTS));
    act(() => fine.result.current.handlers.onPointerDown(pointer(0, 0)));
    for (let i = 1; i <= 40; i += 1) {
      act(() => fine.result.current.handlers.onPointerMove(pointer(i * 6, i * 1.5)));
    }
    expect(fine.result.current.camera.azimuth).toBeCloseTo(inOneStep.azimuth, 12);
    expect(fine.result.current.camera.elevation).toBeCloseTo(inOneStep.elevation, 12);
  });

  /*
   * Snapping happens on release. Snapping during the drag would pull the view
   * out from under the pointer, which reads as a glitch rather than as help.
   */
  it('does not snap mid-drag, and does on release', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    const nudge = (DETENT_SNAP * 0.5) / 0.008;
    act(() => result.current.handlers.onPointerDown(pointer(0, 0)));
    act(() => result.current.handlers.onPointerMove(pointer(-nudge, 0)));
    expect(result.current.camera.azimuth).not.toBe(0);

    act(() => result.current.handlers.onPointerUp(pointer(-nudge, 0)));
    expect(result.current.camera.azimuth).toBe(0);
    expect(result.current.dragging).toBe(false);
  });

  it('leaves the camera where it was dropped when it is not near a plane', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.handlers.onPointerDown(pointer(0, 0)));
    act(() => result.current.handlers.onPointerMove(pointer(-80, 0)));
    const dropped = result.current.camera;
    act(() => result.current.handlers.onPointerUp(pointer(-80, 0)));
    expect(result.current.camera).toEqual(dropped);
    expect(result.current.plane).toBeUndefined();
  });

  it('ignores clicks that belong to the browser', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    for (const event of [
      pointer(0, 0, { button: 2 }),
      pointer(0, 0, { ctrlKey: true }),
      pointer(0, 0, { metaKey: true }),
    ]) {
      act(() => result.current.handlers.onPointerDown(event));
      expect(result.current.dragging).toBe(false);
    }
    // And a move with no drag in progress must do nothing at all.
    act(() => result.current.handlers.onPointerMove(pointer(500, 500)));
    expect(result.current.camera).toEqual(DETENTS[0]!.camera);
  });

  it('recovers when the pointer is cancelled out from under it', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.handlers.onPointerDown(pointer(0, 0)));
    act(() => result.current.handlers.onPointerMove(pointer(-30, 0)));
    act(() => result.current.handlers.onPointerCancel(pointer(-30, 0)));
    expect(result.current.dragging).toBe(false);

    // The drag ended where it ended â€” 14 degrees out is well past the snap, so
    // the camera stays put. What matters is that later moves are ignored
    // rather than continuing to steer a drag nobody is holding.
    const settled = result.current.camera;
    act(() => result.current.handlers.onPointerMove(pointer(900, 900)));
    expect(result.current.camera).toEqual(settled);
  });

  /*
   * The camera must not roll past straight up or straight down. Beyond those
   * the horizon inverts and the picture is upside down, which no anatomical
   * view calls for.
   */
  it('will not tip past overhead', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.handlers.onPointerDown(pointer(0, 0)));
    act(() => result.current.handlers.onPointerMove(pointer(0, -5000)));
    expect(result.current.camera.elevation).toBeCloseTo(Math.PI / 2, 12);
    act(() => result.current.handlers.onPointerMove(pointer(0, 5000)));
    expect(result.current.camera.elevation).toBeCloseTo(-Math.PI / 2, 12);
  });

  describe('keyboard', () => {
    it('orbits with the arrow keys', () => {
      const { result } = renderHook(() => useOrbit(DETENTS));
      act(() => result.current.handlers.onKeyDown(key('ArrowRight')));
      expect(result.current.camera.azimuth).toBeCloseTo((15 * Math.PI) / 180, 12);
      act(() => result.current.handlers.onKeyDown(key('ArrowLeft')));
      expect(result.current.camera.azimuth).toBeCloseTo(0, 12);
    });

    it('refines the step with shift held', () => {
      const { result } = renderHook(() => useOrbit(DETENTS));
      act(() => result.current.handlers.onKeyDown(key('ArrowRight', true)));
      expect(result.current.camera.azimuth).toBeCloseTo((2 * Math.PI) / 180, 12);
    });

    it('jumps to a plane with the number keys', () => {
      const { result } = renderHook(() => useOrbit(DETENTS));
      act(() => result.current.handlers.onKeyDown(key('2')));
      expect(result.current.plane?.id).toBe('frontal');
      act(() => result.current.handlers.onKeyDown(key('3')));
      expect(result.current.plane?.id).toBe('transverse');
      act(() => result.current.handlers.onKeyDown(key('Home')));
      expect(result.current.plane?.id).toBe('sagittal');
    });

    it('leaves other keys to the browser', () => {
      const { result } = renderHook(() => useOrbit(DETENTS));
      const event = key('Tab');
      act(() => result.current.handlers.onKeyDown(event));
      expect(event.preventDefault).not.toHaveBeenCalled();
      expect(result.current.camera).toEqual(DETENTS[0]!.camera);
    });

    it('claims the keys it does handle, so the page does not also scroll', () => {
      const { result } = renderHook(() => useOrbit(DETENTS));
      for (const name of ['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown', 'Home', '1']) {
        const event = key(name);
        act(() => result.current.handlers.onKeyDown(event));
        expect(event.preventDefault).toHaveBeenCalled();
      }
    });
  });

  it('goes straight to a plane on request', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.goTo(DETENTS[2]!));
    expect(result.current.camera).toEqual(DETENTS[2]!.camera);
    expect(result.current.plane?.id).toBe('transverse');
  });

  /*
   * The label under the view names an anatomical plane, so it must be absent
   * whenever the camera is not actually in one. Reporting "Frontal" for a view
   * five degrees off would be the picture claiming a measurement it is not
   * making.
   */
  it('reports no plane when the camera is between them', () => {
    const { result } = renderHook(() => useOrbit(DETENTS));
    act(() => result.current.handlers.onKeyDown(key('ArrowRight')));
    expect(result.current.plane).toBeUndefined();
  });

  /*
   * A capture filmed from the other side puts the sagittal plane half a turn
   * from where it was. The camera is state, and state initialised from a prop
   * keeps its first value forever unless something says otherwise — so without
   * these, loading a drive-side capture after a non-drive-side one left the
   * camera on the far side of the new rider, with the bike pointing backwards
   * and the reconstruction drawn over the limb it was invented from.
   *
   * It reads as the previous file bleeding into the new one, which is why it is
   * worth naming precisely: nothing leaks between captures. One piece of state
   * outlived the thing it was derived from.
   */
  describe('when the capture changes sides', () => {
    const OTHER = detentsFor('right');

    it('follows the planes to where they have moved', () => {
      const { result, rerender } = renderHook(({ detents }) => useOrbit(detents), {
        initialProps: { detents: DETENTS },
      });
      expect(result.current.camera).toEqual(DETENTS[0]!.camera);

      rerender({ detents: OTHER });

      expect(result.current.camera).toEqual(OTHER[0]!.camera);
      expect(result.current.plane?.id).toBe('sagittal');
    });

    /*
     * The plane travels, not the angle. Someone reading fore-aft travel from
     * above who loads the next capture wants that view, not to be sent back to
     * sagittal.
     *
     * Checked on the top view rather than the frontal one on purpose. Frontal
     * is a quarter turn whichever side was filmed, so a test written against it
     * passes whether or not the camera follows anything — which is the same
     * trap as the spindle test that named the measured foot and asserted the
     * left one. The transverse detent genuinely moves with the capture, so it
     * can tell the two behaviours apart.
     */
    it('stays in the plane the viewer had chosen', () => {
      const { result, rerender } = renderHook(({ detents }) => useOrbit(detents), {
        initialProps: { detents: DETENTS },
      });
      act(() => result.current.goTo(DETENTS[2]!));
      expect(DETENTS[2]!.camera).not.toEqual(OTHER[2]!.camera);

      rerender({ detents: OTHER });

      expect(result.current.plane?.id).toBe('transverse');
      expect(result.current.camera).toEqual(OTHER[2]!.camera);
    });

    /* A camera between planes has named nothing worth preserving. */
    it('goes home from a free orbit', () => {
      const { result, rerender } = renderHook(({ detents }) => useOrbit(detents), {
        initialProps: { detents: DETENTS },
      });
      act(() => result.current.handlers.onKeyDown(key('ArrowRight')));
      expect(result.current.plane).toBeUndefined();

      rerender({ detents: OTHER });

      expect(result.current.camera).toEqual(OTHER[0]!.camera);
    });

    /*
     * Another capture from the same side is the same set of planes, so the
     * camera stays put: comparing two riders from one chosen angle is worth
     * more than the reset.
     */
    it('leaves the camera alone when the planes have not moved', () => {
      const { result, rerender } = renderHook(({ detents }) => useOrbit(detents), {
        initialProps: { detents: DETENTS },
      });
      act(() => result.current.handlers.onKeyDown(key('ArrowRight')));
      const orbited = result.current.camera;

      rerender({ detents: DETENTS });

      expect(result.current.camera).toEqual(orbited);
    });
  });
});
