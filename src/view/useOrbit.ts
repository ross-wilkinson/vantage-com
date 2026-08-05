import { useCallback, useRef, useState, type PointerEvent, type KeyboardEvent } from 'react';
import {
  clampElevation,
  DETENT_SNAP,
  nearestDetent,
  snapCamera,
  type Camera,
  type Detent,
} from './projection.ts';

/**
 * Dragging the camera around the rider.
 *
 * The interaction is deliberately not a free-flying 3D camera. There are three
 * angles worth measuring from — the anatomical planes — and everything between
 * them is for orientation: seeing that the dashed limb really is on the far
 * side, that the trunk has depth, that this is a body and not a stick diagram.
 *
 * So the orbit is continuous but the useful positions have detents, the way a
 * good dial does. You can stop anywhere; you land exactly on the three that
 * matter without aiming. And the view only claims to be in an anatomical plane
 * when it genuinely is, because the label under it is a claim about what is
 * being measured, not a description of roughly where the camera is pointing.
 */

/** Radians of rotation per pixel dragged. A full turn is about 800 px. */
const SENSITIVITY = 0.008;

/** Keyboard steps, in degrees, for coarse and fine adjustment. */
const STEP = (15 * Math.PI) / 180;
const FINE_STEP = (2 * Math.PI) / 180;

export interface Orbit {
  readonly camera: Camera;
  /** The plane the view is currently in, if it is in one. */
  readonly plane: Detent | undefined;
  readonly dragging: boolean;
  goTo(detent: Detent): void;
  readonly handlers: {
    onPointerDown(event: PointerEvent<Element>): void;
    onPointerMove(event: PointerEvent<Element>): void;
    onPointerUp(event: PointerEvent<Element>): void;
    onPointerCancel(event: PointerEvent<Element>): void;
    onKeyDown(event: KeyboardEvent<Element>): void;
  };
}

/**
 * `detents` comes from the capture, not from a constant, because where the
 * anatomical planes sit depends on which side was filmed — see `detentsFor`.
 * The home position is the first of them, which is the sagittal view from the
 * side the camera stood on.
 */
export function useOrbit(detents: readonly Detent[]): Orbit {
  const home = detents[0]!.camera;
  const [camera, setCamera] = useState<Camera>(home);
  const [dragging, setDragging] = useState(false);
  const from = useRef<{ x: number; y: number; camera: Camera } | undefined>(undefined);

  const onPointerDown = useCallback(
    (event: PointerEvent<Element>) => {
      // Only the primary button, and never a modified click: those belong to
      // the browser (text selection, context menus, accessibility tooling).
      if (event.button !== 0 || event.ctrlKey || event.metaKey) return;
      event.currentTarget.setPointerCapture(event.pointerId);
      from.current = { x: event.clientX, y: event.clientY, camera };
      setDragging(true);
    },
    [camera],
  );

  const onPointerMove = useCallback((event: PointerEvent<Element>) => {
    const start = from.current;
    if (start === undefined) return;
    /*
     * Angles accumulate from where the drag *started*, not from the last move
     * event. Integrating deltas would let rounding and any dropped event drift
     * the camera away from the pointer over a long drag, so letting go and
     * grabbing again would be the only way to resynchronise.
     */
    setCamera({
      azimuth: start.camera.azimuth - (event.clientX - start.x) * SENSITIVITY,
      elevation: clampElevation(start.camera.elevation - (event.clientY - start.y) * SENSITIVITY),
    });
  }, []);

  const release = useCallback(
    (event: PointerEvent<Element>) => {
      if (from.current === undefined) return;
      if (event.currentTarget.hasPointerCapture(event.pointerId)) {
        event.currentTarget.releasePointerCapture(event.pointerId);
      }
      from.current = undefined;
      setDragging(false);
      // Snap on release rather than during the drag: a view that jumped out from
      // under the pointer mid-drag would feel broken rather than helpful.
      setCamera((c) => snapCamera(c, detents));
    },
    [detents],
  );

  const goTo = useCallback((detent: Detent) => setCamera(detent.camera), []);

  /*
   * Keyboard control is not an accessibility afterthought here — it is the only
   * way to hit an exact angle, and the only way to use this at all without a
   * pointer. Arrows orbit, shift refines, the number keys jump to the planes,
   * and Home returns to sagittal.
   */
  const onKeyDown = useCallback(
    (event: KeyboardEvent<Element>) => {
      const step = event.shiftKey ? FINE_STEP : STEP;
      const move = (dAzimuth: number, dElevation: number) => {
        event.preventDefault();
        setCamera((c) => ({
          azimuth: c.azimuth + dAzimuth,
          elevation: clampElevation(c.elevation + dElevation),
        }));
      };

      switch (event.key) {
        case 'ArrowLeft':
          return move(-step, 0);
        case 'ArrowRight':
          return move(step, 0);
        case 'ArrowUp':
          return move(0, step);
        case 'ArrowDown':
          return move(0, -step);
        case 'Home':
          event.preventDefault();
          return setCamera(home);
        case '1':
        case '2':
        case '3': {
          const detent = detents[Number(event.key) - 1];
          if (detent) {
            event.preventDefault();
            setCamera(detent.camera);
          }
          return;
        }
        default:
          return;
      }
    },
    [detents, home],
  );

  const { detent, distance } = nearestDetent(camera, detents);

  return {
    camera,
    plane: distance <= DETENT_SNAP ? detent : undefined,
    dragging,
    goTo,
    handlers: {
      onPointerDown,
      onPointerMove,
      onPointerUp: release,
      onPointerCancel: release,
      onKeyDown,
    },
  };
}
