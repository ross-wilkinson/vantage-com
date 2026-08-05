import { useMemo } from 'react';
import type { Camera } from '../view/projection.ts';
import {
  polyline,
  projectScene,
  type Bone,
  type BoneKind,
  type SceneSource,
} from '../view/scene.ts';

/**
 * The rider, drawn.
 *
 * Everything here is downstream of one idea: **the picture must not claim more
 * than the data supports.** A Vantage capture sees one side of one rider. The
 * other side is a phase-shifted mirror, and the trunk and head carry no markers
 * at all. A viewer that drew all three the same way would be quietly asserting
 * that they are equally trustworthy, and a fitter would have no way to know
 * otherwise — the synthesised limb moves just as smoothly as the real one.
 *
 * So the three kinds are drawn differently and always: measured limbs solid and
 * full weight, reconstructed limbs dashed and dimmed, inferred trunk and head in
 * a neutral colour. The encoding never changes with camera angle or zoom, so it
 * is learnable in one glance at the legend and true from then on.
 *
 * Colour carries a second, independent thing: which side of the body. Left is
 * teal, right is orange, from a colourblind-safe pair. Keeping "which side" in
 * hue and "how much do I trust it" in line style means neither question has to
 * be answered by comparing two things that differ in both.
 */

export interface RiderViewProps {
  readonly source: SceneSource;
  readonly frame: number;
  readonly camera: Camera;
  /** Draw the fore-aft balance annotation. Only meaningful near the sagittal plane. */
  readonly showBalance?: boolean;
  readonly className?: string;
}

/** Stroke weights in millimetres — the viewBox is in model units, so these are real. */
const WEIGHT: Record<BoneKind, number> = { measured: 16, reconstructed: 10, inferred: 15 };
const OPACITY: Record<BoneKind, number> = { measured: 1, reconstructed: 0.45, inferred: 0.8 };

function boneColour(bone: Bone): string {
  if (bone.kind === 'inferred') return 'var(--color-fg-muted)';
  return bone.side === 'left' ? 'var(--color-side-left)' : 'var(--color-side-right)';
}

export function RiderView({
  source,
  frame,
  camera,
  showBalance = true,
  className,
}: RiderViewProps) {
  const scene = useMemo(() => projectScene(source, frame, camera), [source, frame, camera]);
  const { viewBox, bones, com, spindlePath, bottomBracket } = scene;

  // Millimetres per unit of the viewBox is 1 by construction, so sizes below are
  // in millimetres and scale with the rider rather than with the window.
  const jointRadius = 11;
  const comRadius = 26;

  /*
   * Read out of the model, not off the screen. Subtracting the two projected
   * x coordinates gives the right magnitude but a sign that flips with the
   * camera — a rider filmed from their right is viewed from half a turn round,
   * where screen-right is the direction of travel rather than against it, and
   * the spoken label would report a rider leaning back. The model has no such
   * ambiguity: `+x` is forward, always.
   */
  const at = Math.max(0, Math.min(source.com.x.length - 1, frame));
  const balanceLabel = `${Math.round(source.com.x[at]! - source.bottomBracket.x)} mm`;

  return (
    <svg
      viewBox={viewBox.attr}
      className={className}
      role="img"
      aria-label={
        `Rider at frame ${frame} of ${source.frameCount}, ` +
        `centre of mass ${balanceLabel} from the bottom bracket.`
      }
    >
      {/* ---- the bike, as context rather than data ------------------------- */}
      <g fill="none" stroke="var(--color-border-strong)">
        <path d={polyline(spindlePath)} strokeWidth={4} opacity={0.9} />
        {showBalance && (
          <line
            x1={bottomBracket.x}
            y1={bottomBracket.y - 1400}
            x2={bottomBracket.x}
            y2={bottomBracket.y + 60}
            strokeWidth={3}
            strokeDasharray="18 18"
            opacity={0.7}
          />
        )}
      </g>
      <circle
        cx={bottomBracket.x}
        cy={bottomBracket.y}
        r={13}
        fill="var(--color-bg)"
        stroke="var(--color-border-strong)"
        strokeWidth={5}
      />

      {/* ---- the rider, far to near ---------------------------------------- */}
      <g strokeLinecap="round" fill="none">
        {bones.map((bone) => (
          <line
            key={bone.name}
            x1={bone.a.x}
            y1={bone.a.y}
            x2={bone.b.x}
            y2={bone.b.y}
            stroke={boneColour(bone)}
            strokeWidth={WEIGHT[bone.kind]}
            strokeOpacity={OPACITY[bone.kind]}
            strokeDasharray={bone.kind === 'reconstructed' ? '34 26' : undefined}
          />
        ))}
      </g>

      {/* Joints, on the measured side only. Marking the reconstructed joints
          would give synthesised positions the same visual authority as the
          markers that were actually recorded.

          Both ends of every segment, because the proximal joints — shoulder,
          hip, heel — are never any segment's distal end and would otherwise go
          unmarked. Shared joints get drawn twice at the same place, which
          costs nothing and is cheaper than special-casing them. */}
      <g>
        {bones
          .filter((bone) => bone.kind === 'measured')
          .flatMap((bone) =>
            [bone.a, bone.b].map((end, i) => (
              <circle
                key={`${bone.name}-${i}`}
                cx={end.x}
                cy={end.y}
                r={jointRadius}
                fill="var(--color-surface)"
                stroke={boneColour(bone)}
                strokeWidth={6}
              />
            )),
          )}
      </g>

      {/*
        ---- the answer ------------------------------------------------------

        The centre of mass is a marker and a distance, with no trail behind it.
        Over a stroke it travels about 20 mm vertically and 6 mm fore-aft inside
        a figure 1600 mm tall — five pixels at this size. Drawn here that path
        is a smudge that reads as imprecision rather than as motion, so the
        magnified panel beside this view carries it instead, at a scale where it
        means something.

        What does belong here is *where* the mass is: the dashed run across to
        the bottom bracket line is the number this whole tool computes, drawn at
        the size it actually is.
      */}
      {showBalance && (
        <g stroke="var(--color-accent)" fill="none">
          <line
            x1={com.x}
            y1={com.y}
            x2={bottomBracket.x}
            y2={com.y}
            strokeWidth={3}
            strokeDasharray="14 12"
            opacity={0.75}
          />
        </g>
      )}

      <circle
        cx={com.x}
        cy={com.y}
        r={comRadius}
        fill="var(--color-accent)"
        stroke="var(--color-surface)"
        strokeWidth={7}
        opacity={0.95}
      />
      <circle cx={com.x} cy={com.y} r={7} fill="var(--color-surface)" />
    </svg>
  );
}

const KIND_LEGEND: { kind: BoneKind; label: string; detail: string }[] = [
  { kind: 'measured', label: 'Measured', detail: 'the limb the camera saw' },
  { kind: 'reconstructed', label: 'Reconstructed', detail: 'mirrored half a stroke later' },
  { kind: 'inferred', label: 'Inferred', detail: 'trunk and head, from proportions' },
];

/**
 * The key to the drawing.
 *
 * Split into two lists because the drawing encodes two independent things, and
 * a single flat legend would invite the reader to treat them as one. Line style
 * says how much of what you are looking at is data; colour says which side of
 * the body it is on. Left and right are shown in neutral line weight, and the
 * three confidence levels in a neutral colour, so neither list accidentally
 * implies the other.
 *
 * Not optional and not behind a toggle: on any capture, more than half the
 * figure on screen is inference, and a viewer who does not know that is being
 * misled by a picture that looks like a measurement.
 */
export function RiderLegend({ className }: { className?: string }) {
  return (
    <div className={className}>
      <dl className="space-y-3">
        <div>
          <dt className="text-xs font-medium tracking-wide text-fg-subtle uppercase">
            How it was obtained
          </dt>
          <dd>
            <ul className="mt-1.5 space-y-1">
              {KIND_LEGEND.map((item) => (
                <li key={item.kind} className="flex items-center gap-2.5">
                  <svg width="34" height="10" aria-hidden="true" className="shrink-0">
                    <line
                      x1={1}
                      y1={5}
                      x2={33}
                      y2={5}
                      stroke="var(--color-fg-muted)"
                      strokeWidth={item.kind === 'reconstructed' ? 3 : 5}
                      strokeOpacity={OPACITY[item.kind]}
                      strokeDasharray={item.kind === 'reconstructed' ? '7 5' : undefined}
                      strokeLinecap="round"
                    />
                  </svg>
                  <span className="text-fg">{item.label}</span>
                  <span className="text-fg-subtle">{item.detail}</span>
                </li>
              ))}
            </ul>
          </dd>
        </div>
        <div>
          <dt className="text-xs font-medium tracking-wide text-fg-subtle uppercase">Side</dt>
          <dd>
            <ul className="mt-1.5 flex gap-4">
              {(
                [
                  ['Left', 'var(--color-side-left)'],
                  ['Right', 'var(--color-side-right)'],
                ] as const
              ).map(([label, colour]) => (
                <li key={label} className="flex items-center gap-2.5">
                  <svg width="34" height="10" aria-hidden="true" className="shrink-0">
                    <line
                      x1={1}
                      y1={5}
                      x2={33}
                      y2={5}
                      stroke={colour}
                      strokeWidth={5}
                      strokeLinecap="round"
                    />
                  </svg>
                  <span className="text-fg">{label}</span>
                </li>
              ))}
            </ul>
          </dd>
        </div>
      </dl>
    </div>
  );
}
