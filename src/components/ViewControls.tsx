import type { Detent } from '../view/projection.ts';

/**
 * The three anatomical planes, as buttons.
 *
 * The orbit can reach these by dragging, but nobody should have to. Naming them
 * also teaches the control: a user who has not realised the view rotates will
 * still press "Frontal", see the rider turn, and understand what the drag does.
 *
 * Each button says what its view is *for*. "Sagittal" is jargon to most people;
 * "setback, reach, knee extension" is the reason you would want it.
 */

export interface ViewControlsProps {
  /** Where the planes sit for this capture — see `detentsFor`. */
  readonly detents: readonly Detent[];
  readonly plane: Detent | undefined;
  readonly onSelect: (detent: Detent) => void;
  readonly className?: string;
}

export function ViewControls({ detents, plane, onSelect, className }: ViewControlsProps) {
  return (
    <div className={className}>
      <div className="flex gap-1 rounded-lg bg-surface-alt p-1" role="group" aria-label="View">
        {detents.map((detent, i) => (
          <button
            key={detent.id}
            type="button"
            onClick={() => onSelect(detent)}
            aria-pressed={plane?.id === detent.id}
            title={`${detent.reads} (press ${i + 1})`}
            className={[
              'flex-1 rounded-md px-2 py-1.5 text-sm transition-colors',
              plane?.id === detent.id
                ? 'bg-surface text-fg shadow-sm'
                : 'text-fg-muted hover:text-fg',
            ].join(' ')}
          >
            {detent.label}
          </button>
        ))}
      </div>
      {/* Reserved height, so switching planes does not shove the legend below
          it up and down the page. Three lines is the longest caption. */}
      <p className="mt-2 min-h-12 text-xs text-fg-subtle">
        {plane ? (
          plane.reads
        ) : (
          <>
            Between planes — good for seeing depth, not for measuring. Drag to orbit, or press 1, 2
            or 3.
          </>
        )}
      </p>
    </div>
  );
}
