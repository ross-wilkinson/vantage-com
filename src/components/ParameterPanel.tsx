import { useId } from 'react';
import { DEFAULTS, type Sex } from '../model/anthropometry.ts';
import type { BodyParams } from '../model/bodyModel.ts';
import type { BikeGeometry } from '../model/wheelLoad.ts';

/**
 * The things the file does not know.
 *
 * A `.pose` capture records where eight markers were. It does not record who
 * was wearing them, and it does not record the bicycle they were on. The centre
 * of mass calculation needs a body to distribute; the wheel loads need a
 * wheelbase to divide by.
 *
 * **Only the assumptions worth arguing with are exposed.** An earlier version
 * of this panel offered every parameter the model takes, including shoulder and
 * hip breadth. That was a mistake dressed up as thoroughness: a capture is of
 * one specific person, so a slider that says "this rider might have different
 * shoulders" is not a question anyone can answer by dragging it. What it did
 * was bury the four controls that genuinely change the reading among three that
 * do not.
 *
 * What survives are the assumptions that are contestable rather than merely
 * unknown:
 *
 *   **Sacral angle** and **head pitch** are placements, not measurements. The
 *   trunk is hung off the hip at an angle nobody recorded, and the head is
 *   pitched by a regression fitted from video of other people. Between them
 *   they carry half the body's mass. These sliders exist so that can be felt.
 *
 *   **Sex** swaps de Leva's whole table of segment masses and centres.
 *
 *   **Shoe mass** is the one thing here a fitter can genuinely weigh.
 *
 *   **Rider mass** does not move the fore-aft millimetres at all — the mass
 *   fractions normalise out — but it scales every joule and every kilogram on
 *   the wheels, so it stays.
 *
 * The breadths still exist in the model. They just hold at the table value,
 * which is what the study did.
 */

export interface ParameterPanelProps {
  readonly params: BodyParams;
  readonly onChange: (params: BodyParams) => void;
  readonly bike: BikeGeometry;
  readonly onBike: (bike: BikeGeometry) => void;
  /** Puts everything back to what the capture was analysed with. */
  readonly onReset: () => void;
  /** Whether anything has been moved off its starting value. */
  readonly changed: boolean;
  readonly className?: string;
}

interface FieldProps {
  readonly label: string;
  readonly value: number;
  readonly onChange: (value: number) => void;
  readonly unit: string;
  readonly min: number;
  readonly max: number;
  readonly step: number;
  readonly hint?: string;
}

function Field({ label, value, onChange, unit, min, max, step, hint }: FieldProps) {
  const id = useId();
  return (
    <div>
      <div className="flex items-baseline justify-between gap-2">
        <label htmlFor={id} className="text-sm text-fg">
          {label}
        </label>
        <span className="text-sm tabular-nums text-fg-muted">
          {value}
          <span className="ml-1 text-fg-subtle">{unit}</span>
        </span>
      </div>
      <input
        id={id}
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={(event) => onChange(Number(event.target.value))}
        className="mt-1.5 w-full accent-[var(--color-accent)]"
      />
      {hint && <p className="mt-1 text-xs text-fg-subtle">{hint}</p>}
    </div>
  );
}

export function ParameterPanel({
  params,
  onChange,
  bike,
  onBike,
  onReset,
  changed,
  className,
}: ParameterPanelProps) {
  const set = <K extends keyof BodyParams>(field: K, value: BodyParams[K]) =>
    onChange({ ...params, [field]: value });

  /*
   * Changing sex swaps the whole anthropometric table, so a rider mass that
   * came with the old one is no longer the right starting point. It is replaced
   * only if it is still at that default — someone who has typed in this rider's
   * actual mass should not lose it to a click somewhere else in the panel.
   */
  const setSex = (sex: Sex) => {
    const from = DEFAULTS[params.sex];
    const to = DEFAULTS[sex];
    onChange({
      ...params,
      sex,
      mass: params.mass === from.mass ? to.mass : params.mass,
      shWidth: params.shWidth === from.shWidth ? to.shWidth : params.shWidth,
      hpWidth: params.hpWidth === from.hpWidth ? to.hpWidth : params.hpWidth,
    });
  };

  return (
    <div className={className}>
      <fieldset>
        <legend className="text-xs font-medium tracking-wide text-fg-subtle uppercase">
          Anthropometric table
        </legend>
        <div className="mt-2 flex gap-1 rounded-lg bg-surface-alt p-1">
          {(['male', 'female'] as const).map((option) => (
            <button
              key={option}
              type="button"
              onClick={() => setSex(option)}
              aria-pressed={params.sex === option}
              className={[
                'flex-1 rounded-md px-3 py-1.5 text-sm capitalize transition-colors',
                params.sex === option
                  ? 'bg-surface text-fg shadow-sm'
                  : 'text-fg-muted hover:text-fg',
              ].join(' ')}
            >
              {option}
            </button>
          ))}
        </div>
      </fieldset>

      <div className="mt-5 space-y-4">
        <Field
          label="Sacral angle"
          value={params.sacralAngle}
          onChange={(v) => set('sacralAngle', v)}
          unit="°"
          min={30}
          max={80}
          step={0.5}
          hint="Sets the direction the trunk leaves the hip — the parameter with the most leverage on the result."
        />
        <Field
          label="Head pitch"
          value={params.headTilt}
          onChange={(v) => set('headTilt', v)}
          unit="°"
          min={-25}
          max={25}
          step={0.5}
          hint="No marker goes anywhere near the head; its angle is a regression on trunk angle. Positive tucks it forward."
        />
        <Field
          label="Rider mass"
          value={params.mass}
          onChange={(v) => set('mass', v)}
          unit="kg"
          min={35}
          max={130}
          step={0.5}
          hint="Leaves the fore-aft millimetres alone — it scales the joules and the load on each wheel."
        />
        <Field
          label="Shoe mass"
          value={params.shoeMass}
          onChange={(v) => set('shoeMass', v)}
          unit="kg"
          min={0}
          max={3}
          step={0.05}
          hint="Per shoe, including cleat. Added to the feet and taken off the rest of the body, so total mass is conserved."
        />
      </div>

      <fieldset className="mt-6 border-t border-border pt-4">
        <legend className="sr-only">Bicycle</legend>
        <p className="text-xs font-medium tracking-wide text-fg-subtle uppercase">Bicycle</p>
        <p className="mt-1.5 text-xs text-fg-subtle">
          Not in the capture. These two numbers are the only thing between the fore-aft position and
          the load on each wheel, so they are here rather than buried in a constant.
        </p>
        <div className="mt-4 space-y-4">
          <Field
            label="Wheelbase"
            value={bike.wheelbase}
            onChange={(v) => onBike({ ...bike, wheelbase: v })}
            unit="mm"
            min={940}
            max={1120}
            step={5}
          />
          <Field
            label="Bottom bracket to rear axle"
            value={bike.bbToRearAxle}
            onChange={(v) => onBike({ ...bike, bbToRearAxle: v })}
            unit="mm"
            min={370}
            max={470}
            step={5}
            hint="Horizontal, so a touch shorter than the chainstay."
          />
        </div>
      </fieldset>

      <div className="mt-5 flex items-baseline justify-between gap-3">
        <p className="text-xs text-fg-subtle">
          Starting values are the mean of the riders in the original study, on a 56 cm road frame.
        </p>
        <button
          type="button"
          onClick={onReset}
          disabled={!changed}
          className="shrink-0 rounded-md border border-border px-2.5 py-1 text-xs text-fg-muted transition-colors enabled:hover:border-border-strong enabled:hover:text-fg disabled:opacity-40"
        >
          Reset
        </button>
      </div>
    </div>
  );
}
