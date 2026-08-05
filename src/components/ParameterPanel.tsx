import { useId } from 'react';
import { DEFAULTS, type Sex } from '../model/anthropometry.ts';
import type { BodyParams } from '../model/bodyModel.ts';

/**
 * The things the file does not know.
 *
 * A `.pose` capture records where eight markers were. It does not record who
 * was wearing them, and the centre of mass calculation needs a body: a mass to
 * distribute, a sex to pick de Leva's table for, breadths to place the far side
 * of the rider at, and a sacral angle to hang the trunk from.
 *
 * Every one of them is exposed rather than hidden behind a constant, because
 * every one of them changes the answer and a fitter with a tape measure can do
 * better than the study mean. The defaults come from the riders in the original
 * study, and the panel says so — a number you cannot trace is a number you
 * cannot argue with.
 *
 * Sacral angle is called out because it is the one with real leverage: it sets
 * the direction the whole trunk stack leaves the hip, and the trunk is over 40%
 * of body mass.
 */

export interface ParameterPanelProps {
  readonly params: BodyParams;
  readonly onChange: (params: BodyParams) => void;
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

export function ParameterPanel({ params, onChange, className }: ParameterPanelProps) {
  const set = <K extends keyof BodyParams>(field: K, value: BodyParams[K]) =>
    onChange({ ...params, [field]: value });

  /*
   * Changing sex swaps the whole anthropometric table, so the breadth defaults
   * that came with the old one are no longer the right starting point. They are
   * replaced only if they are still at their previous defaults — a fitter who
   * has measured this rider's shoulders should not have that measurement thrown
   * away by a click somewhere else in the panel.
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
          label="Rider mass"
          value={params.mass}
          onChange={(v) => set('mass', v)}
          unit="kg"
          min={35}
          max={130}
          step={0.5}
        />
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
          label="Shoulder breadth"
          value={params.shWidth}
          onChange={(v) => set('shWidth', v)}
          unit="mm"
          min={280}
          max={520}
          step={1}
        />
        <Field
          label="Hip breadth"
          value={params.hpWidth}
          onChange={(v) => set('hpWidth', v)}
          unit="mm"
          min={200}
          max={420}
          step={1}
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

      <p className="mt-5 text-xs text-fg-subtle">
        Defaults are the mean of the riders in the original study. Measure the rider where you can:
        every one of these changes the answer.
      </p>
    </div>
  );
}
