import { lazy, Suspense, useMemo, useState } from 'react';
import { ComPanel } from '../components/ComPanel.tsx';
import { FileDrop } from '../components/FileDrop.tsx';
import { KneePanel } from '../components/KneePanel.tsx';
import { ParameterPanel } from '../components/ParameterPanel.tsx';
import { PlaybackControls } from '../components/PlaybackControls.tsx';
import { QualityPanel } from '../components/QualityPanel.tsx';
import { RiderLegend, RiderView } from '../components/RiderView.tsx';
import { ViewControls } from '../components/ViewControls.tsx';
import { analyse, type Analysis } from '../model/analyse.ts';
import { resolveParams, type BodyParams } from '../model/bodyModel.ts';
import { kneeTravel } from '../view/kneeTravel.ts';
import { assess } from '../view/quality.ts';
import { prepareScene, projectScene } from '../view/scene.ts';
import { useOrbit } from '../view/useOrbit.ts';
import { usePlayback } from '../view/usePlayback.ts';

/**
 * The analyser.
 *
 * The page holds two pieces of state that outlive any single calculation — the
 * text of the loaded file, and the rider's parameters — and derives absolutely
 * everything else from them. Change a parameter and the whole pipeline reruns:
 * parse, resample, body model, centre of mass, crank fit. It takes a few
 * milliseconds on a capture of several thousand frames, which is what makes the
 * sliders worth having. A fitter can drag the sacral angle and watch the number
 * move, which is a far better way to understand how much that assumption is
 * carrying than any amount of documentation about it.
 *
 * Deriving rather than caching also means there is exactly one path from a file
 * to a number, so the picture and the figure beside it cannot come from
 * different versions of the same calculation.
 */

/*
 * The charting library is a third of the whole bundle and is not needed until a
 * capture is loaded — the landing page is a dropzone and a paragraph. Splitting
 * it out means the first thing a visitor waits for is the thing they can
 * actually use, and the chart downloads while they are choosing a file.
 *
 * Everything else stays in the main bundle deliberately. The model is what this
 * app *is*, and deferring it would only move the wait from before the file
 * picker to after it, where it is far more annoying.
 */
const BalanceChart = lazy(async () => ({
  default: (await import('../components/BalanceChart.tsx')).BalanceChart,
}));

interface Loaded {
  readonly name: string;
  readonly source: string;
}

export function AnalyserPage() {
  const [file, setFile] = useState<Loaded | undefined>(undefined);
  const [params, setParams] = useState<BodyParams>(() => resolveParams());
  const [error, setError] = useState<string | undefined>(undefined);

  const result = useMemo(() => {
    if (file === undefined) return undefined;
    try {
      return { analysis: analyse(file.source, params) };
    } catch (cause) {
      return { failure: cause instanceof Error ? cause.message : 'Could not read that capture.' };
    }
  }, [file, params]);

  return (
    <div className="mx-auto min-h-full max-w-[1400px] px-6 py-8">
      <header className="flex flex-wrap items-end justify-between gap-4">
        <div>
          <h1 className="text-2xl font-semibold tracking-tight text-fg">vantage-com</h1>
          <p className="mt-1 text-fg-muted">
            Centre of mass and fore-aft weight distribution from a Retul Vantage capture.
          </p>
        </div>
        {file && (
          <div className="flex items-center gap-4">
            <span className="text-sm text-fg-subtle">{file.name}</span>
            <FileDrop
              compact
              onFile={(name, source) => {
                setError(undefined);
                setFile({ name, source });
              }}
              onError={setError}
            />
          </div>
        )}
      </header>

      {error && (
        <p className="mt-6 rounded-lg bg-warn-surface px-4 py-3 text-sm text-warn">{error}</p>
      )}

      {file === undefined ? (
        <Welcome
          onFile={(name, source) => {
            setError(undefined);
            setFile({ name, source });
          }}
          onError={setError}
        />
      ) : result?.failure !== undefined ? (
        <p className="mt-6 rounded-lg bg-warn-surface px-4 py-3 text-sm text-warn">
          {result.failure}
        </p>
      ) : result?.analysis ? (
        <Analysed analysis={result.analysis} params={params} onParams={setParams} />
      ) : null}
    </div>
  );
}

function Welcome({
  onFile,
  onError,
}: {
  onFile: (name: string, source: string) => void;
  onError: (message: string) => void;
}) {
  return (
    <div className="mx-auto mt-16 max-w-2xl">
      <FileDrop onFile={onFile} onError={onError} />
      <div className="mt-8 text-sm leading-relaxed text-fg-muted">
        <p>
          A Vantage capture records eight markers down one side of a rider. This reconstructs the
          whole body from them — the far side by phase-shifting half a pedal stroke, the trunk and
          head from anthropometric proportions — sums sixteen segments into a centre of mass, and
          fits the bottom bracket from the pedal&rsquo;s own path so the result can be reported
          against it.
        </p>
        <p className="mt-3">
          The reconstruction is drawn differently from the measurement throughout, so nothing on
          screen claims more than the capture supports.
        </p>
      </div>
    </div>
  );
}

function Analysed({
  analysis,
  params,
  onParams,
}: {
  analysis: Analysis;
  params: BodyParams;
  onParams: (params: BodyParams) => void;
}) {
  const source = useMemo(() => prepareScene(analysis), [analysis]);
  const travel = useMemo(() => kneeTravel(analysis), [analysis]);
  const findings = useMemo(() => assess(analysis), [analysis]);

  const playback = usePlayback({ frameCount: source.frameCount, rate: analysis.resampled.rate });
  const orbit = useOrbit();

  // The magnified centre-of-mass panel follows the main camera, so the two
  // always show the same directions. Projected once and shared.
  const scene = useMemo(
    () => projectScene(source, playback.frame, orbit.camera),
    [source, playback.frame, orbit.camera],
  );

  const { balance, model } = analysis;
  const sagittal = orbit.plane?.id === 'sagittal';

  return (
    <div className="mt-6 grid gap-6 lg:grid-cols-[minmax(0,1fr)_340px]">
      <div className="min-w-0 space-y-4">
        <Headline balance={balance.mean} cadence={model.cadence} side={travel.side} />

        <div className="rounded-xl border border-border bg-surface p-4">
          {/*
            The drag surface is a button rather than a div with handlers: it has
            to be reachable by keyboard, and the arrow keys are the only way to
            set an exact angle. `touch-none` stops a drag on a phone from
            scrolling the page instead of turning the rider.
          */}
          <button
            type="button"
            aria-label="Rider. Drag or use the arrow keys to orbit the camera."
            className={[
              'block w-full touch-none rounded-lg focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-accent',
              orbit.dragging ? 'cursor-grabbing' : 'cursor-grab',
            ].join(' ')}
            {...orbit.handlers}
          >
            <RiderView
              source={source}
              frame={playback.frame}
              camera={orbit.camera}
              showBalance={sagittal}
              className="h-[440px] w-full"
            />
          </button>

          <PlaybackControls
            playback={playback}
            frameCount={source.frameCount}
            time={model.time}
            className="mt-3"
          />
        </div>

        <div className="rounded-xl border border-border bg-surface p-4">
          <div className="flex items-baseline justify-between gap-4">
            <h2 className="text-sm font-medium text-fg">Fore-aft balance over the capture</h2>
            <p className="text-xs text-fg-subtle">
              Dashed line is the mean. Click to move the playhead.
            </p>
          </div>
          {/* The fallback reserves the chart's exact height, so the page does
              not jump when it arrives. */}
          <Suspense fallback={<div className="mt-3 h-56 w-full" />}>
            <BalanceChart
              time={model.time}
              com2bb={balance.com2bb}
              mean={balance.mean}
              frame={playback.frame}
              onSeek={playback.seek}
              className="mt-3 h-56 w-full"
            />
          </Suspense>
        </div>
      </div>

      <aside className="space-y-4">
        <Card title="View">
          <ViewControls plane={orbit.plane} onSelect={orbit.goTo} />
          <RiderLegend className="mt-3 border-t border-border pt-3 text-xs" />
        </Card>

        <Card title="Centre of mass — how far it moves">
          <div className="flex gap-4">
            <ComPanel
              path={scene.comPath}
              trail={scene.comTrail}
              className="size-32 shrink-0 rounded-lg bg-surface-alt"
            />
            <dl className="min-w-0 space-y-2 text-sm">
              <Stat label="Fore-aft range" value={`${range(balance.com2bb).toFixed(1)} mm`} />
              <Stat
                label="Vertical range"
                value={`${range(analysis.centreOfMass.com.y).toFixed(1)} mm`}
              />
              <Stat
                label="Lateral range"
                value={`${range(analysis.centreOfMass.com.z).toFixed(1)} mm`}
              />
            </dl>
          </div>
          <p className="mt-3 text-xs text-fg-subtle">
            Magnified — the path is a few tens of millimetres inside a rider over a metre and a half
            tall, so at true scale it is a dot. That it is this small is the result: the legs swing
            through half a metre and the mass barely moves.
          </p>
        </Card>

        <Card title={`Knee tracking — ${travel.side} (measured)`}>
          <div className="flex gap-4">
            <KneePanel travel={travel} frame={playback.frame} className="size-32 shrink-0" />
            <dl className="min-w-0 space-y-2 text-sm">
              <Stat label="Medio-lateral travel" value={`${travel.excursion.toFixed(0)} mm`} />
              <Stat
                label="Variation between strokes"
                value={`${travel.repeatability.toFixed(0)} mm`}
              />
              <Stat label="Strokes overlaid" value={`${travel.cycles.length}`} />
            </dl>
          </div>
          <p className="mt-3 text-xs text-fg-subtle">
            The only panel here that is purely measured — two markers the camera saw, on the side it
            saw them. The reconstructed knee is not shown, because it has this one&rsquo;s excursion
            by construction and would look like corroboration.
          </p>
        </Card>

        <Card title="Capture quality">
          <QualityPanel findings={findings} />
        </Card>

        <Card title="Rider">
          <ParameterPanel params={params} onChange={onParams} />
        </Card>
      </aside>
    </div>
  );
}

function Headline({ balance, cadence, side }: { balance: number; cadence: number; side: string }) {
  return (
    <div className="flex flex-wrap items-end gap-x-10 gap-y-4 rounded-xl border border-border bg-surface px-5 py-4">
      <div>
        <div className="text-xs font-medium tracking-wide text-fg-subtle uppercase">
          Centre of mass, forward of the bottom bracket
        </div>
        <div className="mt-1 text-3xl font-semibold tabular-nums text-fg">
          {balance.toFixed(0)}
          <span className="ml-1.5 text-lg font-normal text-fg-muted">mm</span>
        </div>
      </div>
      <dl className="flex gap-8">
        <Stat label="Cadence" value={`${cadence.toFixed(0)} rpm`} />
        <Stat label="Measured side" value={side} />
      </dl>
    </div>
  );
}

function Stat({ label, value }: { label: string; value: string }) {
  return (
    <div>
      <dt className="text-xs text-fg-subtle">{label}</dt>
      <dd className="mt-0.5 text-sm tabular-nums text-fg capitalize">{value}</dd>
    </div>
  );
}

/** Peak-to-peak spread, the plain-language way to say how far something moved. */
function range(values: Float64Array): number {
  let min = Infinity;
  let max = -Infinity;
  for (let i = 0; i < values.length; i += 1) {
    if (values[i]! < min) min = values[i]!;
    if (values[i]! > max) max = values[i]!;
  }
  return Number.isFinite(min) ? max - min : 0;
}

function Card({ title, children }: { title: string; children: React.ReactNode }) {
  return (
    <section className="rounded-xl border border-border bg-surface p-4">
      <h2 className="text-xs font-medium tracking-wide text-fg-subtle uppercase">{title}</h2>
      <div className="mt-3">{children}</div>
    </section>
  );
}
