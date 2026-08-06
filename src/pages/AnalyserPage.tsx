import { AlertTriangle, ChevronDown } from 'lucide-react';
import { lazy, Suspense, useMemo, useState } from 'react';
import { ComPanel } from '../components/ComPanel.tsx';
import { EnergyPanel } from '../components/EnergyPanel.tsx';
import { FileDrop } from '../components/FileDrop.tsx';
import { KneePanel } from '../components/KneePanel.tsx';
import { ParameterPanel } from '../components/ParameterPanel.tsx';
import { PlaybackControls } from '../components/PlaybackControls.tsx';
import { QualityPanel } from '../components/QualityPanel.tsx';
import { RiderLegend, RiderView } from '../components/RiderView.tsx';
import { ViewControls } from '../components/ViewControls.tsx';
import { analyse, type Analysis } from '../model/analyse.ts';
import { resolveParams, type BodyParams } from '../model/bodyModel.ts';
import { mechanicalEnergy } from '../model/energy.ts';
import { DEFAULT_BIKE, wheelLoad, type BikeGeometry } from '../model/wheelLoad.ts';
import { kneeTravel } from '../view/kneeTravel.ts';
import { detentsFor } from '../view/projection.ts';
import { assess, type Finding } from '../view/quality.ts';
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
  const [bike, setBike] = useState<BikeGeometry>(DEFAULT_BIKE);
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
          <h1 className="text-2xl font-semibold tracking-tight text-fg">Vantage Pose Visualizer</h1>
          <p className="mt-1 text-fg-muted">
            Riding position, centre of mass movement, and weight distribution on the bike — from a
            Retul Vantage capture.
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
        <Analysed
          analysis={result.analysis}
          params={params}
          onParams={setParams}
          bike={bike}
          onBike={setBike}
          onReset={() => {
            setParams(resolveParams());
            setBike(DEFAULT_BIKE);
          }}
        />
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
  bike,
  onBike,
  onReset,
}: {
  analysis: Analysis;
  params: BodyParams;
  onParams: (params: BodyParams) => void;
  bike: BikeGeometry;
  onBike: (bike: BikeGeometry) => void;
  onReset: () => void;
}) {
  const source = useMemo(() => prepareScene(analysis), [analysis]);
  const travel = useMemo(() => kneeTravel(analysis), [analysis]);
  const findings = useMemo(() => assess(analysis), [analysis]);
  const energy = useMemo(
    () => mechanicalEnergy(analysis.centreOfMass.com, params.mass, 1 / analysis.resampled.rate),
    [analysis, params.mass],
  );
  const wheels = useMemo(
    () => wheelLoad(analysis.balance.com2bb, params.mass, bike),
    [analysis, params.mass, bike],
  );

  // Where the anatomical planes sit depends on which side the capture was
  // filmed from, so the detent set is per capture rather than a constant.
  const detents = useMemo(
    () => detentsFor(source.measuredSide === 'right' ? 'right' : 'left'),
    [source.measuredSide],
  );

  const playback = usePlayback({ frameCount: source.frameCount, rate: analysis.resampled.rate });
  const orbit = useOrbit(detents);

  /*
   * The revolution the playhead is in, for the energy panel. Reusing the knee
   * panel's cycle boundaries rather than recomputing them: they come from the
   * same crank peaks, and two panels that disagreed about where a stroke begins
   * would be quietly showing different windows of the same capture.
   */
  const stroke = useMemo(() => {
    const found = travel.cycles.find((c) => playback.frame >= c.from && playback.frame < c.to);
    return found ?? travel.cycles[0] ?? { from: 0, to: source.frameCount };
  }, [travel.cycles, playback.frame, source.frameCount]);

  // The magnified centre-of-mass panel follows the main camera, so the two
  // always show the same directions. Projected once and shared.
  const scene = useMemo(
    () => projectScene(source, playback.frame, orbit.camera),
    [source, playback.frame, orbit.camera],
  );

  const { balance, model } = analysis;
  const sagittal = orbit.plane?.id === 'sagittal';

  // Whether Reset has anything to undo. Compared against a freshly resolved set
  // rather than a remembered one, so it stays true if the defaults ever move.
  const changed = useMemo(() => {
    const base = resolveParams();
    return (
      (Object.keys(base) as (keyof BodyParams)[]).some((key) => params[key] !== base[key]) ||
      bike.wheelbase !== DEFAULT_BIKE.wheelbase ||
      bike.bbToRearAxle !== DEFAULT_BIKE.bbToRearAxle
    );
  }, [params, bike]);

  /*
   * Two columns, split by what they are for rather than by size. The left
   * column is everything the capture says; the right column is everything you
   * can do to it — where the camera stands, and which assumptions are in force.
   *
   * The split matters because it was got wrong first time. The sidebar held six
   * cards, four of them readouts, and the sliders sat below all of them: the one
   * part of the page a visitor has to *find* was the part furthest down it.
   * Moving the readouts across turns the sidebar into a short control panel that
   * is visible without scrolling, and sticks alongside the chart it changes.
   *
   * **On a phone there are no columns, and that broke the same thing again.**
   * Stacking two columns puts the whole left one above the whole right one, so
   * the plane switcher — the control most worth reaching for, because a rider
   * seen only from the side is half the tool — ended up four screens below the
   * picture it turns.
   *
   * The fix is `display: contents` on both wrappers below `lg`. It makes the two
   * column boxes vanish as boxes while keeping their children, so all six cards
   * become direct children of one flex column and can be ordered freely: the
   * view controls sit immediately under the rider, and the assumptions stay
   * last. At `lg` the wrappers become blocks again, the grid takes over, and
   * `order` goes inert — one instance of every control, in two arrangements,
   * with nothing rendered twice for a screen reader to read twice.
   */
  return (
    <div className="mt-6 flex flex-col gap-4 lg:grid lg:grid-cols-[minmax(0,1fr)_340px] lg:items-start lg:gap-6">
      <div className="contents lg:block lg:min-w-0 lg:space-y-4">
        <Headline
          className="order-1"
          balance={balance.mean}
          cadence={model.cadence}
          side={travel.side}
          findings={findings}
        />

        {/*
          Pinned to the top of a phone screen while everything else scrolls
          past underneath it.

          Every panel below is a reading of a movement, and on a narrow screen
          they are read one at a time with the movement itself somewhere off
          the top of the page. Mechanical energy rising twice a revolution, a
          knee path smeared rather than bundled — these mean something quite
          different when you can watch the stroke they came from. On a desktop
          the two-column layout already gives you that for free; a phone has to
          be told.

          It costs viewport, which is why the rider is 280 px on a phone rather
          than 440: a sticky element taller than about half the screen stops
          being context and starts being an obstruction. The plane switcher
          directly beneath is the first thing to slide under it, which is the
          one real cost — but it is one flick back up, and it is on screen when
          the page loads, which is where it needs to be found.

          `z-10` because flex items paint in order-modified document order, so
          without it every later card would be drawn over the top of the thing
          that is supposed to be floating above them.
        */}
        <div className="sticky top-0 z-10 order-2 rounded-xl border border-border bg-surface p-4 shadow-lg lg:static lg:z-auto lg:shadow-none">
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
              className="h-[280px] w-full sm:h-[360px] lg:h-[440px]"
            />
          </button>

          <PlaybackControls
            playback={playback}
            frameCount={source.frameCount}
            time={model.time}
            className="mt-3"
          />
        </div>

        {/*
          The trace is 160 px rather than 224. It reads the same — the signal is
          a smooth couple of hertz, not a spike train, so height buys nothing
          after the shape is legible — and the difference is roughly what the
          left column was overrunning the sidebar by.
        */}
        <div className="order-4 rounded-xl border border-border bg-surface p-4">
          <div className="flex items-baseline justify-between gap-4">
            <h2 className="text-sm font-medium text-fg">
              Fore-aft balance, and the wheel it lands on
            </h2>
            <p className="text-xs text-fg-subtle">
              Dashed line is the mean. Click to move the playhead.
            </p>
          </div>
          {/* The fallback reserves the chart's exact height, so the page does
              not jump when it arrives. */}
          <Suspense fallback={<div className="mt-3 h-40 w-full" />}>
            <BalanceChart
              time={model.time}
              com2bb={balance.com2bb}
              mean={balance.mean}
              frame={playback.frame}
              bike={bike}
              onSeek={playback.seek}
              className="mt-3 h-40 w-full"
            />
          </Suspense>
          <div className="mt-3 flex flex-wrap items-baseline gap-x-8 gap-y-2 border-t border-border pt-3">
            <Stat
              label="Rider load, front wheel"
              value={`${wheels.frontMass.toFixed(1)} kg — ${(wheels.front * 100).toFixed(0)}%`}
            />
            <Stat
              label="Rider load, rear wheel"
              value={`${wheels.rearMass.toFixed(1)} kg — ${(wheels.rear * 100).toFixed(0)}%`}
            />
            <p className="max-w-md text-xs text-fg-subtle">
              Rider only, and static — the bicycle&rsquo;s own mass is not in the capture.
            </p>
          </div>
        </div>

        <div className="order-5 grid gap-4 sm:grid-cols-2 xl:grid-cols-3">
          <Card title="Centre of mass — how far it moves">
            <div className="flex gap-4">
              <ComPanel
                path={scene.comPath}
                trail={scene.comTrail}
                className="size-28 shrink-0 rounded-lg bg-surface-alt"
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
          </Card>

          <Card title="Mechanical energy of the centre of mass">
            <EnergyPanel energy={energy} from={stroke.from} to={stroke.to} frame={playback.frame} />
            <p className="mt-3 text-xs text-fg-subtle">
              One revolution, all three on one scale. Kinetic energy is around a hundredth of
              potential, so nothing cancels: the total swings twice a turn, and each rise is work.
              Segmental motion relative to the centre of mass is not counted.
            </p>
          </Card>

          <Card title={`Knee tracking — ${travel.side} (measured)`}>
            <div className="flex gap-4">
              <KneePanel travel={travel} frame={playback.frame} className="size-28 shrink-0" />
              <dl className="min-w-0 space-y-2 text-sm">
                <Stat label="Medio-lateral travel" value={`${travel.excursion.toFixed(0)} mm`} />
                <Stat
                  label="Variation between strokes"
                  value={`${travel.repeatability.toFixed(0)} mm`}
                />
                <Stat label="Strokes overlaid" value={`${travel.cycles.length}`} />
              </dl>
            </div>
          </Card>
        </div>
      </div>

      {/* Sticky, with its own scrollbar if the viewport is short: these are the
          controls for everything in the left column, and reaching for one should
          never mean scrolling back up the page. Below `lg` it is not a column at
          all — see the note above the return. */}
      <aside className="contents lg:sticky lg:top-6 lg:block lg:max-h-[calc(100dvh-3rem)] lg:space-y-4 lg:overflow-y-auto lg:pr-1">
        <Card className="order-3" title="View">
          <ViewControls detents={detents} plane={orbit.plane} onSelect={orbit.goTo} />
          <RiderLegend className="mt-3 border-t border-border pt-3 text-xs" />
        </Card>

        <Card className="order-6" title="Assumptions">
          <ParameterPanel
            params={params}
            onChange={onParams}
            bike={bike}
            onBike={onBike}
            onReset={onReset}
            changed={changed}
          />
        </Card>
      </aside>
    </div>
  );
}

/**
 * The answer, its context, and the checks behind it.
 *
 * The quality findings used to be a card of their own at the foot of the page,
 * which put five green ticks below everything a reader came for and repeated
 * the cadence they had already read at the top. Here they are a disclosure in
 * the space the headline row was not using.
 *
 * Collapsing them is safe only because the trigger reports the verdict: a
 * warning names itself, with its own icon, in the closed state. That is the
 * line this page draws around hiding things — a caveat may be one click away,
 * but never silent. The panels that say what the model *cannot* know stay open
 * on the page for the same reason.
 */
function Headline({
  balance,
  cadence,
  side,
  findings,
  className,
}: {
  balance: number;
  cadence: number;
  side: string;
  findings: readonly Finding[];
  className?: string;
}) {
  const [open, setOpen] = useState(false);
  const warnings = findings.filter((finding) => finding.level === 'warn').length;

  return (
    <section
      className={['rounded-xl border border-border bg-surface px-5 py-4', className]
        .filter(Boolean)
        .join(' ')}
    >
      <div className="flex flex-wrap items-end gap-x-10 gap-y-4">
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
          <Stat label="Measured side" value={sentenceCase(side)} />
        </dl>

        <button
          type="button"
          onClick={() => setOpen(!open)}
          aria-expanded={open}
          aria-controls="capture-quality"
          className="ml-auto flex items-center gap-2 rounded-lg px-2 py-1 text-sm text-fg-muted transition-colors hover:text-fg focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-accent"
        >
          {warnings > 0 && <AlertTriangle aria-hidden="true" className="text-warn" size={15} />}
          Capture quality
          <span className={warnings > 0 ? 'text-warn' : undefined}>
            {warnings === 0
              ? `— all ${findings.length} checks pass`
              : `— ${warnings} of ${findings.length} to look at`}
          </span>
          {/* Rendered whichever way it is pointing, so the transition has
              something to animate rather than swapping one glyph for another. */}
          <ChevronDown
            aria-hidden="true"
            className={['transition-transform', open ? 'rotate-180' : ''].join(' ')}
            size={15}
          />
        </button>
      </div>

      {/* `hidden` rather than an unmounted branch: the trigger's `aria-controls`
          then always points at something that exists, which is what makes the
          disclosure announce itself properly. */}
      <div hidden={!open} id="capture-quality">
        <QualityPanel className="mt-4 border-t border-border pt-4" findings={findings} />
      </div>
    </section>
  );
}

/*
 * No `capitalize` on the value. It was there to turn the measured side from
 * "right" into "Right", and it was also turning "85 rpm" into "85 Rpm" and
 * "22 mm" into "22 Mm" — which is a megametre. A CSS rule cannot tell a word
 * from a unit, so the one value that needs a capital gets one where it is
 * written.
 */
function Stat({ label, value }: { label: string; value: string }) {
  return (
    <div>
      <dt className="text-xs text-fg-subtle">{label}</dt>
      <dd className="mt-0.5 text-sm tabular-nums text-fg">{value}</dd>
    </div>
  );
}

const sentenceCase = (text: string): string => text.charAt(0).toUpperCase() + text.slice(1);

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

function Card({
  title,
  children,
  className,
}: {
  title: string;
  children: React.ReactNode;
  className?: string;
}) {
  return (
    <section
      className={['rounded-xl border border-border bg-surface p-4', className]
        .filter(Boolean)
        .join(' ')}
    >
      <h2 className="text-xs font-medium tracking-wide text-fg-subtle uppercase">{title}</h2>
      <div className="mt-3">{children}</div>
    </section>
  );
}
