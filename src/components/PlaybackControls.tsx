import { Pause, Play } from 'lucide-react';
import { SPEEDS, type Playback } from '../view/usePlayback.ts';

/**
 * Transport controls for the playhead.
 *
 * A scrub bar rather than play/pause alone, because the most useful thing a
 * fitter does with this is not watch it — it is stop on the frame where the
 * mass is furthest forward and look at what the rider is doing at that instant.
 * Scrubbing pauses, the way every video player does, so dragging to a frame and
 * having it slide away underneath you is not possible.
 */

export interface PlaybackControlsProps {
  readonly playback: Playback;
  readonly frameCount: number;
  readonly time: Float64Array;
  readonly className?: string;
}

export function PlaybackControls({ playback, frameCount, time, className }: PlaybackControlsProps) {
  const seconds = time[playback.frame] ?? 0;
  const total = time[frameCount - 1] ?? 0;

  return (
    <div className={['flex items-center gap-3', className].filter(Boolean).join(' ')}>
      <button
        type="button"
        onClick={playback.toggle}
        aria-label={playback.playing ? 'Pause' : 'Play'}
        className="flex size-9 shrink-0 items-center justify-center rounded-full bg-accent text-on-accent transition-colors hover:bg-accent-hover focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-accent"
      >
        {playback.playing ? (
          <Pause size={16} fill="currentColor" />
        ) : (
          <Play size={16} fill="currentColor" />
        )}
      </button>

      <input
        type="range"
        min={0}
        max={Math.max(0, frameCount - 1)}
        value={playback.frame}
        onChange={(event) => playback.seek(Number(event.target.value))}
        aria-label="Playhead"
        aria-valuetext={`${seconds.toFixed(2)} of ${total.toFixed(2)} seconds`}
        className="min-w-0 flex-1 accent-[var(--color-accent)]"
      />

      <span className="w-24 shrink-0 text-right text-sm tabular-nums text-fg-muted">
        {seconds.toFixed(2)} / {total.toFixed(2)}s
      </span>

      <div
        className="flex shrink-0 gap-0.5 rounded-lg bg-surface-alt p-0.5"
        role="group"
        aria-label="Playback speed"
      >
        {SPEEDS.map((speed) => (
          <button
            key={speed}
            type="button"
            onClick={() => playback.setSpeed(speed)}
            aria-pressed={playback.speed === speed}
            className={[
              'rounded-md px-2 py-1 text-xs tabular-nums transition-colors',
              playback.speed === speed
                ? 'bg-surface text-fg shadow-sm'
                : 'text-fg-muted hover:text-fg',
            ].join(' ')}
          >
            {speed}&times;
          </button>
        ))}
      </div>
    </div>
  );
}
