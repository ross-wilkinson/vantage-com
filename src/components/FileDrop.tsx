import { useCallback, useId, useRef, useState } from 'react';

/**
 * Getting a `.pose` file into the browser.
 *
 * The whole tool runs client-side, and this is the component that makes that
 * claim visible: the file is read with `FileReader` and never leaves the
 * machine. That is not a nice-to-have. A `.pose` capture is a recording of an
 * identifiable person's body, made in a commercial fit session — the kind of
 * data that should not be uploaded to a stranger's server to have a number
 * taken off it. Saying so on the dropzone is part of the design.
 *
 * A drop target and a file input, not one or the other. Dropping is what most
 * people reach for; the input is what keyboard and screen-reader users have,
 * and what works when the file lives somewhere a drag cannot reach.
 */

export interface FileDropProps {
  readonly onFile: (name: string, text: string) => void;
  readonly onError: (message: string) => void;
  readonly compact?: boolean;
}

export function FileDrop({ onFile, onError, compact = false }: FileDropProps) {
  const [over, setOver] = useState(false);
  const inputId = useId();
  const input = useRef<HTMLInputElement>(null);

  const accept = useCallback(
    (file: File | undefined) => {
      if (file === undefined) return;
      if (!file.name.toLowerCase().endsWith('.pose')) {
        onError(`${file.name} is not a .pose file.`);
        return;
      }
      const reader = new FileReader();
      reader.onload = () => onFile(file.name, String(reader.result));
      reader.onerror = () => onError(`Could not read ${file.name}.`);
      reader.readAsText(file);
    },
    [onFile, onError],
  );

  return (
    <div
      role="group"
      aria-label="Load a capture"
      onDragOver={(event) => {
        event.preventDefault();
        setOver(true);
      }}
      onDragLeave={() => setOver(false)}
      onDrop={(event) => {
        event.preventDefault();
        setOver(false);
        accept(event.dataTransfer.files[0]);
      }}
      className={[
        'rounded-xl border-2 border-dashed transition-colors',
        over ? 'border-accent bg-surface-alt' : 'border-border bg-surface',
        compact ? 'px-4 py-3' : 'px-8 py-12 text-center',
      ].join(' ')}
    >
      <input
        ref={input}
        id={inputId}
        type="file"
        accept=".pose"
        className="sr-only"
        onChange={(event) => {
          accept(event.target.files?.[0]);
          // Clear it, so choosing the same file twice still fires a change.
          event.target.value = '';
        }}
      />
      <div className={compact ? 'flex items-center justify-between gap-4' : ''}>
        <div>
          <label
            htmlFor={inputId}
            className="cursor-pointer rounded-md font-medium text-accent hover:text-accent-hover focus-within:outline-2 focus-within:outline-offset-2 focus-within:outline-accent"
          >
            Choose a .pose file
          </label>
          <span className="text-fg-muted"> or drop one here</span>
        </div>
        {!compact && (
          <p className="mt-3 text-sm text-fg-subtle">
            Everything runs in your browser. Your capture is never uploaded.
          </p>
        )}
      </div>
    </div>
  );
}
