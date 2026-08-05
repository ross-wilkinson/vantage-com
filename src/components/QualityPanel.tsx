import { AlertTriangle, Check } from 'lucide-react';
import type { Finding } from '../view/quality.ts';

/**
 * What the tool checked, and what it found.
 *
 * Shown in full, passes included. A panel that appears only when something is
 * wrong teaches people that silence means nothing was checked; one that always
 * lists what it looked at teaches them what the tool does and does not know.
 */

export function QualityPanel({
  findings,
  className,
}: {
  readonly findings: readonly Finding[];
  readonly className?: string;
}) {
  return (
    <ul className={['space-y-2.5', className].filter(Boolean).join(' ')}>
      {findings.map((finding) => (
        <li key={finding.id} className="flex gap-2.5">
          <span
            className={[
              'mt-0.5 shrink-0',
              finding.level === 'warn' ? 'text-warn' : 'text-fg-subtle',
            ].join(' ')}
            aria-hidden="true"
          >
            {finding.level === 'warn' ? <AlertTriangle size={15} /> : <Check size={15} />}
          </span>
          <div className="min-w-0">
            <div className="flex flex-wrap items-baseline gap-x-2">
              <span className="text-sm text-fg">{finding.label}</span>
              <span className="text-sm tabular-nums text-fg-muted">{finding.value}</span>
              <span className="sr-only">
                {finding.level === 'warn' ? '— warning' : '— within expected range'}
              </span>
            </div>
            {finding.note && <p className="mt-0.5 text-xs text-fg-subtle">{finding.note}</p>}
          </div>
        </li>
      ))}
    </ul>
  );
}
