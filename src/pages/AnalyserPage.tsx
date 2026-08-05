/**
 * Placeholder shell for the analyser (milestone M7).
 *
 * The dropzone, parameter panel, CoM animation and com2bb chart land here once
 * the model core is ported. Kept deliberately thin so M2's CI run proves the
 * toolchain, not the UI.
 */
export function AnalyserPage() {
  return (
    <main className="mx-auto flex min-h-full max-w-3xl flex-col justify-center px-6 py-16">
      <h1 className="text-3xl font-semibold tracking-tight text-fg">vantage-com</h1>
      <p className="mt-3 text-lg text-fg-muted">
        Estimate a cyclist&rsquo;s centre of mass and fore-aft weight distribution from a Retul
        Vantage <code className="text-fg">.pose</code> capture.
      </p>
      <p className="mt-6 text-sm text-fg-subtle">
        Everything runs in your browser. Your capture is never uploaded.
      </p>
    </main>
  );
}
