import { fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { describe, expect, it } from 'vitest';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { AnalyserPage } from './AnalyserPage.tsx';

const entry = fixtureIndex()[0]!;
const fixture = loadFixture(entry.name);
const source = loadPoseSource(fixture.source);

/**
 * Drops a capture on the page and waits for the analysis to appear.
 *
 * Goes through the drop target rather than calling `analyse` and rendering the
 * result, so the path the test exercises is the path a user takes: FileReader,
 * parse, model, render.
 *
 * A drop rather than the file input, because `user.upload` honours the input's
 * `accept=".pose"` and silently discards anything else — which would make the
 * rejection tests below pass for the wrong reason. A real drag-and-drop is not
 * filtered, so it is the path where the app's own check actually matters.
 */
function loadCapture(name = 'capture.pose', text = source) {
  const user = userEvent.setup();
  render(<AnalyserPage />);
  const file = new File([text], name, { type: 'text/xml' });
  fireEvent.drop(screen.getAllByRole('group', { name: 'Load a capture' })[0]!, {
    dataTransfer: { files: [file] },
  });
  return user;
}

/** The headline figure, read out of the card next to its label. */
function headline(): string {
  const label = screen.getByText(/forward of the bottom bracket/i);
  return label.nextElementSibling?.textContent ?? '';
}

describe('AnalyserPage', () => {
  it('opens on the dropzone with the privacy promise', () => {
    render(<AnalyserPage />);
    expect(screen.getByLabelText(/choose a \.pose file/i)).toBeInTheDocument();
    expect(screen.getByText(/never uploaded/i)).toBeInTheDocument();
  });

  /*
   * The end-to-end acceptance criterion, through the UI: a fitter drops in a
   * file and reads one number. It is checked against the fixture index rather
   * than against whatever the app happens to produce, so this test fails if the
   * model changes underneath the page.
   */
  it('reports the fore-aft balance the reference computed', async () => {
    loadCapture();
    await screen.findByText(/forward of the bottom bracket/i);
    expect(headline()).toContain(String(Math.round(entry.com2bbMean)));
  });

  it('shows the capture name once one is loaded', async () => {
    loadCapture('aero-1.pose');
    expect(await screen.findByText('aero-1.pose')).toBeInTheDocument();
  });

  /*
   * The parameters have to reach the answer, or the panel is decoration. Sacral
   * angle is the one with real leverage — it sets the direction the whole trunk
   * leaves the hip — so moving it must visibly move the number.
   *
   * Driven with `fireEvent.change` rather than arrow keys: jsdom does not
   * implement a range input's keyboard behaviour, so `{ArrowRight}` focuses the
   * slider and changes nothing, and the test would pass or fail for reasons
   * unrelated to the app.
   */
  it('reruns the whole pipeline when a rider parameter changes', async () => {
    loadCapture();
    await screen.findByText(/forward of the bottom bracket/i);
    const before = headline();

    fireEvent.change(screen.getByLabelText(/sacral angle/i), { target: { value: '70' } });

    await waitFor(() => expect(headline()).not.toBe(before));
  });

  it('offers the three anatomical planes and says what each is for', async () => {
    loadCapture();
    const group = await screen.findByRole('group', { name: 'View' });
    for (const label of ['Sagittal', 'Frontal', 'Top']) {
      expect(within(group).getByRole('button', { name: label })).toBeInTheDocument();
    }
    expect(screen.getByText(/setback, reach, knee extension/i)).toBeInTheDocument();
  });

  it('switches plane on request', async () => {
    const user = loadCapture();
    const group = await screen.findByRole('group', { name: 'View' });
    const frontal = within(group).getByRole('button', { name: 'Frontal' });
    expect(frontal).toHaveAttribute('aria-pressed', 'false');
    await user.click(frontal);
    expect(frontal).toHaveAttribute('aria-pressed', 'true');
    expect(screen.getByText(/knee tracking, hip stability/i)).toBeInTheDocument();
  });

  /*
   * More than half the figure on screen is inference. The legend saying so is
   * not decoration and must not be behind a toggle.
   */
  it('always shows the key distinguishing measurement from inference', async () => {
    loadCapture();
    expect(await screen.findByText('Measured')).toBeInTheDocument();
    expect(screen.getByText('Reconstructed')).toBeInTheDocument();
    expect(screen.getByText('Inferred')).toBeInTheDocument();
    expect(screen.getByText(/mirrored half a stroke later/i)).toBeInTheDocument();
  });

  it('reports capture quality, passes included', async () => {
    loadCapture();
    expect(await screen.findByText('Fitted crank length')).toBeInTheDocument();
    expect(screen.getByText('Pedal revolutions')).toBeInTheDocument();
    expect(screen.getByText('Marker tracking')).toBeInTheDocument();
  });

  /*
   * The knee panel is the one purely measured view, so it has to name which
   * side it is reading and quantify what it shows -- the picture is not to
   * scale, so the millimetres beside it are the actual result.
   */
  it('quantifies knee tracking on the measured side', async () => {
    loadCapture();
    const heading = await screen.findByText(/knee tracking —/i);
    expect(heading.textContent).toMatch(/\(measured\)/);
    expect(screen.getByText('Medio-lateral travel')).toBeInTheDocument();
    expect(screen.getByText('Variation between strokes')).toBeInTheDocument();
  });

  /*
   * Scrubbing must move the playhead and stop playback, the way every video
   * player behaves — dragging to a frame and having it slide away underneath
   * you is the failure mode.
   */
  it('gives the rider a playhead that can be scrubbed', async () => {
    loadCapture();
    const playhead = (await screen.findByLabelText('Playhead')) as HTMLInputElement;
    fireEvent.change(playhead, { target: { value: '250' } });
    expect(Number(playhead.value)).toBe(250);
    expect(screen.getByRole('button', { name: 'Play' })).toBeInTheDocument();
  });

  /*
   * Every graphic carries its own reading in words. These are not decorative
   * images with a caption elsewhere — each one is the result, and someone using
   * a screen reader has to be able to get the same number off it.
   */
  it('describes each graphic for anyone who cannot see it', async () => {
    loadCapture();
    expect(await screen.findByRole('img', { name: /^Rider at frame/i })).toBeInTheDocument();
    expect(screen.getByRole('img', { name: /frontal-plane path of the/i })).toBeInTheDocument();
    expect(
      screen.getByRole('img', { name: /whole-body centre of mass, magnified/i }),
    ).toBeInTheDocument();
  });

  it('turns down a file that is not a capture', async () => {
    loadCapture('notes.txt', 'hello');
    expect(await screen.findByText(/not a \.pose file/i)).toBeInTheDocument();
  });

  /*
   * A file with the right extension and the wrong contents must produce the
   * parser's own message rather than a blank page or a stack trace.
   */
  it('explains a capture it cannot parse', async () => {
    loadCapture('broken.pose', 'not xml at all');
    expect(await screen.findByText(/not valid XML/i)).toBeInTheDocument();
    expect(screen.queryByText(/forward of the bottom bracket/i)).not.toBeInTheDocument();
  });
});
