import { fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { describe, expect, it } from 'vitest';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { AnalyserPage } from './AnalyserPage.tsx';

const entry = fixtureIndex()[0]!;
const fixture = loadFixture(entry.name);
const source = loadPoseSource(fixture.source);

/** A capture from each side, for the tests that switch between them. */
const sided = (side: 'Left' | 'Right') => {
  const found = fixtureIndex().find((f) => f.source.includes(`(${side})`))!;
  return loadPoseSource(loadFixture(found.name).source);
};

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
  drop(name, text);
  return user;
}

/** Drops a file on the page as it stands, without rendering a fresh one. */
function drop(name: string, text: string) {
  const file = new File([text], name, { type: 'text/xml' });
  fireEvent.drop(screen.getAllByRole('group', { name: 'Load a capture' })[0]!, {
    dataTransfer: { files: [file] },
  });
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

  /*
   * Loading a second capture from the other side moved every readout and left
   * the camera where the first one had put it — so the picture was drawn from
   * the far side of the new rider, bike backwards, the reconstruction over the
   * limb it was invented from. It reads as the old file's orientation and
   * colouring surviving into the new one.
   *
   * The caption is the assertion because it is a claim about the camera, not
   * about the data: it can only say "from the left" if the camera is actually
   * there. Every number on the page was already correct while this was broken,
   * which is why no existing test noticed.
   */
  it('re-aims the camera when the next capture was filmed from the other side', async () => {
    loadCapture('right.pose', sided('Right'));
    expect(await screen.findByText(/from the right, where it was filmed/i)).toBeInTheDocument();

    drop('left.pose', sided('Left'));

    expect(await screen.findByText(/from the left, where it was filmed/i)).toBeInTheDocument();
    const group = screen.getByRole('group', { name: 'View' });
    expect(within(group).getByRole('button', { name: 'Sagittal' })).toHaveAttribute(
      'aria-pressed',
      'true',
    );
  });

  /*
   * On the top view rather than the frontal one, because frontal is a quarter
   * turn whichever side was filmed — a test written against it would pass
   * whether or not the camera followed anything.
   */
  it('keeps the viewer in the plane they were reading across that switch', async () => {
    const user = loadCapture('right.pose', sided('Right'));
    const group = await screen.findByRole('group', { name: 'View' });
    await user.click(within(group).getByRole('button', { name: 'Top' }));
    expect(screen.getByText(/measured right side at the bottom/i)).toBeInTheDocument();

    drop('left.pose', sided('Left'));

    expect(await screen.findByText(/measured left side at the bottom/i)).toBeInTheDocument();
    expect(within(group).getByRole('button', { name: 'Top' })).toHaveAttribute(
      'aria-pressed',
      'true',
    );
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
    const user = loadCapture();
    await user.click(await screen.findByRole('button', { name: /capture quality/i }));
    expect(screen.getByText('Crank length')).toBeVisible();
    expect(screen.getByText('Pedal revolutions')).toBeVisible();
    expect(screen.getByText('Marker tracking')).toBeVisible();
  });

  /*
   * The checks are collapsed by default, which is only defensible because the
   * trigger carries the verdict. A reader who never opens it must still be told
   * that something needs looking at — a disclosure that reads the same whether
   * or not anything is wrong is a disclosure that hides things.
   */
  it('says how the checks came out without being opened', async () => {
    loadCapture();
    const trigger = await screen.findByRole('button', { name: /capture quality/i });
    expect(trigger).toHaveAttribute('aria-expanded', 'false');
    expect(trigger.textContent).toMatch(/all \d+ checks pass|\d+ of \d+ to look at/);
    expect(screen.getByText('Crank length')).not.toBeVisible();
  });

  /*
   * Cranks are made in 2.5 mm steps, so a fitted 173.4 is a 172.5 crank plus
   * error. Reporting the raw fit alone claims a precision the circle fit does
   * not have; reporting only the rounded value hides how far off it was, which
   * is the part that says whether to trust the bottom bracket underneath it.
   */
  it('reports the crank as a length that exists, with the raw fit beside it', async () => {
    const user = loadCapture();
    await user.click(await screen.findByRole('button', { name: /capture quality/i }));
    expect(
      screen.getByText(/^1(65|67\.5|70|72\.5|75|77\.5|80) mm \(fitted \d+\.\d\)$/),
    ).toBeInTheDocument();
  });

  /*
   * The rpm is on the headline card. Repeating it in the checklist gave one
   * measurement two printings in the same card, which reads as two numbers.
   */
  it('does not print the cadence twice', async () => {
    const user = loadCapture();
    await user.click(await screen.findByRole('button', { name: /capture quality/i }));
    expect(screen.getAllByText(/^\d+ rpm$/)).toHaveLength(1);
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

  /*
   * The fore-aft millimetres are the measurement; the wheel split is what a
   * frame designer or a fitter actually acts on. It has to be on the page, in
   * kilograms as well as percent, and it has to say out loud that the bicycle's
   * own mass is not in it — otherwise it reads as a full weight distribution.
   */
  it('reports what each wheel is carrying', async () => {
    loadCapture();
    expect(await screen.findByText('Rider load, front wheel')).toBeInTheDocument();
    expect(screen.getByText('Rider load, rear wheel')).toBeInTheDocument();
    expect(screen.getByText(/rider only, and static/i)).toBeInTheDocument();
  });

  it('moves the wheel split when the bicycle underneath the rider changes', async () => {
    loadCapture();
    const label = await screen.findByText('Rider load, front wheel');
    const before = label.nextElementSibling?.textContent;

    fireEvent.change(screen.getByLabelText(/wheelbase/i), { target: { value: '1120' } });

    await waitFor(() => expect(label.nextElementSibling?.textContent).not.toBe(before));
  });

  it('puts the centre of mass energy in joules, and says what it leaves out', async () => {
    loadCapture();
    expect(
      await screen.findByRole('img', { name: /mechanical energy of the centre of mass/i }),
    ).toBeInTheDocument();
    expect(screen.getByText('Potential')).toBeInTheDocument();
    expect(
      screen.getByText(/segmental motion relative to the centre of mass is not counted/i),
    ).toBeInTheDocument();
  });

  /*
   * The whole point of showing all three series is that a reader can see they
   * do not cancel, and that only works if they share a scale. A magnified
   * kinetic trace drawn beside an unmagnified potential one is the picture that
   * teaches the misconception.
   */
  it('shows total energy alongside its two parts, unmagnified', async () => {
    loadCapture();
    expect(await screen.findByRole('img', { name: /all on one scale/i })).toBeInTheDocument();
    for (const name of ['Total', 'Potential', 'Kinetic']) {
      expect(screen.getByText(name)).toBeInTheDocument();
    }
  });

  /*
   * The parameters are assumptions to be pushed on, which only works if pushing
   * on them is reversible. Without a way back, a fitter who has dragged four
   * sliders has no idea what the capture actually said.
   */
  it('offers a way back to the values the capture was read with', async () => {
    const user = loadCapture();
    await screen.findByText(/forward of the bottom bracket/i);
    const reset = screen.getByRole('button', { name: 'Reset' });
    expect(reset).toBeDisabled();

    fireEvent.change(screen.getByLabelText(/sacral angle/i), { target: { value: '70' } });
    const moved = headline();
    expect(reset).toBeEnabled();

    await user.click(reset);
    await waitFor(() => expect(headline()).not.toBe(moved));
    expect(reset).toBeDisabled();
  });

  /*
   * The head carries no marker at all, so its angle is the least defensible
   * number in the model. Exposing it is the honest move only if it reaches the
   * answer.
   */
  it('lets the head pitch be argued with, and the answer follows', async () => {
    loadCapture();
    await screen.findByText(/forward of the bottom bracket/i);
    const before = headline();

    fireEvent.change(screen.getByLabelText(/head pitch/i), { target: { value: '20' } });

    await waitFor(() => expect(headline()).not.toBe(before));
  });

  /*
   * A capture is of one specific person. Sliders asking whether they might have
   * had different shoulders are not questions anyone can answer, and they were
   * crowding out the four that change the reading.
   */
  it('does not offer to guess at measurements of the rider in front of you', async () => {
    loadCapture();
    await screen.findByText(/forward of the bottom bracket/i);
    expect(screen.queryByLabelText(/shoulder breadth/i)).not.toBeInTheDocument();
    expect(screen.queryByLabelText(/hip breadth/i)).not.toBeInTheDocument();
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
