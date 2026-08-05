import { describe, expect, it } from 'vitest';
import { MARKERS } from '../model/markers.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { PoseParseError } from './errors.ts';
import { parsePose } from './poseParser.ts';

/**
 * Builds a minimal but structurally valid `.pose` document, so the malformed
 * cases below differ from a good file in exactly one respect.
 */
function buildPose(overrides: { header?: string; frames?: string; root?: string } = {}): string {
  const root = overrides.root ?? 'Motion';
  const header =
    overrides.header ??
    `<title>test</title>
     <dateTime>2021-01-26T14:08:47</dateTime>
     <upward>0.0 -1.0 0.0</upward>
     <forward>1.0 0.0 0.0</forward>
     <viewedSide>L</viewedSide>
     <psoX>19.5</psoX>
     <psoZ>-43.0</psoZ>`;
  const frames =
    overrides.frames ??
    [0, 1]
      .map(
        (f) =>
          `<stxyz>${MARKERS.map(
            (m, i) => `<${m}>s ${(12 + f * 0.055 + i * 0.0046).toFixed(4)} 1.0 2.0 3.0</${m}>`,
          ).join('')}</stxyz>`,
      )
      .join('');
  return `<${root}>${header}${frames}</${root}>`;
}

describe('parsePose — real captures', () => {
  for (const entry of fixtureIndex()) {
    describe(entry.name, () => {
      const fixture = loadFixture(entry.name);
      const pose = parsePose(loadPoseSource(entry.source));

      it('reads the header, including the per-session pedal spindle offset', () => {
        expect(pose.title).toBe(fixture.header.title);
        expect(pose.dateTime).toBe(fixture.header.dateTime);
        expect(pose.upward).toEqual(fixture.header.upward);
        expect(pose.forward).toEqual(fixture.header.forward);
        expect(pose.viewedSide).toBe(fixture.header.viewedSide);
        expect(pose.psoX).toBe(fixture.header.psoX);
        expect(pose.psoZ).toBe(fixture.header.psoZ);
      });

      it('reads every frame', () => {
        expect(pose.frameCount).toBe(fixture.header.nFrames);
        expect(pose.sampleRate).toBeCloseTo(fixture.header.sampleRate, 6);
      });

      // Exact equality, not approximate: parsing is a decimal-string to double
      // conversion and nothing else. Any drift here would be a real defect, not
      // floating-point noise.
      for (const marker of MARKERS) {
        it(`reproduces every ${marker} sample exactly`, () => {
          const expected = fixture.parsed[marker];
          const track = pose.markers[marker];
          expect(Array.from(track.time)).toEqual(expected.map((row) => row[0]));
          expect(Array.from(track.x)).toEqual(expected.map((row) => row[1]));
          expect(Array.from(track.y)).toEqual(expected.map((row) => row[2]));
          expect(Array.from(track.z)).toEqual(expected.map((row) => row[3]));
        });
      }

      /*
       * The headline requirement of this milestone. Vantage samples markers
       * sequentially, so a frame spans roughly 32 ms rather than being an
       * instant. Collapsing the eight tracks onto one frame timestamp would
       * look harmless and would quietly smear the fastest-moving segments.
       */
      it('keeps each marker on its own timeline instead of one per frame', () => {
        const firstTimes = MARKERS.map((m) => pose.markers[m].time[0] ?? NaN);
        expect(new Set(firstTimes).size).toBe(MARKERS.length);

        const skews = firstTimes.slice(1).map((t, i) => t - (firstTimes[i] ?? NaN));
        for (const skew of skews) {
          expect(skew).toBeCloseTo(0.0046, 4);
        }
      });
    });
  }

  it('finds no dropped or reconstructed samples in the reference captures', () => {
    for (const entry of fixtureIndex()) {
      expect(parsePose(loadPoseSource(entry.source)).flaggedSamples).toBe(0);
    }
  });
});

describe('parsePose — malformed input', () => {
  it('accepts the synthetic baseline, so the cases below differ in one respect', () => {
    expect(() => parsePose(buildPose())).not.toThrow();
  });

  it('rejects text that is not XML', () => {
    expect(() => parsePose('this is not a pose file')).toThrow(PoseParseError);
  });

  it('rejects XML that is not a Motion document', () => {
    expect(() => parsePose(buildPose({ root: 'Route' }))).toThrow(
      /does not look like a .pose file/,
    );
  });

  it('rejects a capture with no frames', () => {
    expect(() => parsePose(buildPose({ frames: '' }))).toThrow(/no motion frames/);
  });

  it('rejects a capture too short to give a sample rate', () => {
    const one = `<stxyz>${MARKERS.map((m) => `<${m}>s 12.0 1.0 2.0 3.0</${m}>`).join('')}</stxyz>`;
    expect(() => parsePose(buildPose({ frames: one }))).toThrow(/only 1 frame/);
  });

  it('names the frame and marker when a frame is incomplete', () => {
    const frames = buildPose().replace(/<kn>[^<]*<\/kn>/, '');
    expect(() => parsePose(frames)).toThrow(/Frame 0 is missing marker\(s\): kn/);
  });

  it('names the frame and marker when a sample is not numeric', () => {
    const frames = buildPose().replace(/<kn>s ([\d.]+) 1\.0/, '<kn>s $1 nope');
    expect(() => parsePose(frames)).toThrow(/marker "kn" x is not a number/);
  });

  it('rejects a sample with the wrong number of fields', () => {
    const frames = buildPose().replace(/<hp>[^<]*<\/hp>/, '<hp>s 12.0 1.0 2.0</hp>');
    expect(() => parsePose(frames)).toThrow(/found 4 values/);
  });

  /*
   * The spindle offset is per fit session, not a constant. Defaulting it to
   * zero is precisely the assumption that put the original port 14 mm out, so
   * a file without it must fail loudly rather than produce a plausible number.
   */
  it('refuses to guess a missing pedal spindle offset', () => {
    const header = `<title>t</title><upward>0 -1 0</upward><forward>1 0 0</forward>
      <viewedSide>L</viewedSide><psoZ>-43.0</psoZ>`;
    expect(() => parsePose(buildPose({ header }))).toThrow(/missing its <psoX> value/);
  });

  it('rejects an unrecognised viewed side', () => {
    const header = buildPose().match(/<Motion>([\s\S]*?)<stxyz>/)?.[1] ?? '';
    expect(() =>
      parsePose(buildPose({ header: header.replace('<viewedSide>L<', '<viewedSide>middle<') })),
    ).toThrow(/should be "L" or "R"/);
  });

  it('rejects a direction vector that is not three numbers', () => {
    const header = buildPose().match(/<Motion>([\s\S]*?)<stxyz>/)?.[1] ?? '';
    expect(() =>
      parsePose(
        buildPose({ header: header.replace('<upward>0.0 -1.0 0.0<', '<upward>0.0 -1.0<') }),
      ),
    ).toThrow(/should hold three numbers/);
  });
});
