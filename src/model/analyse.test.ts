import { describe, expect, it } from 'vitest';
import { PoseParseError } from '../parsers/errors.ts';
import { fixtureIndex, loadFixture, loadPoseSource } from '../test/fixtures.ts';
import { analyse } from './analyse.ts';
import { DEFAULT_RATE } from './resample.ts';

describe('analyse — the whole pipeline', () => {
  const entry = fixtureIndex()[0];
  if (entry === undefined) throw new Error('no fixtures');
  const fixture = loadFixture(entry.name);
  const source = loadPoseSource(fixture.source);

  it('goes from file text to a fore-aft balance with no options at all', () => {
    const result = analyse(source);
    expect(result.params.sex).toBe('male');
    expect(result.resampled.rate).toBe(DEFAULT_RATE);
    expect(Number.isFinite(result.balance.mean)).toBe(true);
    expect(result.balance.com2bb).toHaveLength(result.model.time.length);
  });

  it('keeps every intermediate stage for the viewer to draw', () => {
    const result = analyse(source);
    const n = result.model.time.length;
    expect(result.centreOfMass.com.x).toHaveLength(n);
    expect(result.centreOfMass.segments.com).toHaveLength(16);
    expect(result.bottomBracket.spindle.x).toHaveLength(n);
    expect(result.pose.frameCount).toBeGreaterThan(0);
  });

  /*
   * The parameters a fitter can change must reach the answer. Rider mass is the
   * subtle one: it does nothing on its own, and only matters through the shoe
   * correction — so it is checked with shoes on.
   */
  it('threads every parameter through to the result', () => {
    const base = analyse(source).balance.mean;
    expect(analyse(source, { sacralAngle: 64 }).balance.mean).not.toBeCloseTo(base, 2);
    expect(analyse(source, { sex: 'female' }).balance.mean).not.toBeCloseTo(base, 2);
    expect(analyse(source, { shoeMass: 3 }).balance.mean).not.toBeCloseTo(base, 2);
    expect(analyse(source, { mass: 55, shoeMass: 1 }).balance.mean).not.toBeCloseTo(base, 3);
  });

  /*
   * Interpolation method is a genuine choice rather than a quality setting: the
   * sensitivity analysis put the two within half a millimetre of each other on
   * the final number. Linear is there for anyone who wants the model to contain
   * no invented curvature at all.
   */
  it('lands in the same place whichever interpolation is chosen', () => {
    const cubic = analyse(source, { method: 'cubic' }).balance.mean;
    const linear = analyse(source, { method: 'linear' }).balance.mean;
    expect(linear).not.toBe(cubic);
    expect(Math.abs(linear - cubic)).toBeLessThan(0.5);
  });

  it('is barely moved by halving the resampling rate', () => {
    const fine = analyse(source, { rate: 200 }).balance.mean;
    const coarse = analyse(source, { rate: 100 }).balance.mean;
    expect(Math.abs(fine - coarse)).toBeLessThan(2);
  });

  it('reports a bad file as a parse error rather than a mysterious number', () => {
    expect(() => analyse('not xml at all')).toThrow(PoseParseError);
    expect(() => analyse(source, { mass: -5 })).toThrow(/positive number of kilograms/);
    expect(() => analyse(source, { rate: 0 })).toThrow(/positive number/);
  });
});
