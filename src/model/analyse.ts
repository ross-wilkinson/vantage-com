import { parsePose, type Pose } from '../parsers/poseParser.ts';
import { buildBodyModel, resolveParams, type BodyModel, type BodyParams } from './bodyModel.ts';
import {
  bottomBracket,
  foreAftBalance,
  type BottomBracket,
  type ForeAftBalance,
} from './bottomBracket.ts';
import { centreOfMass, type CentreOfMass } from './com.ts';
import { DEFAULT_RATE, resample, type ResampleMethod, type Resampled } from './resample.ts';

/**
 * The whole pipeline, from file text to the numbers a fitter reads.
 *
 * One function so the UI has a single thing to call, and every intermediate
 * stage kept on the result so the viewer can draw them. Nothing here is new —
 * it is the five stages of the model in order, with the wiring stated once
 * rather than reassembled at each call site.
 *
 *   text → parse → resample → body model → centre of mass → bottom bracket
 */

export interface AnalysisOptions extends Partial<BodyParams> {
  /** Output grid, samples per second. */
  rate?: number;
  method?: ResampleMethod;
}

export interface Analysis {
  readonly params: BodyParams;
  readonly pose: Pose;
  readonly resampled: Resampled;
  readonly model: BodyModel;
  readonly centreOfMass: CentreOfMass;
  readonly bottomBracket: BottomBracket;
  readonly balance: ForeAftBalance;
}

export function analyse(source: string, options: AnalysisOptions = {}): Analysis {
  const { rate = DEFAULT_RATE, method = 'cubic', ...rest } = options;
  const params = resolveParams(rest);

  const pose = parsePose(source);
  const resampled = resample(pose, { rate, method });
  const model = buildBodyModel(pose, resampled, params);
  const com = centreOfMass(model, params);
  const bb = bottomBracket(model, pose);

  return {
    params,
    pose,
    resampled,
    model,
    centreOfMass: com,
    bottomBracket: bb,
    balance: foreAftBalance(com.com, bb),
  };
}
