import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { instantiateEngine } from '../../src/engine/wasm.js';
import { installEngine } from '../../src/engine/periodic.js';
import { MODEL_SIZE, injectPacket, oscillatorInitial, samplePotential, seedInitial, writeModel } from '../../src/engine/fields.js';
import { createCoordinateArray, calculateNorm } from '../../src/physics/quantum.js';
import { buildPotential, potentialModels } from '../../src/physics/potentials.js';
import { compilePotential } from '../../src/physics/expression.js';
import { injectGaussian } from '../../src/physics/evolution.js';
import { prepareOscillator } from '../../src/physics/oscillator.js';
import { seedWave } from '../../src/initialStates.js';

const engine = await instantiateEngine(readFileSync('src/engine/qm3d.wasm'));
const n = 16, length = 10, mass = 1.32;
const coord = createCoordinateArray(n, length);
const grid = () => new Float64Array(n**3);
const centre = [0.125, -0.625, 0.25];
afterEach(() => installEngine(null));

function compare(actual, expected, tolerance = 3e-13) {
  let error = 0;
  for (let i = 0; i < actual.length; i++) {
    error = Math.max(error, Math.abs(actual[i] - expected[i]) / Math.max(1, Math.abs(expected[i])));
  }
  expect(error).toBeLessThan(tolerance);
}

describe('rust potential grids', () => {
  it.each(potentialModels)('matches every cell of $id at the defaults and range endpoints', model => {
    for (let j = 0; j < 8; j++) {
      const params = {};
      if (j) for (const p of model.params) {
        params[p.key] = p.options ? p.options[(j-1) % p.options.length] : j % 2 ? p.min : p.max;
      }
      const ref = grid(), rust = grid();
      installEngine(null);
      buildPotential(ref, coord, model.id, params, mass, centre);
      installEngine(engine);
      expect(samplePotential(rust, coord, { id: model.id, params, centre }, mass)).toBe(true);
      compare(rust, ref);
    }
  });

  it.each([
    'x^2+y^2+z^2-r^2 + sin(t*π)',
    'min(1/max(0,-0),1) + max(1/min(-0,0),-1)',
    '\uFEFFx + \uFEFF1',
    'max(-x^2, y) + min(.4, exp(-r^2/2)) + 2^3^2',
    'step(−x+z) * sin(y+t) + sinh(.2*x) - cosh(.1*y) + tanh(2*t)',
    'sqrt(abs(x*y*z)) - log(1 + r) + tan(0.1*x) + cos(2e+1*t)',
  ])('evaluates %s in global coordinates', source => {
    const ref = grid(), rust = grid();
    const evaluate = compilePotential(source);
    installEngine(engine);
    for (const time of [-0.25, 0, 1.4]) {
      let i = 0;
      for (const z of coord) for (const y of coord) for (const x of coord) ref[i++] = evaluate(x, y, z, time);
      expect(samplePotential(rust, coord, { id: 'custom', source }, mass, time)).toBe(true);
      compare(rust, ref);
    }
  });

  it('keeps the caller’s grid intact on failure', () => {
    const result = grid().fill(17);
    installEngine(engine);
    for (const source of ['1/0', 'x + \u00851', 'x*1e8', 'sin(', '1\0+1', 'min(42,0/0)', 'x'.repeat(257)]) {
      expect(samplePotential(result, coord, { id: 'custom', source }, mass)).toBeUndefined();
    }
    const data = new Float64Array(MODEL_SIZE);
    for (const model of [
      { id: 'unknown' }, { id: 'step', params: { axis: 'q' } }, { id: 'barrier', params: { height: 50 } },
      { id: 'free', centre: [Infinity, 0, 0] },
    ]) expect(writeModel(data, model)).toBe(false);
    expect(writeModel(data.subarray(1), { id: 'free' })).toBe(false);
    expect(result.every(v => v === 17)).toBe(true);
  });
});

describe('rust initial states', () => {
  it.each(['gaussian', 'vortex', 'orbital', 'linked', 'trefoil', 'collision'])('matches the %s example', kind => {
    const x = grid(), y = grid(), a = grid(), b = grid();
    seedWave(kind, x, y, coord, length);
    installEngine(engine);
    expect(seedInitial(kind, a, b, coord, length)).toBe(true);
    compare(a, x);
    compare(b, y);
    expect(calculateNorm(a, b, (length/n)**3)).toBeCloseTo(1, 12);
    seedWave(kind, a, b, coord, length);
    compare(a, x);
  });

  it('retains the anisotropic oscillator normalisation and energy', () => {
    const model = { id: 'harmonic', centre, params: { omegaX: 0.9, omegaY: 1.3, omegaZ: 0.6 } };
    const numbers = [6, 1, 3];
    const x = grid(), y = grid(), a = grid(), b = grid().fill(77);
    const ref = prepareOscillator(x, y, coord, mass, model, numbers);
    installEngine(engine);
    const rust = oscillatorInitial(a, b, coord, mass, model, numbers);
    expect(rust.energy).toBe(ref.energy);
    expect(rust.retained).toBeCloseTo(ref.retained, 13);
    compare(a, x);
    compare(b, y);
    expect(prepareOscillator(a, b, coord, mass, model, numbers)).toEqual(rust);
    expect(oscillatorInitial(a, b, coord, mass, model, [0])).toBeUndefined();
    expect(oscillatorInitial(a, b, coord, mass, { id: 'free' }, numbers)).toBeUndefined();
    expect(oscillatorInitial(a, b, coord, mass, { ...model, centre: [0] }, numbers)).toBeUndefined();
  });

  it('adds a coherent masked packet and preserves the previous wave on cancellation', () => {
    const params = { centre, widths: [0.57, 1, 2], k: [2, 3, -4], amplitude: 1, phase: 1.2 };
    const mask = grid().map((_, i) => Number(i%3 === 0));
    const x = grid(), y = grid(), a = grid(), b = grid();
    expect(injectGaussian(x, y, coord, length, params, mask)).toBe(true);
    installEngine(engine);
    expect(injectPacket(a, b, coord, length, params, mask)).toBe(true);
    compare(a, x);
    compare(b, y);
    const saved = a.slice();
    expect(injectGaussian(a, b, coord, length, { ...params, phase: params.phase + Math.PI }, mask)).toBe(false);
    expect(a).toEqual(saved);
    expect(injectPacket(a, b, coord, length, { ...params, widths: [0, 1, 1] })).toBeUndefined();
    expect(injectPacket(a, b, coord, length, { ...params, amplitude: NaN })).toBeUndefined();
  });
});
