import { describe, expect, it } from 'vitest';
import { createEvolution } from '../../src/physics/evolution.js';
import { prepareOscillator } from '../../src/physics/oscillator.js';
import { buildPotential } from '../../src/physics/potentials.js';
import { calculateEnergy, calculateNorm, createCoordinateArray } from '../../src/physics/quantum.js';

const harmonic = { id: 'harmonic' };

describe('Cartesian harmonic oscillator eigenstates', () => {
  it('reports the sampled continuum norm and normalises even on a truncated box', () => {
    const n = 8, L = 2, mass = 2, volume = (L/n)**3;
    const coord = createCoordinateArray(n, L);
    const re = new Float64Array(n**3), im = re.slice().fill(3);
    const expected = [];
    for (const z of coord) for (const y of coord) for (const x of coord) {
      expected.push((mass/Math.PI)**0.75 * Math.exp(-mass * (x*x + y*y + z*z)/2));
    }
    const probability = volume * expected.reduce((sum, v) => sum + v*v, 0);
    const { energy, retained } = prepareOscillator(re, im, coord, mass, harmonic, [0, 0, 0]);
    expect(energy).toBe(1.5);
    expect(retained).toBeLessThan(1);
    expect(retained).toBeCloseTo(probability, 13);
    expect(calculateNorm(re, im, volume)).toBeCloseTo(1, 13);
    expect(im.every(v => v === 0)).toBe(true);
    expect(re.every((v, i) => Math.abs(v - expected[i]/Math.sqrt(probability)) < 1e-13)).toBe(true);
  });

  it('reports quadrature overshoot on a coarse grid', () => {
    const re = new Float32Array(8), im = re.slice();
    const model = { ...harmonic, centre: [-0.5, -0.5, -0.5] };
    const { retained } = prepareOscillator(re, im, [-0.5, 0.5], 4, model, [0, 0, 0]);
    expect(retained).toBeGreaterThan(1);
    expect(calculateNorm(re, im, 1)).toBeCloseTo(1, 6);
  });

  it('matches the spectral energy, position and spread of an offset anisotropic trap', () => {
    const n = 64, L = 13, mass = 1.25, volume = (L/n)**3;
    const coord = createCoordinateArray(n, L);
    const re = new Float64Array(n**3), im = re.slice(), potential = re.slice();
    const centre = [0.25, -0.5, 0.75], numbers = [1, 3, 6];
    const params = { omegaX: 1.2, omegaY: 0.8, omegaZ: 1.6 };
    buildPotential(potential, coord, harmonic.id, params, mass, centre);
    const { energy, retained } = prepareOscillator(re, im, coord, mass, { ...harmonic, centre, params }, numbers);
    expect(energy).toBeCloseTo(15, 13);
    expect(retained).toBeCloseTo(1, 10);
    expect(calculateEnergy(re, im, potential, n, L, mass)).toBeCloseTo(energy, 9);
    for (const [axis, omega] of Object.values(params).entries()) {
      let mean = 0, variance = 0;
      const stride = n**axis;
      for (let i = 0; i < re.length; i++) {
        const x = coord[Math.floor(i / stride) % n], p = re[i]**2 * volume;
        mean += p * x;
        variance += p * (x - centre[axis])**2;
      }
      expect(mean).toBeCloseTo(centre[axis], 9);
      expect(variance).toBeCloseTo((numbers[axis] + 0.5) / (mass * omega), 9);
    }
  });

  it('prepares mutually orthogonal states for all supported levels', () => {
    const n = 32, L = 14, coord = createCoordinateArray(n, L);
    const states = [], im = new Float64Array(n**3);
    for (let k = 0; k <= 6; k++) {
      const re = new Float64Array(n**3);
      prepareOscillator(re, im, coord, 1, harmonic, [k, 0, 0]);
      for (const other of states) {
        const overlap = re.reduce((sum, value, i) => sum + value * other[i], 0) * (L/n)**3;
        expect(overlap).toBeCloseTo(0, 9);
      }
      states.push(re);
    }
  });

  it('evolves a resolved state by the predicted global phase', () => {
    const n = 32, L = 14, coord = createCoordinateArray(n, L);
    const re = new Float64Array(n**3), im = re.slice();
    const { energy } = prepareOscillator(re, im, coord, 1, harmonic, [1, 2, 0]);
    const initial = re.slice();
    const evolution = createEvolution(coord, L, { model: harmonic, dt: 0.02, order: 4 });
    const time = evolution.step(re, im, 0);
    const a = Math.cos(energy * time), b = -Math.sin(energy * time);
    let error = 0;
    for (let i = 0; i < re.length; i++) {
      error += (re[i] - a * initial[i])**2 + (im[i] - b * initial[i])**2;
    }
    expect(Math.sqrt(error * (L/n)**3)).toBeLessThan(1e-8);
  });

  it('rejects invalid inputs and negligible sampled probability without changing the wave', () => {
    const re = new Float64Array(8).fill(2), im = re.slice().fill(-1);
    const prepare = (model = harmonic, numbers = [0, 0, 0], mass = 1, coord = [-1, 1], a = re, b = im) =>
      () => prepareOscillator(a, b, coord, mass, model, numbers);
    expect(prepare({ id: 'free' })).toThrow(/harmonic/);
    for (const mass of [0, Infinity]) expect(prepare(harmonic, undefined, mass)).toThrow(/mass/);
    for (const omegaY of [0, NaN]) expect(prepare({ ...harmonic, params: { omegaY } })).toThrow(/frequencies/);
    for (const centre of [[1, 2], [1, NaN, 3]]) expect(prepare({ ...harmonic, centre })).toThrow(/coordinates/);
    for (const levels of [[1, 2], [1, -1, 0], [0, 1, 7], [1.5, 2, 3]]) expect(prepare(harmonic, levels)).toThrow(/quantum numbers/);
    for (const grid of [[0], [-1, 0.1, 1]]) expect(prepare(harmonic, undefined, 1, grid)).toThrow(/uniformly/);
    for (const [a, b] of [[re, re], [re, re.subarray()], [re, []], [[], im]]) {
      expect(prepare(harmonic, undefined, 1, undefined, a, b)).toThrow(/separate/);
    }
    expect(prepare({ ...harmonic, centre: [100, 0, 0] })).toThrow(/too little/);
    expect(prepare({ ...harmonic, params: { omegaX: 2 } }, undefined, Number.MAX_VALUE)).toThrow(/overflow/);
    expect(re.every(v => v === 2)).toBe(true);
    expect(im.every(v => v === -1)).toBe(true);
  });
});
