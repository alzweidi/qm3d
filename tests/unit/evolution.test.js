import { describe, expect, it } from 'vitest';
import { createEvolution, injectGaussian } from '../../src/physics/evolution.js';
import { createObservables } from '../../src/physics/observables.js';
import { potentialModels } from '../../src/physics/potentials.js';
import { seedWave } from '../../src/initialStates.js';
import {
  buildKineticExponentials, calculateEnergy, calculateNorm, createCoordinateArray, createKSpaceArrays,
} from '../../src/physics/quantum.js';
import { rmsRelativeErrorComplex as relativeError } from '../utils/testUtils.js';

function wave(n, L) {
  const coord = createCoordinateArray(n, L);
  const re = new Float64Array(n**3), im = new Float64Array(n**3);
  return { coord, re, im, dv: (L/n)**3 };
}

const packet = {
  centre: [-0.7, 0.4, -0.2], widths: [0.65, 0.8, 0.9],
  k: [1.2, -0.7, 0.45], amplitude: 1, phase: 0.2,
};

describe('propagation against exact solutions in units of ħ = 1', () => {
  it.each([0.5, 2.5])('gives the full plane-wave phase with mass %f and an energy offset', mass => {
    const n = 8, L = 7, dt = 0.125;
    const { coord, re, im, dv } = wave(n, L);
    const model = { id: 'custom', source: '-1.25' };
    const evolution = createEvolution(coord, L, { dt, mass, model });
    expect(evolution.dynamic).toBe(false);
    const k = 2*Math.PI/L;
    const energy = (1 + 4 + 9)*k*k/(2*mass) - 1.25;
    function plane(t) {
      let i = 0;
      for (const z of coord) for (const y of coord) for (const x of coord) {
        const phase = k*(x - 2*y + 3*z) - energy*t;
        re[i] = Math.cos(phase) / L**1.5;
        im[i++] = Math.sin(phase) / L**1.5;
      }
    }
    plane(0);
    const a = re.slice(), b = im.slice();
    let t = 0;
    for (let i = 0; i < 8; i++) t = evolution.step(a, b, t);
    expect(t).toBe(1);
    plane(t);
    expect(relativeError(a, b, re, im)).toBeLessThan(1e-12);
    expect(calculateNorm(a, b, dv)).toBeCloseTo(1, 12);
    expect(calculateEnergy(a, b, evolution.sample(t), n, L, mass)).toBeCloseTo(energy, 11);
  });

  it.each([2, 4])('converges at order %i for the exact oscillator ground state', order => {
    const n = 32, L = 14, mass = 1.25, omega = 0.8;
    const { coord, re, im } = wave(n, L);
    const model = { id: 'harmonic', params: { omegaX: omega, omegaY: omega, omegaZ: omega } };
    const mw = mass * omega;
    let i = 0;
    for (const z of coord) for (const y of coord) for (const x of coord) {
      re[i++] = (mw/Math.PI)**0.75 * Math.exp(-0.5*mw*(x*x + y*y + z*z));
    }
    // At t = 1 only the phase has changed, by −E₀t with E₀ = 3ω/2.
    const targetRe = re.map(v => v * Math.cos(-1.5 * omega));
    const targetIm = re.map(v => v * Math.sin(-1.5 * omega));
    function error(steps) {
      const { step } = createEvolution(coord, L, { dt: 1/steps, mass, model, order });
      const a = re.slice(), b = im.slice();
      for (let j = 0; j < steps; j++) step(a, b, j/steps);
      return relativeError(a, b, targetRe, targetIm);
    }
    const coarse = error(8), fine = error(16);
    expect(Math.abs(coarse/fine / 2**order - 1)).toBeLessThan(0.01);
    expect(fine).toBeLessThan(order === 2 ? 5e-4 : 1e-6);
  });

  it('matches the free Gaussian centre and density spread independently along each axis', () => {
    const n = 32, L = 14, mass = 1.6, dt = 0.5;
    const { coord, re, im, dv } = wave(n, L);
    expect(injectGaussian(re, im, coord, L, packet)).toBe(true);
    const { step } = createEvolution(coord, L, { mass, dt });
    for (const t of [0, dt]) {
      if (t > 0) step(re, im, 0);
      expect(calculateNorm(re, im, dv)).toBeCloseTo(1, 11);
      for (let axis = 0; axis < 3; axis++) {
        let mean = 0, second = 0;
        const stride = n**axis;
        for (let i = 0; i < re.length; i++) {
          const x = coord[Math.floor(i / stride) % n];
          const p = (re[i]**2 + im[i]**2) * dv;
          mean += p*x;
          second += p*x*x;
        }
        const sigma = packet.widths[axis];
        expect(mean).toBeCloseTo(packet.centre[axis] + packet.k[axis]*t/mass, 10);
        expect(Math.sqrt(second - mean**2)).toBeCloseTo(Math.hypot(sigma, t/(2*mass*sigma)), 10);
      }
    }
  });

  it('uses a time-dependent field at the midpoint and reports its value at the endpoint', () => {
    const { coord, re, im } = wave(4, 4);
    const dt = 0.25, t = 0.5;
    const model = { id: 'custom', source: 't^2' };
    const evolution = createEvolution(coord, 4, { dt, model });
    expect(evolution.dynamic).toBe(true);
    const V = evolution.sample(t);
    expect(V.every(v => v === t*t)).toBe(true);
    // A uniform state has zero kinetic energy. Both kicks must use V(t + dt/2).
    re.fill(1);
    const end = evolution.step(re, im, t);
    const phase = -dt * (t + dt/2)**2;
    expect(re.every(v => Math.abs(v - Math.cos(phase)) < 1e-14)).toBe(true);
    expect(im.every(v => Math.abs(v - Math.sin(phase)) < 1e-14)).toBe(true);
    expect(evolution.sample(end)).toBe(V);
    expect(V.every(v => v === end**2)).toBe(true);
  });

  it('follows the exact momentum and converges in position under a ramped force', () => {
    const n = 32, L = 14, mass = 1.6, duration = 0.5;
    const measure = createObservables(n, L);
    const model = { id: 'custom', source: '-(0.4 + 1.2*t)*x' };
    // Ehrenfest equations d⟨p⟩/dt = 0.4 + 1.2 t, d⟨x⟩/dt = ⟨p⟩/m.
    const p = packet.k[0] + 0.4*duration + 0.6*duration**2;
    const x = packet.centre[0] + (packet.k[0]*duration + 0.2*duration**2 + 0.2*duration**3)/mass;
    function error(steps) {
      const { coord, re, im } = wave(n, L);
      injectGaussian(re, im, coord, L, packet);
      const evolution = createEvolution(coord, L, { mass, model, dt: duration/steps });
      let t = 0;
      for (let i = 0; i < steps; i++) t = evolution.step(re, im, t);
      const { momentum, position } = measure(re, im, evolution.sample(t), mass);
      expect(momentum[0]).toBeCloseTo(p, 9);
      expect(momentum[1]).toBeCloseTo(packet.k[1], 9);
      return Math.abs(position[0] - x);
    }
    const coarse = error(4), fine = error(8);
    expect(coarse / fine).toBeCloseTo(4, 5);
    expect(fine).toBeLessThan(0.00013);
  });
});

describe('catalogue propagation at the default grid spacing', () => {
  it.each(potentialModels)('keeps probability and energy finite for $name at the control limits', definition => {
    const n = 32, L = 10, dt = 0.08 * (L/n)**2;
    const { re, im, coord, dv } = wave(n, L);
    seedWave('trefoil', re, im, coord, L);
    const measure = createObservables(n, L);
    for (const [corner, mass] of [['value', 1], ['min', 0.25], ['max', 5]]) {
      const params = Object.fromEntries(definition.params.map(p => [p.key, p[corner] ?? p.value]));
      const model = { id: definition.id, params };
      for (const [order, width] of [[2, 0.15], [2, 0], [4, 0]]) {
        const evolution = createEvolution(coord, L, { model, mass, dt, order, width, strength: 3 });
        const a = re.slice(), b = im.slice();
        let t = 0, previous = calculateNorm(a, b, dv);
        for (let i = 0; i < 5; i++) {
          t = evolution.step(a, b, t);
          const remaining = calculateNorm(a, b, dv);
          if (width) expect(remaining).toBeLessThanOrEqual(previous + 1e-12);
          else expect(Math.abs(remaining - 1)).toBeLessThan(1e-12);
          previous = remaining;
        }
        expect(Number.isFinite(measure(a, b, evolution.sample(t), mass).energy)).toBe(true);
      }
    }
  });
});

describe('superposition, boundaries and validation', () => {
  it('preserves relative coefficients for unequal widths and rejects cancellation without changing ψ', () => {
    const { coord, re, im, dv } = wave(8, 8);
    const basis = { ...packet, k: [0, 0, 0], phase: 0 };
    injectGaussian(re, im, coord, 8, basis);
    const before = re.slice();
    expect(injectGaussian(re, im, coord, 8, { ...basis, phase: Math.PI })).toBe(false);
    expect(re).toEqual(before);
    expect(im.every(v => v === 0)).toBe(true);
    const wide = { ...basis, widths: [2, 1.5, 1], phase: Math.PI/2, amplitude: 0.5 };
    expect(injectGaussian(re, im, coord, 8, wide)).toBe(true);
    expect(im.every(v => v > 0)).toBe(true);
    const zero = new Float64Array(re.length);
    expect(calculateNorm(re, zero, dv)).toBeCloseTo(0.8, 12);
    expect(calculateNorm(zero, im, dv)).toBeCloseTo(0.2, 12);
  });

  it.each([2, 4])('reverses a noncommuting kinetic and potential split at order %i', order => {
    const { coord, re, im, dv } = wave(8, 8);
    injectGaussian(re, im, coord, 8, packet);
    const a = re.slice(), b = im.slice();
    const model = { id: 'harmonic' };
    let t = 0;
    for (const dt of [0.125, -0.125]) {
      const { step } = createEvolution(coord, 8, { dt, order, model });
      for (let i = 0; i < 12; i++) t = step(re, im, t);
      expect(calculateNorm(re, im, dv)).toBeCloseTo(1, 11);
    }
    expect(t).toBe(0);
    expect(relativeError(re, im, a, b)).toBeLessThan(1e-12);
  });

  it('applies the predicted absorber decay and retains the loss when it is disabled', () => {
    // L = 2π gives integer wave numbers. At dt = 4π each kinetic phase is
    // a multiple of 2π, isolating the combined action of both damping kicks.
    const L = 2*Math.PI, dt = 4*Math.PI, strength = 0.25;
    const { coord, re, im, dv } = wave(8, L);
    re.fill(L**-1.5);
    const absorbing = createEvolution(coord, L, { dt, width: 0.25, strength });
    absorbing.step(re, im, 0);
    const corner = 3 * (1 - 0.5/2)**4;
    expect(re[0]).toBeCloseTo(L**-1.5 * Math.exp(-dt*strength*corner), 13);
    const remaining = calculateNorm(re, im, dv);
    expect(remaining).toBeLessThan(1);
    expect(remaining).toBeGreaterThan(0);
    createEvolution(coord, L, { dt: 0.1, width: 0.25, strength: 0 }).step(re, im, dt);
    expect(calculateNorm(re, im, dv)).toBeCloseTo(remaining, 13);
  });

  it.each([0.25, 0.5])('rejects invalid endpoint or midpoint samples without partial writes for dt=%f', dt => {
    const { coord, re, im } = wave(4, 4);
    const model = { id: 'custom', source: '1/(1.75 - x - t)' };
    const evolution = createEvolution(coord, 4, { dt, model });
    injectGaussian(re, im, coord, 4, packet);
    const V = evolution.sample(0);
    const a = re.slice(), b = im.slice(), original = V.slice();
    expect(() => evolution.step(re, im, 0)).toThrow(/invalid V/);
    expect(V).toEqual(original);
    expect(re).toEqual(a);
    expect(im).toEqual(b);
  });

  it('rejects invalid Hamiltonians, grid sizes and unsafe integration settings', () => {
    const coord = createCoordinateArray(4, 4);
    const build = options => createEvolution(coord, 4, { dt: 0.1, ...options });
    const cap = { width: 0.1, strength: 1 };
    for (const dt of [0, NaN, Infinity]) expect(() => build({ dt })).toThrow(/time step/);
    expect(() => build({ order: 3 })).toThrow(/order/);
    expect(() => build({ ...cap, dt: -0.1 })).toThrow(/backward/);
    expect(() => build({ ...cap, order: 4 })).toThrow(/fourth order/);
    expect(() => build({ order: 4, model: { id: 'custom', source: 'x*t' } })).toThrow(/fourth order/);
    expect(() => build({ model: { id: 'custom', source: '-1.1e6' } })).toThrow(/invalid V/);
    const singular = build({ model: { id: 'custom', source: '1/t' } });
    expect(() => singular.step(new Float64Array(64), new Float64Array(64), 0)).toThrow(/invalid V/);
    expect(() => createKSpaceArrays(4.5, 4)).toThrow(/power of two/);
    const k = createKSpaceArrays(4, 4);
    const buffer = new Float64Array(2 * 4**3);
    for (const mass of [0, -1, Infinity]) {
      expect(() => buildKineticExponentials(buffer, k, 4, 0.1, mass)).toThrow(/mass/);
    }
    expect(() => buildKineticExponentials(buffer, k, 8, 0.1)).toThrow(/size/);
  });
});
