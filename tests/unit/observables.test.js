import { describe, expect, it } from 'vitest';
import { createObservables } from '../../src/physics/observables.js';

function sample(n, length, field) {
  const real = new Float64Array(n ** 3), imaginary = new Float64Array(n ** 3), V = new Float64Array(n ** 3);
  const coords = Array.from({ length: n }, (_, j) => ((j + 0.5) / n - 0.5) * length);
  let i = 0;
  for (const z of coords) for (const y of coords) for (const x of coords) {
    [real[i], imaginary[i], V[i] = 0] = field(x, y, z);
    i++;
  }
  return { real, imaginary, V };
}

describe('wave observables', () => {
  it('resolves signed angular wave numbers and kinetic energy at non-unit mass', () => {
    const n = 16, L = 8;
    const measure = createObservables(n, L);
    const k = 2 * Math.PI / L;
    const { real, imaginary, V } = sample(n, L, (x, y, z) => {
      const phase = k * (3*x - 2*y + z);
      return [Math.cos(phase), Math.sin(phase), -2];
    });
    const before = [real.slice(), imaginary.slice(), V.slice()];
    const result = measure(real, imaginary, V, 4);
    expect(result.probability).toBeCloseTo(L ** 3, 10);
    expect(result.momentum).toEqualCloseTo([3*k, -2*k, k], 12);
    expect(result.sigmaP).toEqualCloseTo([0, 0, 0], 12);
    expect(result.position).toEqualCloseTo([0, 0, 0], 12);
    const gridSpread = (L / n) * Math.sqrt((n*n - 1) / 12);
    expect(result.sigmaX).toEqualCloseTo(Array(3).fill(gridSpread), 12);
    expect(result.kinetic).toBeCloseTo(14 * k ** 2 / 8, 12);
    expect(result.potential).toBeCloseTo(-2, 12);
    expect(result.energy).toBeCloseTo(14 * k ** 2 / 8 - 2, 12);
    expect(result.highK).toBeLessThan(1e-24);
    expect([real, imaginary, V]).toEqual(before);
  });

  it('counts each near-limit mode once and splits the Nyquist weight between signs', () => {
    const n = 16, L = 2*Math.PI;
    const measure = createObservables(n, L);
    const { real, imaginary } = sample(n, L, (x, y, z) => {
      // The first mode has a large magnitude but each component is below
      // 80% of Nyquist. The other mode meets the cutoff on all three axes.
      const a = 6*x + 6*y - 6*z;
      const b = -8*x - 7*y + 7*z;
      return [3*Math.cos(a) + 4*Math.cos(b), 3*Math.sin(a) + 4*Math.sin(b)];
    });
    const result = measure(real, imaginary);
    expect(result.highK).toBeCloseTo(16/25, 12);
    expect(result.momentum).toEqualCloseTo([54/25, -58/25, 58/25], 12);
    const spread = Math.sqrt((9*36 + 16*64) / 25 - (54/25)**2);
    expect(result.sigmaP).toEqualCloseTo([spread, 13*12/25, 13*12/25], 12);
    expect(result.energy).toBeCloseTo((9*108 + 16*162) / (25*2), 11);
    expect(result.potential).toBe(0);
  });

  it('assigns zero mean momentum but nonzero kinetic energy to a real alternating field', () => {
    const n = 8, L = 4, k = Math.PI * n/L;
    const real = Float64Array.from({ length: n**3 }, (_, j) => j % 2 ? -2 : 2);
    const result = createObservables(n, L)(real, new Float64Array(n**3));
    expect(result.momentum).toEqualCloseTo([0, 0, 0], 13);
    expect(result.sigmaP).toEqualCloseTo([k, 0, 0], 13);
    expect(result.kinetic).toBeCloseTo(k*k/2, 12);
  });

  it('reproduces ground-state energies and minimum uncertainties of a displaced anisotropic oscillator', () => {
    const n = 32, L = 12, m = 2;
    const omega = [0.5, 0.75, 0.625];
    const centre = [0.5, -0.75, 0.25];
    const { real, imaginary, V } = sample(n, L, (x, y, z) => {
      let exponent = 0, potential = 0;
      for (const [i, q] of [x, y, z].entries()) {
        const term = 0.5 * m * omega[i] * (q - centre[i]) ** 2;
        exponent += term;
        potential += omega[i] * term;
      }
      return [Math.exp(-exponent), 0, potential];
    });
    const result = createObservables(n, L)(real, imaginary, V, m);
    const energy = (omega[0] + omega[1] + omega[2]) / 2;
    expect(result.energy).toBeCloseTo(energy, 10);
    expect(result.kinetic).toBeCloseTo(energy / 2, 10);
    expect(result.potential).toBeCloseTo(energy / 2, 10);
    expect(result.position).toEqualCloseTo(centre, 10);
    expect(result.momentum).toEqualCloseTo([0, 0, 0], 10);
    expect(result.sigmaX).toEqualCloseTo(omega.map(w => Math.sqrt(1 / (2*m*w))), 10);
    expect(result.sigmaP).toEqualCloseTo(omega.map(w => Math.sqrt(m*w / 2)), 10);
    expect(result.sigmaX.map((x, i) => x * result.sigmaP[i])).toEqualCloseTo([0.5, 0.5, 0.5], 10);
  });

  it('distinguishes survival probability from conditional expectations and clears reusable buffers', () => {
    const n = 8, L = 4;
    const measure = createObservables(n, L);
    const real = new Float32Array(n ** 3), imaginary = real.slice(), V = real.slice();
    expect(measure(real, imaginary, V)).toBeNull();
    // A local absorber reduces the amplitude on the right by half.
    const left = 2 + n * (3 + n*5), right = left + 3;
    real[left] = 2;
    imaginary[right] = 2;
    V[left] = -1;
    V[right] = 4;
    const start = measure(real, imaginary, V);
    imaginary[right] *= 0.5;
    const remaining = measure(real, imaginary, V);
    expect(start.probability).toBe(1);
    expect(start.potential).toBe(1.5);
    expect(remaining.probability).toBe(5/8);
    expect(remaining.potential).toBe(0);
    expect(remaining.position).toEqualCloseTo([-0.45, -0.25, 0.75], 12);
    expect(remaining.sigmaX).toEqualCloseTo([0.6, 0, 0], 12);
    // A further uniform loss and global phase shift leave all conditional
    // measurements unchanged, even at very small surviving probabilities.
    const faded = measure(imaginary.map(a => -a * 2 ** -50), real.map(a => a * 2 ** -50), V);
    expect(faded.probability / remaining.probability).toBe(2 ** -100);
    expect({ ...faded, probability: remaining.probability }).toEqual(remaining);
    expect(measure(real.fill(0), imaginary.fill(0), V)).toBeNull();
  });

  it('validates the domain, mass and all source lengths', () => {
    for (const n of [1, 3, 4.1]) expect(() => createObservables(n, 2)).toThrow(RangeError);
    for (const L of [0, NaN]) expect(() => createObservables(2, L)).toThrow(RangeError);
    const measure = createObservables(2, 2);
    const a = new Float64Array(8);
    for (const mass of [-1, Infinity]) expect(() => measure(a, a, null, mass)).toThrow(RangeError);
    expect(() => measure([], a)).toThrow(RangeError);
    expect(() => measure(a, [])).toThrow(RangeError);
    expect(() => measure(a, a, [])).toThrow(RangeError);
  });
});
