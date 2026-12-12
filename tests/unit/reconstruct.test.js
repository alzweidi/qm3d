import { describe, expect, it } from 'vitest';
import { fft3d } from '../../src/physics/fft.js';
import { calculateNorm } from '../../src/physics/quantum.js';
import { createReconstruction } from '../../src/rendering/reconstruct.js';
import { fillRandomPair, lin } from '../utils/testUtils.js';

function sample(n, fn) {
  return Float32Array.from({ length: n ** 3 }, (_, i) =>
    fn(i % n, Math.floor(i / n) % n, Math.floor(i / (n * n))));
}

describe('periodic reconstruction', () => {
  it('retains the phase, density and norm of a resolved travelling wave near the cutoff', () => {
    const n = 8;
    const phase = (x, y, z) => 2 * Math.PI * (3 * x - 3 * y + z) / n;
    const field = createReconstruction(n);
    const re = sample(n, (...p) => Math.cos(phase(...p)));
    const im = sample(n, (...p) => Math.sin(phase(...p)));
    field.update(re, im);
    expect(calculateNorm(field.real, field.imaginary, 1 / (2 * n) ** 3))
      .toBeCloseTo(calculateNorm(re, im, 1 / n ** 3), 7);
    let phaseError = 0, densityError = 0;
    field.real.forEach((re, i) => {
      const m = 2 * n;
      const angle = phase(i % m, Math.floor(i / m) % m, Math.floor(i / (m * m))) / 2;
      const im = field.imaginary[i];
      phaseError = Math.max(phaseError, Math.abs(re - Math.cos(angle)), Math.abs(im - Math.sin(angle)));
      densityError = Math.max(densityError, Math.abs(1 - re * re - im * im));
    });
    expect(phaseError).toBeLessThan(1e-6);
    expect(densityError).toBeLessThan(1e-6);
  });

  it('interpolates a real Nyquist mode on all three axes as a product of cosines', () => {
    const n = 8;
    const field = createReconstruction(n);
    field.update(sample(n, (x, y, z) => (-1) ** (x + y + z)), new Float32Array(n ** 3));
    const cosine = j => [1, 0, -1, 0][j % 4];
    const expected = sample(2 * n, (x, y, z) => cosine(x) * cosine(y) * cosine(z));
    expect(field.real.every((r, i) => r === expected[i])).toBe(true);
    expect(field.imaginary.every(v => v === 0)).toBe(true);
    expect(calculateNorm(field.real, field.imaginary, 1 / (2 * n) ** 3)).toBe(1 / 8);
  });

  it('resolves an interference node halfway between the final and first samples', () => {
    const n = 8;
    const field = createReconstruction(n);
    field.update(sample(n, x => Math.sin(2 * Math.PI * (x + 0.5) / n)), new Float32Array(n ** 3));
    expect(field.real[2 * n - 1]).toBeCloseTo(0, 7);
    expect(field.imaginary[2 * n - 1]).toBeCloseTo(0, 7);
    expect(field.real[2 * n - 2]).toBeLessThan(0);
    expect(field.real[0]).toBeGreaterThan(0);
  });

  it('copies native samples, halves Nyquist power per interpolated axis and reuses buffers', () => {
    const n = 32;
    const field = createReconstruction(n);
    const { real, imaginary } = field;
    const [re, im] = fillRandomPair(new Float32Array(n ** 3), new Float32Array(n ** 3));
    // Parseval on the native spectrum. Splitting a coefficient c into
    // c/2 at each sign gives 2|c/2|² per ambiguous axis, independently.
    const a = Float64Array.from(re), b = Float64Array.from(im);
    fft3d(a, b, n, false, new Float64Array(n), new Float64Array(n));
    let expectedPower = 0;
    for (let z = 0; z < n; z++) for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const i = lin(x, y, z, n);
      const splitAxes = [x, y, z].filter(k => k === n / 2).length;
      expectedPower += (a[i] ** 2 + b[i] ** 2) / 2 ** splitAxes;
    }
    field.update(re, im);
    expect(calculateNorm(real, imaginary, 1 / (2 * n) ** 3)).toBeCloseTo(expectedPower / n ** 6, 7);
    const even = (x, y, z) => lin(2 * x, 2 * y, 2 * z, 2 * n);
    expect(sample(n, (...p) => real[even(...p)]).every((v, i) => v === re[i])).toBe(true);
    expect(sample(n, (...p) => imaginary[even(...p)]).every((v, i) => v === im[i])).toBe(true);
    field.update(re.fill(0), im.fill(0));
    expect(field.real).toBe(real);
    expect(field.imaginary).toBe(imaginary);
    expect(calculateNorm(real, imaginary, 1)).toBe(0);
  });
});
