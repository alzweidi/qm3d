import { describe, expect, it } from 'vitest';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { createSectionSampler } from '../../src/rendering/section.js';
import { fillRandomPair } from '../utils/testUtils.js';

describe('spectral slices', () => {
  for (const n of [32, 64]) {
    it(`resolves both signs just below Nyquist on every section of a ${n}³ grid`, () => {
      const coord = createCoordinateArray(n, 1);
      const phase = (x, y, z) => 2 * Math.PI * ((n / 2 - 1) * (x - y) + 3 * z);
      const re = new Float32Array(n ** 3), im = new Float32Array(n ** 3);
      let i = 0;
      for (const z of coord) for (const y of coord) for (const x of coord) {
        re[i] = Math.cos(phase(x, y, z));
        im[i++] = Math.sin(phase(x, y, z));
      }

      const slice = createSectionSampler(n);
      expect(slice.size).toBe(256);
      const pixels = createCoordinateArray(slice.size, 1);
      const depth = -0.137;
      for (const axis of ['x', 'y', 'z']) {
        slice.update(re, im, axis, depth);
        const phaseAt = (u, v) => axis === 'x' ? phase(depth, u, v)
          : axis === 'y' ? phase(u, depth, v) : phase(u, v, depth);
        let error = 0;
        i = 0;
        for (const v of pixels) for (const u of pixels) {
          const angle = phaseAt(u, v);
          error = Math.max(error, Math.abs(slice.real[i] - Math.cos(angle)),
            Math.abs(slice.imaginary[i] - Math.sin(angle)));
          i++;
        }
        expect(error).toBeLessThan(1e-6);
        // Deliberately probe between texels, including both periodic faces.
        for (const [u, v] of [[0, 0], [-0.2341, 0.021], [0.5, -0.5]]) {
          const point = slice.sample(u, v);
          expect(point.real).toBeCloseTo(Math.cos(phaseAt(u, v)), 5);
          expect(point.imaginary).toBeCloseTo(Math.sin(phaseAt(u, v)), 5);
        }
      }
    });
  }

  it('interpolates a real Nyquist checkerboard as cosines relative to the first sample', () => {
    const n = 8;
    const re = Float32Array.from({ length: n ** 3 }, (_, i) =>
      (-1) ** (i % n + Math.floor(i / n) % n + Math.floor(i / (n*n))));
    const im = new Float32Array(n ** 3);
    const slice = createSectionSampler(n, 32);
    const pixels = createCoordinateArray(slice.size, 1);
    const origin = -0.5 + 0.5 / n, depth = origin + 0.25 / n;
    const cosine = x => Math.cos(Math.PI * n * (x - origin));
    const value = (u, v) => cosine(u) * cosine(v) * cosine(depth);
    slice.update(re, im, 'z', depth);
    expect(slice.imaginary.every(v => v === 0)).toBe(true);
    let error = 0;
    slice.real.forEach((r, i) => {
      const expected = value(pixels[i % slice.size], pixels[Math.floor(i / slice.size)]);
      error = Math.max(error, Math.abs(r - expected));
    });
    expect(error).toBeLessThan(1e-6);
    for (const [u, v] of [[origin, origin], [0, 0.12], [-0.2781, 0.345]]) {
      const point = slice.sample(u, v);
      expect(point.real).toBeCloseTo(value(u, v), 6);
      expect(point.imaginary).toBe(0);
    }
    // A pure imaginary input must get the same cosine, with no real leakage.
    const expected = slice.real.slice();
    slice.update(im, re, 'z', depth);
    expect(slice.real.every(v => v === 0)).toBe(true);
    expect(slice.imaginary).toEqualCloseTo(expected, 6);
  });

  it('resolves a node between samples and gives identical values on opposite faces', () => {
    const n = 8, z = createCoordinateArray(n, 1);
    const re = Float32Array.from({ length: n ** 3 }, (_, i) => Math.sin(2 * Math.PI * z[Math.floor(i / (n*n))]));
    const im = re.map(r => r / 2);
    const slice = createSectionSampler(n, 32);
    const { real, imaginary } = slice;
    slice.update(re, im, 'z', 0);
    expect(real.every(r => Math.abs(r) < 1e-7)).toBe(true);
    expect(imaginary.every(s => Math.abs(s) < 1e-7)).toBe(true);
    slice.update(re, im, 'y', -0.5);
    const face = real.slice();
    expect(face[0]).toBeLessThan(0);
    expect(face.at(-1)).toBeGreaterThan(0);
    expect(slice.sample(0.1, 0).real).toBeCloseTo(0, 6);
    slice.update(re, im, 'y', 0.5);
    expect(real).toEqual(face);
    slice.update(re.fill(0), im.fill(0), 'x', 0.125);
    expect(slice.real).toBe(real);
    expect(slice.imaginary).toBe(imaginary);
    expect(real.every(r => r === 0) && imaginary.every(s => s === 0)).toBe(true);
    expect(slice.sample(0.1, 0.2)).toEqual({ real: 0, imaginary: 0 });
  });

  it('loses half the Nyquist power along each upsampled axis of a random slice', () => {
    const n = 8;
    const [re, im] = fillRandomPair(new Float32Array(n ** 3), new Float32Array(n ** 3));
    const slice = createSectionSampler(n, 32);
    slice.update(re, im, 'z', -0.5 + 0.5 / n);
    // A projection onto alternating signs isolates that axis's Nyquist
    // coefficient. Correct for the shared corner counted in both projections.
    function expected(field) {
      let total = 0, xEdge = 0, yEdge = 0, corner = 0;
      for (let i = 0; i < n; i++) {
        let row = 0, column = 0;
        for (let j = 0; j < n; j++) {
          total += field[i*n+j] ** 2;
          row += (-1) ** j * field[i*n+j];
          column += (-1) ** j * field[j*n+i];
        }
        xEdge += row ** 2 / n;
        yEdge += column ** 2 / n;
        corner += (-1) ** i * row;
      }
      return (total - (xEdge + yEdge) / 2 + (corner / n) ** 2 / 4) / n ** 2;
    }
    const power = field => field.reduce((sum, v) => sum + v*v, 0) / field.length;
    expect(power(slice.real)).toBeCloseTo(expected(re), 6);
    expect(power(slice.imaginary)).toBeCloseTo(expected(im), 6);
  });

  it('selects native samples without changing the source arrays', () => {
    const n = 8;
    const re = Float32Array.from({ length: n ** 3 }, (_, i) => i / n ** 3);
    const im = re.map(r => 1 - r);
    const slice = createSectionSampler(n, n);
    slice.update(re, im, 'z', (3 + 0.5) / n - 0.5);
    expect(slice.real.every((r, i) => Math.abs(r - re[3 * n*n + i]) < 1e-6)).toBe(true);
    expect(slice.imaginary.every((s, i) => Math.abs(s - im[3 * n*n + i]) < 1e-6)).toBe(true);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const point = slice.sample((x + 0.5) / n - 0.5, (y + 0.5) / n - 0.5);
      const i = 3 * n*n + y*n + x;
      expect(point.real).toBeCloseTo(re[i], 6);
      expect(point.imaginary).toBeCloseTo(im[i], 6);
    }
    expect(re.every((r, i) => r === i / n ** 3 && im[i] === 1 - r)).toBe(true);
  });
});
