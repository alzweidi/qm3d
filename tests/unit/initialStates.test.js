import { describe, expect, it } from 'vitest';
import { seedWave } from '../../src/initialStates.js';
import { calculateEnergy, calculateNorm, createCoordinateArray } from '../../src/physics/quantum.js';
import { presetHarmonic } from '../../src/physics/potentials.js';
import { lin, rmsRelativeErrorComplex } from '../utils/testUtils.js';

const N = 32, L = 10;
const coord = createCoordinateArray(N, L);
const cellVolume = (L / N) ** 3;
const kinds = ['vortex', 'linked', 'collision', 'gaussian', 'trefoil', 'orbital'];

function wave(kind, grid = coord) {
  const real = new Float32Array(grid.length ** 3);
  const imaginary = new Float32Array(grid.length ** 3);
  seedWave(kind, real, imaginary, grid, L);
  const density = real.map((r, i) => r * r + imaginary[i] ** 2);
  return { real, imaginary, density };
}

describe('initial wave functions', () => {
  for (const kind of kinds) {
    it(`loads a normalised ${kind} state independently of the previous wave`, () => {
      const { real, imaginary } = wave(kind);
      expect(calculateNorm(real, imaginary, cellVolume)).toBeCloseTo(1, 6);
      const re = new Float32Array(N ** 3).fill(1);
      const im = new Float32Array(N ** 3).fill(-1);
      seedWave(kind, re, im, coord, L);
      expect(rmsRelativeErrorComplex(re, im, real, imaginary)).toBe(0);
    });
  }

  it('gives each starting wave a distinct probability distribution', () => {
    const densities = kinds.map(kind => wave(kind).density);
    densities.forEach((a, i) => {
      for (const b of densities.slice(i + 1)) {
        const distance = a.reduce((sum, p, j) => sum + Math.abs(p - b[j]), 0);
        expect(0.5 * distance * cellVolume).toBeGreaterThan(0.01);
      }
    });
  });

  it.each([32, 64])('resolves the six alternating trefoil piercings of z = 0 at n = %i', n => {
    const { real, imaginary } = wave('trefoil', createCoordinateArray(n, L));
    // The plane bisects two grid layers. Interpolate ψ before taking its phase.
    const phase = (x, y) => {
      const i = lin(x, y, n/2 - 1, n), j = i + n*n;
      return Math.atan2(imaginary[i] + imaginary[j], real[i] + real[j]);
    };
    // u = √3/2 exp(2it), v = 1/2 exp(3it) crosses this plane at t = kπ/3.
    // Count phase turns around a small square enclosing each crossing.
    for (let k = 0; k < 6; k++) {
      const t = k * Math.PI / 3;
      const radius = 0.235 * Math.sqrt(3) / (2 - Math.cos(3*t));
      const x = Math.floor(n * (0.5 + radius*Math.cos(2*t)));
      const y = Math.floor(n * (0.5 + radius*Math.sin(2*t)));
      const h = n / 16;
      let sum = 0, previous = phase(x - h, y - h);
      const visit = angle => {
        const delta = angle - previous;
        sum += Math.atan2(Math.sin(delta), Math.cos(delta));
        previous = angle;
      };
      for (let i = -h + 1; i <= h; i++) visit(phase(x + i, y - h));
      for (let i = -h + 1; i <= h; i++) visit(phase(x + h, y + i));
      for (let i = -h + 1; i <= h; i++) visit(phase(x - i, y + h));
      for (let i = -h + 1; i <= h; i++) visit(phase(x - h, y - i));
      expect(sum / (2 * Math.PI)).toBeCloseTo(k % 2 ? 1 : -1, 6);
    }
  });

  it.each([32, 64])('gives the orbital its oscillator energy and circulating current at n = %i', n => {
    const grid = createCoordinateArray(n, L);
    const { real, imaginary } = wave('orbital', grid);
    const potential = new Float32Array(n**3);
    presetHarmonic(potential, grid, n);
    expect(calculateEnergy(real, imaginary, potential, n, L)).toBeCloseTo(4 + 1.5, 4);
    // Integrate the y component of r × j over the box. The m = ±2
    // weights are 9:1, giving ⟨Lᵧ⟩ = 1.6 before finite difference error.
    let angularMomentum = 0;
    const flux = (i, j) => real[i]*imaginary[j] - imaginary[i]*real[j];
    for (let i = 0; i < real.length; i++) {
      const x = i % n, z = Math.floor(i / (n*n));
      if (x + 1 < n) angularMomentum += grid[z] * flux(i, i + 1);
      if (z + 1 < n) angularMomentum -= grid[x] * flux(i, i + n*n);
    }
    expect(Math.abs(angularMomentum * (L/n)**2 - 1.6)).toBeLessThan((L/n)**2);
  });

  it('centres the Gaussian symmetrically on all three axes', () => {
    const { density } = wave('gaussian');
    const mid = N / 2;
    const peak = density[lin(mid, mid, mid, N)];
    expect(peak).toBeCloseTo(density.reduce((max, p) => Math.max(max, p), 0), 7);
    const asymmetry = density.reduce((sum, p, i) => sum + Math.abs(p - density[density.length - 1 - i]), 0);
    expect(asymmetry * cellVolume).toBeLessThan(1e-6);
  });

  it('aims two equal packets towards one another along x', () => {
    const { real, imaginary, density } = wave('collision');
    const line = lin(0, N / 2, N / 2, N);
    const left = density.slice(line, line + N / 2);
    const peak = left.indexOf(Math.max(...left));
    const a = line + peak, b = line + N - 1 - peak;
    expect(density[a]).toBeGreaterThan(density[line + N / 2 - 1]);
    expect(density[a]).toBeCloseTo(density[b], 6);
    // The sign of Im(ψ* ∂xψ) gives the direction of probability flow.
    const current = i => real[i] * (imaginary[i + 1] - imaginary[i - 1])
      - imaginary[i] * (real[i + 1] - real[i - 1]);
    expect(current(a)).toBeGreaterThan(0);
    expect(current(b)).toBeLessThan(0);
  });
});
