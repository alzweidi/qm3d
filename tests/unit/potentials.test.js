import { describe, it, expect } from 'vitest';
import {
  buildPotential,
  createPotentialFunction as potential,
  potentialModels,
  POTENTIAL_PRESETS,
  presetFree,
  presetPlaneBarrier,
  presetBoxWell,
  presetSphere,
  presetHarmonic,
} from '../../src/physics/potentials.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';

function lin(x, y, z, N) {
  return x + N * (y + N * z);
}

describe('potentials.js', () => {
  it('presetFree sets all zeros', () => {
    const N = 4;
    const size = N * N * N;
    const V = new Float32Array(size);
    V.fill(7);
    presetFree(V);
    for (let i = 0; i < size; i++) expect(V[i]).toBe(0);
  });

  it('presetPlaneBarrier applies V0 for x>0 only', () => {
    const N = 4;
    const L = 2;
    const coord = createCoordinateArray(N, L);
    const size = N * N * N;
    const V = new Float32Array(size);
    const V0 = 5;
    presetPlaneBarrier(V, coord, N, V0);

    for (let z = 0; z < N; z++) {
      for (let y = 0; y < N; y++) {
        for (let x = 0; x < N; x++) {
          const id = lin(x, y, z, N);
          if (coord[x] > 0) expect(V[id]).toBe(V0);
          else expect(V[id]).toBe(0);
        }
      }
    }
  });

  it('presetBoxWell sets V0 inside central cube only', () => {
    const N = 6;
    const L = 12;
    const coord = createCoordinateArray(N, L);
    const V = new Float32Array(N * N * N);
    const V0 = -6;
    presetBoxWell(V, coord, N, L, V0);

    const w = L * 0.4;
    for (let z = 0; z < N; z++) {
      for (let y = 0; y < N; y++) {
        for (let x = 0; x < N; x++) {
          const id = lin(x, y, z, N);
          const inside = Math.abs(coord[x]) < w / 2 && Math.abs(coord[y]) < w / 2 && Math.abs(coord[z]) < w / 2;
          expect(V[id]).toBe(inside ? V0 : 0);
        }
      }
    }
  });

  it('presetSphere sets V0 for r<R only', () => {
    const N = 6;
    const L = 12;
    const coord = createCoordinateArray(N, L);
    const V = new Float32Array(N * N * N);
    const V0 = -8;
    presetSphere(V, coord, N, L, V0);

    const R = L * 0.25;
    const R2 = R * R;
    for (let z = 0; z < N; z++) {
      for (let y = 0; y < N; y++) {
        for (let x = 0; x < N; x++) {
          const id = lin(x, y, z, N);
          const r2 = coord[x] * coord[x] + coord[y] * coord[y] + coord[z] * coord[z];
          expect(V[id]).toBe(r2 < R2 ? V0 : 0);
        }
      }
    }
  });

  it('presetHarmonic yields 0.5*omega^2*r^2 and scales with omega^2', () => {
    const N = 4;
    const L = 8;
    const coord = createCoordinateArray(N, L);
    const V1 = new Float32Array(N * N * N);
    const V2 = new Float32Array(N * N * N);
    const w1 = 1;
    const w2 = 2;

    presetHarmonic(V1, coord, N, w1);
    presetHarmonic(V2, coord, N, w2);

    for (let i = 0; i < V1.length; i++) {
      expect(Math.abs(V2[i] - 4 * V1[i])).toBeLessThan(1e-12);
    }
  });
});

describe('static potential catalogue', () => {
  it('samples every profile on the same shifted, x-fastest lattice as the solver', () => {
    const grid = createCoordinateArray(8, 6);
    const centre = [0.25, -0.5, 1.125];
    const field = new Float64Array(grid.length ** 3);
    expect(new Set(potentialModels.map(m => m.id)).size).toBe(potentialModels.length);
    for (const model of potentialModels) {
      const V = potential(model.id, {}, 2.5);
      field.fill(NaN);
      buildPotential(field, grid, model.id, {}, 2.5, centre);
      let i = 0, maxError = 0;
      for (const z of grid) for (const y of grid) for (const x of grid) {
        const expected = V(x - centre[0], y - centre[1], z - centre[2]);
        maxError = Math.max(maxError, Math.abs(field[i++] - expected));
      }
      expect(maxError).toBe(0);
    }
  });

  it('keeps control defaults on the slider increments and all parameter limits finite', () => {
    const grid = createCoordinateArray(8, 16);
    const field = new Float32Array(grid.length ** 3);
    for (const model of potentialModels) {
      for (const p of model.params) {
        if (p.options) {
          expect(p.options).toContain(p.value);
        } else {
          const ticks = (p.value - p.min) / p.step;
          expect(ticks).toBeCloseTo(Math.round(ticks), 8);
        }
      }
      for (const end of ['min', 'max']) {
        const params = Object.fromEntries(model.params.map(p => [p.key, p[end] ?? p.value]));
        buildPotential(field, grid, model.id, params, 4, [7, -7, 2]);
        expect(field.every(Number.isFinite)).toBe(true);
      }
    }
  });

  it('validates before writing to the live grid', () => {
    const field = new Float64Array(8).fill(7);
    const coord = [-1, 1];
    expect(() => buildPotential(field, [0], 'free')).toThrow(/per grid cell/);
    expect(() => buildPotential([], [], 'free')).toThrow(/finite grid/);
    expect(() => buildPotential(field, [NaN, 0], 'force')).toThrow(/finite grid/);
    expect(() => buildPotential(field, coord, 'unknown')).toThrow(/Unknown potential/);
    expect(() => buildPotential(field, coord, 'step', { axis: 'xy' })).toThrow(/axis/);
    expect(() => buildPotential(field, coord, 'gaussian', { sigma: 0 })).toThrow(/sigma/);
    expect(() => buildPotential(field, coord, 'lattice', { period: Infinity })).toThrow(/period/);
    expect(() => buildPotential(field, coord, 'step', { height: 21 })).toThrow(/height/);
    expect(() => buildPotential(field, coord, 'harmonic', {}, NaN)).toThrow(/Mass/);
    expect(() => buildPotential(field, coord, 'harmonic', {}, 0)).toThrow(/Mass/);
    expect(() => buildPotential(field, coord, 'free', {}, 1, [1, 2])).toThrow(/centre/);
    expect(field.every(v => v === 7)).toBe(true);
  });

  it('preserves the old preset defaults, including the historical step', () => {
    const grid = createCoordinateArray(8, 10);
    const field = new Float32Array(8 ** 3);
    const legacy = new Float32Array(field.length);
    const equivalents = { planeBarrier: 'step', boxWell: 'box', sphere: 'sphere' };
    for (const [name, preset] of Object.entries(POTENTIAL_PRESETS)) {
      if (name === 'sphere' || name === 'boxWell') preset(legacy, grid, 8, 10);
      else preset(legacy, grid, 8);
      buildPotential(field, grid, equivalents[name] ?? name);
      expect(field).toEqual(legacy);
    }
  });
});

describe('static potential profiles', () => {
  it('distinguishes a step, a finite slab and a pair of slabs', () => {
    const step = potential('step', { height: -3, axis: 'y' }, 1, [0, 2, 0]);
    const barrier = potential('barrier', { height: 3, width: 2, axis: 'y' }, 1, [0, 2, 0]);
    expect(step(4, 2, 0)).toBe(0);
    expect(step(4, 20, 0)).toBe(-3);
    expect(barrier(4, 2, 0)).toBe(3);
    expect(barrier(4, 3, 0)).toBe(0);
    expect(barrier(4, 20, 0)).toBe(0);
    const pair = potential('doubleBarrier', { height: 7, gap: 2, width: 1 });
    expect([-2, -1.5, 0, 1, 1.5, 2].map(x => pair(x, 0, 2))).toEqual([0, 7, 0, 7, 7, 0]);
  });

  it('rotates the slit wall, both openings and the opaque central strip together', () => {
    const wall = potential('doubleSlit', { axis: 'z', height: 9, width: 1, gap: 2, slitWidth: 1 });
    expect(wall(0, 0, 0)).toBe(9);
    for (const sign of [-1, 1]) {
      expect(wall(sign * 1.5, 3, 0)).toBe(0);
      expect(wall(sign * 2.5, 0, 0)).toBe(9);
      expect(wall(0, 0, sign * 0.6)).toBe(0);
    }
  });

  it('uses independent box side lengths and a spherical cutoff', () => {
    const box = potential('box', { widthX: 2, widthY: 4, widthZ: 6, depth: 3 });
    expect(box(0.9, 1.9, 2.9)).toBe(-3);
    expect(box(1.1, 0, 0)).toBe(0);
    expect(box(0, -2.1, 0)).toBe(0);
    expect(box(0, 0, 3.1)).toBe(0);
    const sphere = potential('sphere', { radius: 5, depth: 7 });
    expect(sphere(3, 3, 0)).toBe(-7);
    expect(sphere(3, 4, 0)).toBe(0);
  });

  it('gives a mass-dependent oscillator with independent frequencies and free axes', () => {
    const trap = potential('harmonic', { omegaX: 0, omegaY: 2, omegaZ: 3 }, 3);
    expect(trap(100, 0, 0)).toBe(0);
    expect(trap(100, 2, 3)).toBe(1.5 * (16 + 81));
  });

  it('places the two quartic minima a distance d apart with the requested central barrier', () => {
    const well = potential('doubleWell', { height: 3, separation: 6, omega: 2, axis: 'y' }, 3);
    expect(well(0, -3, 0)).toBe(0);
    expect(well(0, 3, 0)).toBe(0);
    expect(well(0, 0, 0)).toBe(3);
    expect(well(0, 6, 0)).toBe(27);
    expect(well(1, 3, 2)).toBe(30);
  });

  it('makes the ring minimum a circle and separates radial and axial confinement', () => {
    const trap = potential('ring', { omegaZ: 2, omegaR: 3, radius: 5 }, 4);
    expect(trap(3, 4, 0)).toBe(0);
    expect(trap(0, -5, 0)).toBe(0);
    expect(trap(3, 4, 1)).toBe(8);
    expect(trap(6, 0, 0)).toBe(18);
  });

  it('uses signed Gaussian peak energy and standard deviation', () => {
    const V = potential('gaussian', { sigma: 2, amplitude: -7 });
    expect(V(0, 0, 0)).toBe(-7);
    expect(V(0, 0, 2)).toBeCloseTo(-7 * Math.exp(-0.5), 12);
    expect(V(0, 2, 0)).toBe(V(2, 0, 0));
  });

  it('regularises the Coulomb core and recovers it at zero Yukawa screening', () => {
    const params = { softening: 0.5, coupling: 3 };
    const coulomb = potential('coulomb', params);
    expect(coulomb(0, 0, 0)).toBe(-6);
    expect(coulomb(3, 4, 0)).toBeCloseTo(-3 / Math.sqrt(25.25), 12);
    const unscreened = potential('yukawa', { ...params, kappa: 0 });
    expect(unscreened(3, 4, 0)).toBe(coulomb(3, 4, 0));
    const screened = potential('yukawa', { ...params, kappa: 2 });
    expect(screened(0, 0, 0)).toBeCloseTo(-6 * Math.exp(-1), 12);
    expect(potential('coulomb', { coupling: -1 })(0, 0, 0)).toBeGreaterThan(0);
  });

  it('uses the lattice period as the site spacing and depth per active axis', () => {
    const V = potential('lattice', { period: 2, depth: 4, axes: 'xz' });
    expect(V(2, 1, 0)).toBeCloseTo(0, 12);
    expect(V(1, 1, 2)).toBeCloseTo(4, 12);
    expect(V(3, 1, -1)).toBeCloseTo(8, 12);
  });

  it('matches F = −∇V and a constant energy shift', () => {
    const V = potential('force', { force: 2.5, axis: 'z' });
    expect((V(8, 9, -1) - V(2, 4, 1)) / 2).toBe(2.5);
    expect(potential('constant', { offset: -4 })(6, 3, 1)).toBe(-4);
    expect(potential('free')(6, 3, 1)).toBe(0);
  });

  it('sets Morse dissociation at zero and the radial minimum at −D', () => {
    const V = potential('morse', { depth: 6, radius: 2, alpha: 1 });
    expect(V(0, -2, 0)).toBe(-6);
    expect(V(0, 2 - Math.log(2), 0)).toBeCloseTo(0, 12);
    expect(V(0, 0, 0)).toBeGreaterThan(0);
    expect(V(100, 0, 0)).toBeCloseTo(0, 12);
  });
});
