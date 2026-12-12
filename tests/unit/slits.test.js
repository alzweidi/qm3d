import { describe, expect, it } from 'vitest';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { createEvolution, injectGaussian } from '../../src/physics/evolution.js';
import { createPotentialFunction } from '../../src/physics/potentials.js';
import { measureSlits, slitExperiment, slitScreen } from '../../src/physics/slits.js';

const id = 'doubleSlit';

describe('slit geometry and diagnostics', () => {
  it.each([
    ['both',     0,  0],
    ['negative', 0, 30],
    ['positive', 30, 0],
    ['closed',   30, 30],
  ])('uses the selected apertures relative to the wall centre (%s)', (openings, negative, positive) => {
    const V = createPotentialFunction(id, { openings }, 1, [1, -1, 2]);
    expect(V(1, -1, 2)).toBe(30);
    expect(V(1, -2.5, 7)).toBe(negative);
    expect(V(1, 0.5, -3)).toBe(positive);
    expect(V(1, 1, 0)).toBe(30);
    expect(V(1.5, -1, 2)).toBe(0);
  });

  it.each([
    ['x', 'y', [1, -0.5, 0.5], (i, j, k) => i + 16*(j + 16*k)],
    ['y', 'z', [0.5, 1, -0.5], (i, j, k) => k + 16*(i + 16*j)],
    ['z', 'x', [-0.5, 0.5, 1], (i, j, k) => j + 16*(k + 16*i)],
  ])('rotates wall and probe together with the %s axis', (axis, transverse, centre, index) => {
    const coord = createCoordinateArray(16, 8);
    const real = new Float64Array(16**3), imaginary = real.slice();
    // Place unequal probabilities in the two slits, the strip and the
    // downstream screen. The wave deliberately has non-unit norm.
    real[index(9, 3, 7)] = 0.1;
    real[index(10, 9, 1)] = 0.2;
    imaginary[index(10, 6, 2)] = 0.3;
    real[index(13, 5, 3)] = 0.4;
    imaginary[index(13, 5, 12)] = 0.5;
    imaginary[index(13, 15, 0)] = 0.6;
    real[index(12, 1, 10)] = 0.7;
    real[index(4, 4, 4)] = 0.8;
    const model = { id, centre, params: { axis, openings: 'negative' } };
    const result = measureSlits(real, imaginary, coord, model);
    expect(result.axis).toBe(axis);
    expect(result.transverse).toBe(transverse);
    expect(result.beyond).toBeCloseTo((0.16 + 0.25 + 0.36 + 0.49) * 0.5**3, 14);
    expect(result.inside).toBeCloseTo((0.04 + 0.09) * 0.5**3, 14);
    expect(result.screen).toBe(2.75);
    expect(slitScreen(coord, model)).toBe(result.screen);
    const profile = Array(16).fill(0);
    profile[5] = (0.16 + 0.25) * 0.5;
    profile[15] = 0.36 * 0.5;
    expect(result.values).toEqualCloseTo(profile, 14);
  });

  it('handles zero height, a screen outside the box and a screen inside a thick wall', () => {
    const real = new Float64Array(8**3).fill(1), imaginary = new Float64Array(real.length);
    const grid = createCoordinateArray(8, 4);
    const read = options => measureSlits(real, imaginary, grid, { id, ...options });
    expect(read({})).toMatchObject({ axis: 'x', transverse: 'y', screen: 0.75, inside: 8, beyond: 24 });
    expect(read({ params: { height: 0 } })).toMatchObject({ inside: 0, beyond: 24 });
    expect(read({ centre: [1.5, 0, 0] })).toMatchObject({ beyond: 0, screen: null, values: null });
    expect(read({ params: { width: 3 } })).toMatchObject({ beyond: 8, screen: null, values: null });
    expect(slitScreen(grid, { id, centre: [1.5, 0, 0] })).toBeNull();
    expect(slitScreen(grid, { id: 'free' })).toBeNull();
  });

  it('rejects invalid grids, mismatched arrays and unrelated models', () => {
    const a = new Float64Array(8);
    expect(() => measureSlits(a, a, [0], { id })).toThrow(/grid/);
    expect(() => measureSlits(a, a, [1, 1], { id })).toThrow(/grid/);
    expect(() => measureSlits([], a, [0, 1], { id })).toThrow(/grid/);
    expect(() => measureSlits(a, [], [0, 1], { id })).toThrow(/grid/);
    expect(() => measureSlits(a, a, [0, 1], { id: 'free' })).toThrow(/double slit/);
  });
});

describe('double slit launch on the production 3D grid', () => {
  it.each(['both', 'closed'])('checks diffraction and closed-wall background (%s)', openings => {
    const { N, L, mass, dtScale, absorbFrac, absorbStrength, steps, packet } = slitExperiment;
    const coord = createCoordinateArray(N, L);
    const real = new Float64Array(N**3), imaginary = real.slice();
    const model = { id, params: { openings } };
    const dt = dtScale * (L/N)**2;
    const evolution = createEvolution(coord, L, { model, mass, dt, width: absorbFrac, strength: absorbStrength });
    injectGaussian(real, imaginary, coord, L, packet);
    const initial = measureSlits(real, imaginary, coord, model);
    expect(initial.beyond).toBeLessThan(0.000002);
    expect(initial.inside).toBeLessThan(0.0002);
    let t = 0;
    for (let i = 0; i < steps; i++) t = evolution.step(real, imaginary, t);
    expect(t).toBeCloseTo(1.75, 12);
    const { beyond, inside, screen, values } = measureSlits(real, imaginary, coord, model);
    expect(inside).toBeLessThan(0.001);
    if (openings === 'closed') {
      // This includes any finite-barrier transmission and periodic re-entry.
      expect(beyond).toBeLessThan(0.0003);
    } else {
      expect(beyond).toBeGreaterThan(0.35);
      expect(beyond).toBeLessThan(0.39);
      expect(screen).toBe(3.625);
      expect(values).toEqualCloseTo(values.toReversed(), 12);
      const centre = values[N/2];
      const minimum = values[N/2 + 3], side = values[N/2 + 7];
      expect(centre).toBeGreaterThan(0);
      expect(minimum).toBeLessThan(0.15 * centre);
      expect(side).toBeGreaterThan(0.6 * centre);
      expect(side).toBeLessThan(centre);
    }
  }, 60000);
});
