import { describe, expect, it } from 'vitest';
import {
  transmission, resonances, slitPattern, beat, squeeze, revival, driven, wells, bloch, scattering,
} from '../../src/lab/experiments/theory.js';
import { catalogue, defaults, readRecipe, recipeHash } from '../../src/lab/experiments/catalogue.js';
import { fft3d } from '../../src/physics/fft.js';
import { beamSpectrum, prepare } from '../../src/lab/experiments/prepare.js';
import { calculateNorm } from '../../src/physics/quantum.js';
import { modelAtTime } from '../../src/lab/wave.js';
import { validateModel } from '../../src/lab/state.js';

const pi = Math.PI;

function integral(f, a, b, n = 4000) {
  const h = (b - a) / n;
  let total = 0;
  for (let i = 0; i < n; i++) total += f(a + (i + 0.5) * h);
  return total * h;
}

describe('reduced models', () => {
  it('matches closed forms below, at and above a rectangular barrier', () => {
    expect(transmission(2, 4, 0.5)).toBeCloseTo(1 / Math.cosh(1) ** 2, 12);
    expect(transmission(3, 3, 2)).toBeCloseTo(1 / 7, 12);
    expect(transmission(4, 2, pi / 2)).toBeCloseTo(1, 12);
    expect(transmission(4, 0, 1)).toBeCloseTo(1, 12);
    expect(transmission(1, 2, 1, 0)).toBeCloseTo(transmission(1, 2, 2), 12);
  });

  it('finds narrow resonances even between plot samples', () => {
    const peaks = resonances({ height: 5, width: 1.5, gap: 4 });
    expect(peaks.length).toBeGreaterThan(3);
    expect(transmission(peaks[0], 5, 1.5)).toBeLessThan(0.001);
    for (const e of peaks) expect(transmission(e, 5, 1.5, 4)).toBeCloseTo(1, 9);
  });

  it('recovers diffraction alone for fully distinguishable paths', () => {
    const s = slitPattern({ spacing: 2, marker: 1, phase: 0.5 });
    expect(s.density(0.35)).toEqual(s.envelope(0.35));
    expect(slitPattern({ spacing: 2, marker: 0, phase: 1 }).density(0)).toBe(0);
    expect(slitPattern({ spacing: 2, marker: 0.6, phase: 0 }).visibility).toBeCloseTo(0.8, 12);
  });

  it('preserves the squeezed covariance determinant while swapping widths', () => {
    const { dx, dp, covariance } = squeeze(0.8, 0.6);
    expect((dx * dp) ** 2 - covariance ** 2).toBeCloseTo(0.25, 12);
    expect(squeeze(0.8, pi / 2).dp).toBeCloseTo(squeeze(0.8, 0).dx, 12);
  });

  it('mirrors and reconstructs the packet with conserved probability', () => {
    const p = defaults('revival');
    const revivalQuarter = revival(p);
    const initial = revival({ ...p, fraction: 0 });
    const half = revival({ ...p, fraction: 0.5 });
    const full = revival({ ...p, fraction: 1 });
    expect(integral(x => revivalQuarter.density(x), 0, p.length, 400)).toBeCloseTo(1, 12);
    expect(half.density(2)).toBeCloseTo(initial.density(p.length - 2), 12);
    expect(full.fidelity).toBeCloseTo(1, 12);
  });

  it('reproduces the beat displacement from the spatial density', () => {
    const s = beat(defaults('beating'));
    expect(integral(s.density, -10, 10)).toBeCloseTo(1, 11);
    expect(integral(x => x * s.density(x), -10, 10)).toBeCloseTo(s.mean, 11);
  });

  it('transfers completely only in a symmetric two-site model', () => {
    const s = wells({ coupling: 0.4, bias: 0 });
    expect(s.right(s.period / 2)).toBeCloseTo(1, 12);
    expect(wells({ coupling: 0.4, bias: 0.8 }).limit).toBeCloseTo(0.5, 12);
  });

  it('integrates group velocity to the Bloch excursion and returns', () => {
    const s = bloch(defaults('lattice'));
    expect(integral(s.velocity, 0, s.period / 2)).toBeCloseTo(s.displacement(s.period / 2), 6);
    expect(s.displacement(s.period)).toBeCloseTo(0, 12);
  });

  it('handles resonance continuously and matches static forcing', () => {
    const r = driven(1, 0.4, 2 * pi);
    expect(r.quanta).toBeCloseTo((0.4 * pi) ** 2 / 2, 12);
    expect(driven(1 + 1e-12, 0.4, 2 * pi).quanta).toBeCloseTo(r.quanta, 10);
    expect(driven(0, 0.4, pi).x).toBeCloseTo(0.8, 12);
  });

  it('normalises the angular distribution including the polar measure', () => {
    const s = scattering(defaults('scattering'));
    expect(integral(s.density, 0, pi)).toBeCloseTo(1, 6);
    expect(integral(s.density, 0, pi / 5)).toBeCloseTo(s.cone(pi / 5), 7);
    expect(s.density(0)).toBe(0);
  });
});

describe('experiment recipes', () => {
  it('accepts all ten parametrisations and evaluates their endpoints', () => {
    expect(Object.keys(catalogue)).toHaveLength(10);
    for (const [id, study] of Object.entries(catalogue)) {
      for (const end of ['min', 'max', 'value']) {
        const values = Object.fromEntries(Object.entries(study.fields).map(([key, field]) => [key, field[end]]));
        expect(readRecipe(recipeHash(id, values))).toEqual({ id, values });
        const { domain, curves } = study.evaluate(values);
        for (const fn of Object.values(curves)) {
          for (const x of domain) expect(Number.isFinite(fn(x))).toBe(true);
        }
      }
    }
  });

  it('rejects unknown models, invalid escapes, off-grid and oversized parameters', () => {
    expect(readRecipe('#experiment=%9').error).toBeTruthy();
    expect(readRecipe(recipeHash('__proto__', {})).error).toBeTruthy();
    for (const width of [0.5, 1.3, 5000, '1']) {
      expect(readRecipe(recipeHash('tunnel', { ...defaults('tunnel'), width })).error).toBeTruthy();
    }
  });

  it.each(['tunnel', 'resonance', 'scattering', 'drive', 'squeezing', 'beating'])('loads a normalised, valid field for %s', id => {
    const config = prepare(id, defaults(id));
    expect(validateModel(config.model, config.L)).toEqual(config.model);
    expect(calculateNorm(config.real, config.imaginary, (config.L / config.N) ** 3)).toBeCloseTo(1, 10);
    expect(modelAtTime(config).every(Number.isFinite)).toBe(true);
  });
});


describe('3d incidence and monochromatic references', () => {
  it.each([
    ['tunnel', {}], ['resonance', {}],
    ['tunnel', { height: 1, energy: 6, width: 4 }],
    ['resonance', { height: 5, energy: 0.01, gap: 4, width: 1.5 }],
  ])('measures forward weights from the launched %s wave at %o', (id, patch) => {
    const p = { ...defaults(id), ...patch };
    const { N, L, real, imaginary, widths, k0x, x0, model } = prepare(id, p);
    const result = beamSpectrum(p);
    expect(widths[0]).toBe(result.sigma);
    expect(k0x * k0x / 2).toBeCloseTo(p.energy, 12);
    expect(validateModel(model, L)).toEqual(model);
    const edge = id === 'tunnel' ? p.width / 2 : p.width + p.gap / 2;
    expect(Math.min(x0 + L / 2, -edge - x0) / widths[0]).toBeGreaterThanOrEqual(3.75 - 1e-12);
    fft3d(real, imaginary, N, false, new Float64Array(N), new Float64Array(N));
    let above = 0, below = 0;
    const scale = (L / N) ** 3 / (N ** 3);
    for (let i = 0; i < N ** 3; i++) {
      const n = i % N;
      if (n < 1 || n >= N / 2) continue;
      const weight = (real[i] ** 2 + imaginary[i] ** 2) * scale;
      if (2 * (pi * n / L) ** 2 >= p.height) above += weight;
      else below += weight;
    }
    expect(result.above).toBeCloseTo(above, 11);
    expect(result.below).toBeCloseTo(below, 11);
    expect(result.forward).toBeCloseTo(above + below, 11);
    if (!patch.energy) {
      expect(result.below).toBeGreaterThan(0.98);
      expect(result.above).toBeLessThan(id === 'tunnel' ? 0.001 : 0.005);
    } else if (patch.energy === 0.01) expect(result.forward).toBeLessThan(0.5);
    else expect(result.above).toBeGreaterThan(0.98);
  });

  it('round trips the displayed resonance shortcuts with a matching marker and 3d carrier', () => {
    const p = defaults('resonance');
    for (const peak of resonances(p).slice(0, 3)) {
      const energy = Number(peak.toFixed(8));
      const { values } = readRecipe(recipeHash('resonance', { ...p, energy }));
      const result = catalogue.resonance.evaluate(values);
      expect(result.marker).toBe(energy);
      expect(result.curves['two slabs'](energy)).toBeCloseTo(1, 8);
      expect(prepare('resonance', values).k0x).toBeCloseTo(Math.sqrt(2 * energy), 12);
    }
  });
});
