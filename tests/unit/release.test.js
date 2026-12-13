import { describe, expect, it } from 'vitest';
import { release, releaseInfo, latticeAmplitudes } from '../../src/lab/experiments/release.js';
import { calculateNorm } from '../../src/physics/quantum.js';
import { createObservables } from '../../src/physics/observables.js';

const wells = { time: 2, bias: 0, coupling: 0.4 };
const lattice = { time: 2, force: 0.5, hopping: 0.4, period: 2 };
const dv = (16 / 64) ** 3;

function overlap(a, b) {
  let re = 0, im = 0;
  for (let i = 0; i < a.real.length; i++) {
    re += a.real[i] * b.real[i] + a.imaginary[i] * b.imaginary[i];
    im += a.real[i] * b.imaginary[i] - a.imaginary[i] * b.real[i];
  }
  return [re * dv, im * dv];
}

describe('coherent two-site release', () => {
  it('maps both sites to orthogonal localised orbitals with the correct relative phase under a bias', () => {
    const left = release('wells', { ...wells, time: 0 });
    const right = release('wells', { ...wells, time: Math.PI / (2*wells.coupling) });
    expect(overlap(left, left)).toEqualCloseTo([1,0], 11);
    expect(overlap(right, right)).toEqualCloseTo([1,0], 11);
    expect(overlap(left, right)).toEqualCloseTo([0,0], 11);
    const settings = { ...wells, bias: -1.3, time: 4.25 };
    const output = release('wells', settings);
    const E = Math.hypot(settings.bias/2, settings.coupling);
    const a = E * settings.time;
    // The reference right orbital itself carries the +i transfer phase.
    expect(overlap(left, output)).toEqualCloseTo([Math.cos(a), -settings.bias*Math.sin(a)/(2*E)], 11);
    expect(overlap(right, output)).toEqualCloseTo([settings.coupling*Math.sin(a)/E,0], 11);
    const info = releaseInfo('wells',settings);
    expect(info.represented).toBeCloseTo(info.expected,4);
    expect(info.lost).toBe(0);
  });
});

describe('tilted-chain evolution', () => {
  it('matches the complex Schrödinger equation site by site with the physical force sign', () => {
    const h = 1e-5;
    for (const t of [0, 2, 9.5, 19]) {
      const p = { hopping: 1, force: 0.25, period: 1.3, time: t };
      const { re, im } = latticeAmplitudes(p);
      const next = latticeAmplitudes({ ...p, time: t+h }), prev = latticeAmplitudes({ ...p, time: t-h });
      let residual = 0;
      for (let i = 1; i < re.length-1; i++) {
        const energy = (i-re.length/2)*p.force*p.period;
        const applyH = a => -p.hopping*(a[i-1]+a[i+1]) - energy*a[i];
        const dr = (next.re[i]-prev.re[i])/(2*h), di = (next.im[i]-prev.im[i])/(2*h);
        residual += (applyH(re)+di)**2 + (applyH(im)-dr)**2;
      }
      expect(Math.sqrt(residual)).toBeLessThan(2e-8);
      expect(calculateNorm(re,im,1)).toBeCloseTo(1,12);
    }
  });

  it('returns to the initial amplitudes at a Bloch period', () => {
    const { re, im } = latticeAmplitudes({ ...lattice, time: 2*Math.PI/(lattice.force*lattice.period) });
    const initial = latticeAmplitudes({ ...lattice, time: 0 });
    for (let i = 0; i < re.length; i++) {
      expect(re[i]).toBeCloseTo(initial.re[i], 12);
      expect(im[i]).toBeCloseTo(0, 12);
    }
  });

  it('recovers the finite-bandwidth centre and records all discarded site probability', () => {
    const initial = latticeAmplitudes({ ...lattice, time: 0 });
    const coherence = initial.re.reduce((sum, a, i, v) => i ? sum + a * v[i-1] : sum, 0);
    for (const period of [1, 1.05, 1.4, 2, 2.2, 3]) {
      const p = { period, force: 0.25, hopping: 1, time: Math.PI / (0.25 * period) };
      const info = releaseInfo('lattice', p);
      expect(info.actual).toBeCloseTo(info.expected * coherence,10);
      expect(Math.abs(info.actual - info.offset)).toBeLessThan(8);
      const { re, im } = latticeAmplitudes(p);
      let retained = 0;
      for (let i = 0; i < re.length; i++) {
        const x = (i-re.length/2) * period;
        if (Math.abs(x-info.offset) < info.sites*period/2) retained += re[i]**2 + im[i]**2;
      }
      expect(retained + info.lost).toBeCloseTo(1,12);
      for (let start = 0; start <= re.length - info.sites; start++) {
        let alternative = 0;
        for (let i = start; i < start + info.sites; i++) alternative += re[i]**2 + im[i]**2;
        expect(alternative).toBeLessThanOrEqual(retained + 1e-13);
      }
      if (info.lost > 0.01) expect(info.warnings.join(' ')).toContain('outside');
    }
  });

  it('matches the simulator observables on the normalised, re-centred 3d state at release', () => {
    const measure = createObservables(64,16);
    for (const p of [lattice, { ...lattice, period: 1, time: 6.5 }, { ...lattice, period: 3 }]) {
      const s = release('lattice', p);
      const info = releaseInfo('lattice', p);
      expect(s.model.id).toBe('free');
      expect(s.time).toBe(0);
      expect(s.absorbing).toBe(false);
      expect(calculateNorm(s.real,s.imaginary,dv)).toBeCloseTo(1,11);
      const obs = measure(s.real,s.imaginary);
      expect(obs.position[0] + info.offset).toBeCloseTo(info.represented,11);
      expect(obs.highK).toBeCloseTo(info.highK,11);
    }
  });
});
