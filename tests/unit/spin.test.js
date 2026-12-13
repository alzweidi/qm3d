import { describe, expect, it } from 'vitest';
import { precess, splitBeam, fluxLoop, spinPair } from '../../src/lab/spin/models.js';

import { analyse, pulse, project, pairInput, spinInput } from '../../src/lab/spin/pulse.js';
import { calculateNorm, createCoordinateArray } from '../../src/physics/quantum.js';
import { injectGaussian } from '../../src/physics/evolution.js';

const pi = Math.PI;
const spin = { theta: pi / 2, phi: 0, tilt: 0, omega: 1, t: pi / 2 };
const beam = { theta: pi / 3, force: 2, duration: 2, mass: 2, sigma: 1, t: 4 };
const ring = { flux: 0.5, radius: 2, mode: 1, offset: 0 };
const pair = { theta: pi / 4, phi: 0, visibility: 1, rate: 0, t: 0, alpha: pi / 2, beta: pi / 2 };

describe('spin dynamics', () => {
  it('precesses +x into +y and changes the spinor sign after a full turn', () => {
    expect(precess(spin).vector).toEqualCloseTo([0, 1, 0]);
    const { up, down, positive } = precess({ ...spin, t: 2 * pi });
    expect(up).toEqualCloseTo([-Math.SQRT1_2, 0]);
    expect(down).toEqualCloseTo(up);
    expect(positive).toEqualCloseTo([1, 0.5, 0.5]);
    expect(precess({ ...spin, theta: 0, tilt: pi / 2 }).vector).toEqualCloseTo([0, -1, 0]);
  });

  it('conserves spin length and field projection for tilted fields', () => {
    for (const tilt of [-1.2, 0.3, 2]) {
      const { vector } = precess({ ...spin, phi: 0.4, tilt, omega: -2.3 });
      expect(Math.hypot(...vector)).toBeCloseTo(1, 12);
      expect(vector[0] * Math.sin(tilt) + vector[2] * Math.cos(tilt)).toBeCloseTo(Math.cos(0.4) * Math.sin(tilt), 12);
    }
  });

  it('accelerates only inside the magnet and spreads even in zero field', () => {
    expect(splitBeam({ ...beam, t: 1 }).centre).toBe(0.5);
    expect(splitBeam({ ...beam, t: 2 }).centre).toBe(2);
    expect(splitBeam(beam).centre).toBe(6);
    expect(splitBeam({ ...beam, force: 0 }).width).toBeCloseTo(Math.SQRT2, 12);
    expect(splitBeam({ ...beam, duration: 0 }).centre).toBe(0);
  });

  it('integrates to the incident Born weights, including overlapping packets', () => {
    for (const t of [0, 1, 4]) {
      const { density } = splitBeam({ ...beam, t });
      const totals = [0, 0];
      for (let i = -2000; i < 2000; i++) {
        const [up, down] = density(i / 100);
        totals[0] += up / 100;
        totals[1] += down / 100;
      }
      expect(totals).toEqualCloseTo([0.75, 0.25], 10);
    }
  });
});

describe('magnetic flux', () => {
  it('swaps interferometer outputs at half a flux quantum and allows compensation', () => {
    expect(fluxLoop(ring).bright).toBeCloseTo(0, 12);
    expect(fluxLoop({ ...ring, offset: pi }).bright).toBeCloseTo(1, 12);
    expect(fluxLoop(ring).potential * 2 * pi * ring.radius).toBeCloseTo(pi, 12);
  });

  it('preserves the spectrum under integer flux and mode relabelling', () => {
    const a = fluxLoop(ring);
    const b = fluxLoop({ ...ring, flux: -0.5, mode: 0 });
    expect(a.energy).toBeCloseTo(1 / 32, 12);
    expect(b.energy).toBe(a.energy);
    expect(b.bright).toBeCloseTo(a.bright, 12);
  });
});

describe('mixed spin pairs', () => {
  it('distinguishes a Bell state, separable pure state and white noise', () => {
    const bell = spinPair(pair);
    expect(bell.outcomes).toEqualCloseTo([0.5, 0, 0, 0.5]);
    expect(bell.concurrence).toBeCloseTo(1, 12);
    expect(bell.purity).toBeCloseTo(1, 12);
    expect(spinPair({ ...pair, theta: 0 }).concurrence).toBe(0);
    const white = spinPair({ ...pair, visibility: 0 });
    expect(white.purity).toBe(0.25);
    expect(white.outcomes).toEqualCloseTo([0.25, 0.25, 0.25, 0.25]);
    expect(spinPair({ ...pair, visibility: 1 / 3 }).concurrence).toBeCloseTo(0, 12);
  });

  it('dephases each spin independently without altering z populations', () => {
    const p = { ...pair, rate: 0.25, t: 2 };
    expect(spinPair(p).concurrence).toBeCloseTo(Math.exp(-1), 12);
    expect(spinPair({ ...p, alpha: 0, beta: 0 }).outcomes).toEqualCloseTo([0.5, 0, 0, 0.5]);
    expect(spinPair({ ...pair, phi: pi }).outcomes).toEqualCloseTo([0, 0.5, 0.5, 0]);
  });

  it('produces positive trace-one Hermitian matrices and normalised measurements', () => {
    for (const theta of [0, 0.25, 1.22, pi / 2]) {
      const { matrix: m, outcomes } = spinPair({ ...pair, theta, visibility: 0.8, rate: 0.4, t: 3, phi: 1.1, alpha: -1 });
      expect(m.reduce((a, row, i) => a + row[i][0], 0)).toBeCloseTo(1, 12);
      expect(m[0][3]).toEqualCloseTo([m[3][0][0], -m[3][0][1]]);
      expect(m[0][0][0] * m[3][3][0]).toBeGreaterThanOrEqual(Math.hypot(...m[0][3]) ** 2);
      expect(outcomes.reduce((a, b) => a + b)).toBeCloseTo(1, 12);
      expect(outcomes.every(p => p >= 0)).toBe(true);
    }
  });
});

function uniform(N = 16, L = 8) {
  return {
    N, L, mass: 2, dt: 1/64, time: 0.25, model: { id: 'free' }, order: 2,
    real: new Float64Array(N**3).fill(L**(-1.5)), imaginary: new Float64Array(N**3),
  };
}

describe('impulsive magnetic gradient on the paused orbital', () => {
  const horizontal = spinInput({ ...spin, t: 0 });
  it('gives exact opposite momentum eigenstates, maximal entanglement and a coherent x postselection', () => {
    const s = uniform();
    const { N, L, dt, mass } = s;
    const before = s.real.slice();
    const r = pulse(s, { shift: 2, steps: 12 });
    const q = 4*pi/L, angle = q*q/(2*mass) * dt * 12;
    const a = analyse(r, horizontal, pi/2);
    expect(a.entropy).toBeCloseTo(1, 12);
    expect(a.purity).toBeCloseTo(0.5, 12);
    expect(a.overlap).toBeCloseTo(0, 12);
    expect(a.plus).toBeCloseTo(0.5, 12);
    expect(a.survival).toBeCloseTo(1, 12);
    const projected = project(r, horizontal, pi/2, 1);
    expect(projected.time).toBe(0.25 + dt*12);
    expect(calculateNorm(projected.real, projected.imaginary, (L/N)**3)).toBeCloseTo(1, 12);
    expect(s.real).toEqual(before);
    createCoordinateArray(N,L).forEach((z,i) => {
      const j = i*N*N;
      expect(r.up.real[j]).toBeCloseTo(Math.cos(q*z-angle) / L**1.5, 12);
      expect(r.down.imaginary[j]).toBeCloseTo(Math.sin(-q*z-angle) / L**1.5, 12);
      expect(a.profile[i]).toEqualCloseTo([Math.cos(q*z)**2/L, Math.sin(q*z)**2/L, 1/L], 12);
      const envelope = Math.SQRT2 * Math.cos(q*z) / L**1.5;
      expect(projected.real[j]).toBeCloseTo(envelope*Math.cos(angle), 12);
      expect(projected.imaginary[j]).toBeCloseTo(-envelope*Math.sin(angle), 12);
    });
  });

  it('matches analytic Gaussian separation and overlap during free drift', () => {
    const s = uniform(32, 12);
    s.real.fill(0);
    const coord = createCoordinateArray(s.N, s.L);
    injectGaussian(s.real, s.imaginary, coord, s.L, {
      centre: [0,0,0], k: [0,0,0], widths: [0.8,0.8,0.8], amplitude: 1, phase: 0,
    });
    const r = pulse(s, { shift: -3, steps: 16 });
    const data = analyse(r, horizontal, 0);
    const q = -6*pi/s.L;
    expect(data.overlap).toBeCloseTo(Math.exp(-2*0.8**2*q*q), 10);
    for (const k of [0,1]) {
      const mean = data.profile.reduce((sum, row, i) => sum + row[k]*r.dx*coord[i], 0) / 0.5;
      expect(mean).toBeCloseTo((k ? -1 : 1)*q*s.dt*16/s.mass, 9);
    }
  });

  it('keeps phase information for complex spinors, including when down is larger', () => {
    const s = uniform();
    const r = pulse(s, { shift: 1, steps: 0 });
    const z = createCoordinateArray(s.N,s.L);
    for (const theta of [0.75, 2.2]) {
      const initial = spinInput({ ...spin, t: 0, theta, phi: pi/2 });
      const data = analyse(r, initial, pi/2);
      const p = project(r, initial, pi/2, -1);
      z.forEach((value,i) => {
        const j = i*s.N**2;
        const modulation = Math.sin(theta)*Math.sin(4*pi*value/s.L);
        expect(data.profile[i][0]).toBeCloseTo((1+modulation)/(2*s.L), 13);
        expect(s.L**3*(p.real[j]**2+p.imaginary[j]**2)).toBeCloseTo(1-modulation, 11);
      });
    }
  });

  it('reproduces all joint probabilities after selecting A and measuring B at zero impulse', () => {
    const r = pulse(uniform(), { shift: 0, steps: 3 });
    const setups = [pair, { ...pair, theta: 0.31, phi: 0.65, t: 1, rate: 0.1, visibility: 0.65, alpha: -0.7, beta: 0.22 }];
    for (const settings of setups) {
      const { outcomes } = spinPair(settings);
      for (const sign of [1,-1]) {
        const input = pairInput(settings, sign);
        const data = analyse(r, input, settings.beta);
        expect(data.plus * input.selected).toBeCloseTo(outcomes[sign === 1 ? 0 : 2], 12);
        expect(data.minus * input.selected).toBeCloseTo(outcomes[sign === 1 ? 1 : 3], 12);
        expect(data.canProject).toBe(true);
      }
    }
  });

  it('refuses impossible outcomes and mixed orbital handoffs', () => {
    const r = pulse(uniform(), { shift: 1, steps: 1 });
    const mixed = pairInput({ ...pair, rate: 0.2, t: 1 }, 1);
    expect(analyse(r, mixed, pi/2).canProject).toBe(false);
    expect(() => project(r, mixed, pi/2, 1)).toThrow(/mixed/);
    expect(project(r, mixed, 0, -1).wave).toBe('spin −');
    expect(pairInput({ ...pair, theta: 0, alpha: 0 }, -1)).toBeNull();
    const up = spinInput({ ...spin, theta: 0 });
    expect(() => project(r, up, 0, -1)).toThrow(/negligible/);
    expect(() => pulse(uniform(), { shift: 0.1, steps: 0 })).toThrow(/invalid/);
    expect(() => pulse({ ...uniform(), real: new Float64Array(16**3) }, { shift: 2, steps: 1 })).toThrow(/probability/);
  });

  it('propagates both branches on the correct absolute clock and conditions on loss', () => {
    const s = uniform();
    expect(() => pulse({ ...s, time: 1e8 }, { shift: 1, steps: 1 })).toThrow(/notebook range/);
    s.model = { id: 'custom', source: 't', dynamic: true };
    s.real.fill(0.6*s.real[0]);
    const r = pulse(s, { shift: 0, steps: 4 });
    const angle = (r.time**2 - s.time**2) / 2;
    expect(r.initial).toBeCloseTo(0.36, 12);
    expect(r.up.imaginary[0]).toBeCloseTo(-s.real[0]*Math.sin(angle), 12);
    expect(r.down.real[0]).toBeCloseTo(s.real[0]*Math.cos(angle), 12);
    const loss = pulse({ ...s, absorbing: true, absorbFrac: 0.25, absorbStrength: 4 }, { shift: 1, steps: 4 });
    const m = analyse(loss, horizontal, 0.9);
    expect(m.survival).toBeLessThan(0.99);
    expect(m.survival).toBeGreaterThan(0.7);
    expect(m.plus + m.minus).toBeCloseTo(1, 12);
    expect(m.profile.reduce((a,row) => a+row[2]*loss.dx,0)).toBeCloseTo(1, 12);
  });

  it('flags the incident spectrum shifted onto the unresolved Nyquist bin', () => {
    const s = uniform();
    createCoordinateArray(s.N,s.L).forEach((z,i) => {
      const j = i*s.N**2;
      s.real.fill(Math.cos(12*pi*z/s.L) / s.L**1.5,j,j+s.N**2);
      s.imaginary.fill(Math.sin(12*pi*z/s.L) / s.L**1.5,j,j+s.N**2);
    });
    const data = pulse(s, { shift: 2, steps: 0 });
    expect(data.limit.up).toBeCloseTo(1, 12);
    expect(data.limit.down).toBeCloseTo(0, 12);
  });
});
