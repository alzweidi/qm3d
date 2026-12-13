import { describe, expect, it } from 'vitest';
import { fft1d } from '../../src/physics/fft.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { createCurrentLines } from '../../src/rendering/current.js';
import { createSpectralCurrent } from '../../src/rendering/spectralCurrent.js';

const n = 16, L = 4;
function wave(fn) {
  const real = new Float32Array(n ** 3), imag = new Float32Array(n ** 3);
  const axis = createCoordinateArray(n, L);
  let i = 0;
  for (const z of axis) for (const y of axis) for (const x of axis) {
    [real[i], imag[i]] = fn(x, y, z);
    i++;
  }
  return [real, imag];
}

describe('spectral current', () => {
  it.each([32, 64])('matches the solver FFT on a strided complex signal at n=%i', size => {
    const current = createSpectralCurrent(size, L);
    const real = Float64Array.from({ length: 3*size }, (_, j) => Math.sin(0.433*j*j));
    const imag = Float64Array.from(real, (_, j) => Math.cos(0.27*j*j - 0.17*j));
    const out = new Float64Array(real.length);
    const re = real.filter((_, j) => j % 3 === 1);
    const im = imag.filter((_, j) => j % 3 === 1);
    fft1d(re, im);
    for (let j = 0; j < size; j++) {
      const k = j === size/2 ? 0 : 2*Math.PI*(j < size/2 ? j : j-size) / L;
      re[j] *= k;
      im[j] *= k;
    }
    fft1d(re, im, true);
    current(real, imag, 1, 3, out);
    for (let j = 0; j < size; j++) {
      const i = 1 + 3*j;
      expect(out[i]).toBeCloseTo(real[i]*re[j] + imag[i]*im[j], 10);
      expect(out[i-1]).toBe(0);
      expect(out[i+1]).toBe(0);
    }
  });

  it('assigns no current to the Nyquist standing wave and preserves the input field', () => {
    const current = createSpectralCurrent(n, L);
    const real = Float32Array.from({ length: n }, (_, j) => j % 2 ? -2 : 2);
    const imag = new Float32Array(n);
    const copy = real.slice();
    const out = new Float64Array(n);
    current(real, imag, 0, 1, out);
    expect(real).toEqual(copy);
    expect(imag).toEqual(new Float32Array(n));
    for (const j of out) expect(j).toBeCloseTo(0, 10);
  });
});

describe('probability current streamlines', () => {
  it('has no flow for a real odd-parity state, even with a global phase', () => {
    const lines = createCurrentLines(n, L);
    const [re, im] = wave((x, y, z) => {
      const mode = y*Math.exp(-0.5 * (x*x + y*y + z*z));
      return [mode, -0.5*mode];
    });
    expect(lines.update(re, im)).toBe(0);
  });
  it('follows k on an oblique near-Nyquist plane wave, even near the box faces', () => {
    const lines = createCurrentLines(n, L, 80, 24);
    const [real, imag] = wave((x, y, z) => {
      const phase = 2 * Math.PI * (7*x - 2*y + 3*z) / L;
      return [Math.cos(phase), Math.sin(phase)];
    });
    const count = lines.update(real, imag);
    const { positions, tapers } = lines;
    expect(count).toBeGreaterThan(1000);
    expect(count % 2).toBe(0);
    expect(positions.subarray(0, count*3).every(p => Math.abs(p) <= L/2)).toBe(true);
    const direction = [7, -2, 3];
    const magnitude = Math.hypot(...direction);
    let error = 0;
    for (let i = 0; i < 3*count; i += 6) {
      for (let d = 0; d < 3; d++) {
        const delta = positions[i+d+3] - positions[i+d];
        error = Math.max(error, Math.abs(delta - 0.016 * L * direction[d] / magnitude));
      }
    }
    expect(error).toBeLessThan(1e-6);
    expect(tapers.subarray(0, count).every(v => v >= 0 && v <= 1)).toBe(true);
    expect(tapers[0]).toBe(0);
    expect(tapers[count - 1]).toBe(0);
  });

  it('winds around a vortex in the correct sense and reverses under conjugation', () => {
    const { positions, update } = createCurrentLines(n, L, 100, 24);
    const k = 2 * Math.PI / L;
    for (const sign of [-1, 1]) {
      const count = update(...wave((x, y) => [Math.sin(k*x), sign*Math.sin(k*y)]));
      let checked = 0, reversed = 0;
      for (let i = 0; i < 3*count; i += 6) {
        const x = positions[i], y = positions[i+1];
        // Restrict the test to the central vortex in this periodic lattice.
        if (Math.hypot(x, y) >= L/4) continue;
        const cross = x * positions[i+4] - y * positions[i+3];
        if (sign * cross <= 0 || positions[i+5] !== positions[i+2]) reversed++;
        checked++;
      }
      expect(checked).toBeGreaterThan(100);
      expect(reversed).toBe(0);
    }
  });

  it('weights seeds by density, tapers towards both ends and reproduces the same frame', () => {
    const lines = createCurrentLines(n, L, 64, 12);
    const packet = wave((x, y) => {
      const a = Math.exp(-8 * (x - 1)**2);
      return [a * Math.cos(Math.PI * y), a * Math.sin(Math.PI * y)];
    });
    const count = lines.update(...packet);
    const positions = lines.positions.slice(0, count*3);
    const tapers = lines.tapers.slice(0, count);
    expect(count).toBeGreaterThan(100);
    const xs = positions.filter((_, i) => i % 3 === 0);
    expect(xs.reduce((a, b) => a + b, 0) / xs.length).toBeCloseTo(1, 1);
    // The first seed is away from the y faces, so its full 12 segments fit.
    const taper = tapers.slice(0, 12*2);
    expect(taper[0]).toBe(0);
    expect(taper.at(-1)).toBe(0);
    expect(taper[18]).toBeGreaterThan(taper[6]);
    lines.update(...wave((x, y) => [x, y]));
    expect(lines.update(...packet)).toBe(count);
    expect(lines.positions.subarray(0, count*3).every((v, i) => v === positions[i])).toBe(true);
    expect(lines.tapers.subarray(0, count).every((v, i) => v === tapers[i])).toBe(true);
  });

  it('returns no paths in vacuum or in a standing wave with zero current', () => {
    const lines = createCurrentLines(n, L, 20, 12);
    expect(lines.update(...wave(() => [0, 0]))).toBe(0);
    expect(lines.update(...wave(x => [Math.sin(Math.PI * x), 0]))).toBe(0);
  });
});

it('terminates confined streamlines on the incident side and never samples across excluded cells', () => {
  const lines = createCurrentLines(n,L,150,40);
  const [a,b] = wave(x=>x < -0.5 ? [Math.cos(x),Math.sin(x)] : [0,0]);
  const blocked=a.map((_,i)=>Number(i%n>=6 && i%n<10));
  const count=lines.update(a,b,true,(_a,_b,jx,jy,jz)=>{
    jx.fill(1);
    jy.fill(0);
    jz.fill(0);
    return blocked;
  });
  expect(count).toBeGreaterThan(0);
  for(let i=0;i<count;i++) expect(lines.positions[i*3]).toBeLessThanOrEqual(-0.5);
});
