import { describe, expect, it } from 'vitest';
import { createCoreLines } from '../../src/rendering/cores.js';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { seedWave } from '../../src/initialStates.js';

function field(n, L) {
  const coord = createCoordinateArray(n, L);
  const real = new Float32Array(n**3), imag = new Float32Array(n**3);
  return { real, imag, coord, lines: createCoreLines(n, L) };
}

describe('phase singularities', () => {
  it('locates a straight off-grid vortex and reverses its orientation under conjugation', () => {
    const n = 16, L = 8;
    const { real, imag, coord, lines } = field(n, L);
    const { positions } = lines;
    for (let i = 0; i < real.length; i++) {
      real[i] = coord[i % n] - 0.12;
      imag[i] = coord[Math.floor(i / n) % n] + 0.08;
    }
    for (const orientation of [1, -1]) {
      const count = lines.update(real, imag);
      expect(count).toBe(2 * (n - 1));
      expect(lines.positions).toBe(positions);
      for (let j = 0; j < 3*count; j += 6) {
        expect(positions[j]).toBeCloseTo(0.12, 6);
        expect(positions[j+1]).toBeCloseTo(-0.08, 6);
        expect(positions[j+5] - positions[j+2]).toBeCloseTo(orientation * L / n, 6);
      }
      for (let i = 0; i < imag.length; i++) imag[i] *= -1;
    }
    real.fill(0);
    imag.fill(0);
    expect(lines.update(real, imag)).toBe(0);
  });

  it('suppresses weak tails and standing waves at an arbitrary global phase', () => {
    const n = 32;
    const { real, imag, coord, lines } = field(n, 10);
    for (let i = 0; i < real.length; i++) {
      real[i] = Math.cos(2 * coord[i % n] + coord[Math.floor(i / n) % n]);
      imag[i] = 0.7 * real[i];
    }
    expect(lines.update(real, imag)).toBe(0);
    for (let i = 0; i < real.length; i++) {
      real[i] = coord[i % n] * 1e-5;
      imag[i] = coord[Math.floor(i / n) % n] * 1e-5;
    }
    real[0] = -1;
    expect(lines.update(real, imag)).toBe(0);
  });

  it.each([32, 64])('traces one closed (2,3) trefoil on a %i³ grid', n => {
    const L = 10;
    const { real, imag, coord, lines } = field(n, L);
    seedWave('trefoil', real, imag, coord, L);
    const count = lines.update(real, imag);
    const p = lines.positions;
    const next = new Map();
    let toroidal = 0, poloidal = 0;
    const radius = 2 * 0.235 * L / Math.sqrt(3);
    // Integrate the two angles around and through the torus independently.
    for (let j = 0; j < 3*count; j += 6) {
      const [x, y, z, u, v, w] = p.subarray(j, j + 6);
      const a = Math.hypot(x, y) - radius, b = Math.hypot(u, v) - radius;
      toroidal += Math.atan2(x*v - y*u, x*u + y*v);
      poloidal += Math.atan2(a*w - z*b, a*b + z*w);
      next.set([x, y, z].join(), [u, v, w].join());
    }
    expect(Math.abs(toroidal) / (2*Math.PI)).toBeCloseTo(2, 5);
    expect(Math.abs(poloidal) / (2*Math.PI)).toBeCloseTo(3, 5);
    const first = next.keys().next().value;
    let current = first;
    for (let i = 0; i < count / 2; i++) {
      const end = next.get(current);
      expect(next.delete(current)).toBe(true);
      current = end;
    }
    expect(current).toBe(first);
  });

  it.each([32, 64])('finds two closed linked circles at n = %i', n => {
    const L = 10;
    const { real, imag, coord, lines } = field(n, L);
    seedWave('linked', real, imag, coord, L);
    const count = lines.update(real, imag);
    const next = new Map();
    // Only one of the second ring's two crossings of the xy plane can
    // lie inside the disk bounded by the first circle.
    let crossings = 0;
    for (let j = 0; j < 3*count; j += 6) {
      const [x, y, z, u, v, w] = lines.positions.subarray(j, j + 6);
      next.set([x,y,z].join(), [u,v,w].join());
      const d1 = Math.hypot(Math.hypot(x + 1.17, y) - 2.34, z);
      const d2 = Math.hypot(Math.hypot(x - 1.17, z) - 2.34, y);
      expect(Math.min(d1, d2)).toBeLessThan(0.05);
      if (d2 < d1 && (z > 0) !== (w > 0) && Math.hypot(x + 1.17, y) < 2.34) crossings++;
    }
    expect(crossings).toBe(1);
    let loops = 0;
    while (next.size) {
      const first = next.keys().next().value;
      let current = first;
      do {
        const target = next.get(current);
        expect(next.delete(current)).toBe(true);
        current = target;
      } while (current !== first);
      loops++;
    }
    expect(loops).toBe(2);
  });

  it.each([32, 64])('does not turn nodal sheets into simple vortices at n = %i', n => {
    const { real, imag, coord, lines } = field(n, 10);
    for (const kind of ['orbital', 'gaussian', 'collision']) {
      seedWave(kind, real, imag, coord, 10);
      expect(lines.update(real, imag)).toBe(0);
      // A change of global phase must leave the zero set unchanged.
      for (let i = 0; i < real.length; i++) {
        const r = real[i], j = imag[i];
        real[i] = 0.6*r - 0.8*j;
        imag[i] = 0.8*r + 0.6*j;
      }
      expect(lines.update(real, imag)).toBe(0);
    }
  });
});
