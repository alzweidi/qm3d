import { describe, expect, it, vi } from 'vitest';
import { ClampToEdgeWrapping, DataUtils, RepeatWrapping } from 'three';
import { createVolume, probabilityAbove, writeField } from '../../src/rendering/volume.js';
import { calculateNorm, createCoordinateArray } from '../../src/physics/quantum.js';
import { buildPotential } from '../../src/physics/potentials.js';

describe('wave field upload', () => {
  it('preserves density between opposite phases and the sign of each complex component', () => {
    const data = new Uint16Array(8);
    const real = Float32Array.of(-0.5, 0.5);
    const imaginary = Float32Array.of(0.25, -0.25);
    const { probability, peak } = writeField(data, real, imaginary, 0.5);
    expect(Array.from(data, DataUtils.fromHalfFloat)).toEqual([
      0.3125, -0.5, 0.25, 0,
      0.3125, 0.5, -0.25, 0,
    ]);
    expect(peak).toBe(0.3125);
    expect(probability).toBe(0.625 * 0.5 ** 3);
  });

  it('measures probability in solver precision even below the display threshold', () => {
    const real = Float32Array.of(1e-6, 0.313131);
    const imaginary = Float32Array.of(-1e-5, 0.4567);
    const data = new Uint16Array(8);
    const { probability } = writeField(data, real, imaginary, 0.1);
    expect(probability).toBe(calculateNorm(real, imaginary, 0.1 ** 3));
    expect(data[0]).toBe(0);
  });

  it('reuses one texture, holds exposure fixed and releases all three GPU resources', () => {
    const volume = createVolume(2, 1);
    const { geometry, material } = volume.mesh;
    const { field, peak, exposure } = material.uniforms;
    const texture = field.value;
    const disposed = [geometry, material, texture].map(resource => vi.spyOn(resource, 'dispose'));
    const zero = new Float32Array(8);
    expect(volume.update(zero.map(() => 1), zero).probability).toBe(1);
    const version = texture.version;
    expect(volume.update(zero.map(() => 0.5), zero).probability).toBe(0.25);
    expect(peak.value).toBe(0.25);
    expect(exposure.value).toBe(1);
    expect(field.value).toBe(texture);
    expect(texture.version).toBe(version + 1);
    volume.dispose();
    for (const dispose of disposed) expect(dispose).toHaveBeenCalledOnce();
  });
});

describe('field rendering', () => {
  it('measures probability mass above the threshold independently of exposure and surviving norm', () => {
    const real = Float32Array.of(0, 1, 1, 2);
    const imag = Float32Array.of(1, 1, 0, 0);
    expect(probabilityAbove(real, imag, 2)).toBe(0.75);
    const volume = createVolume(2, 2);
    const display = { mode: 'surface', fraction: 0.5, densityScale: 0.4 };
    const re = Float32Array.of(...real, ...real), im = Float32Array.of(...imag, ...imag);
    volume.setDisplay(display);
    expect(volume.update(re, im).enclosed).toBe(0.75);
    volume.setDisplay({ ...display, densityScale: 2, fraction: 0.6 });
    expect(volume.update(re, im, false).enclosed).toBe(0.5);
    expect(volume.update(re.map(x => x * 0.1), im.map(x => x * 0.1)).enclosed).toBe(0.5);
    expect(volume.update(re.fill(0), im.fill(0)).enclosed).toBeNull();
    volume.dispose();
  });

  it('probes a Fourier slice at world coordinates and skips 3d uploads until the volume is needed', () => {
    const n = 8, L = 10;
    const volume = createVolume(n, L);
    const grid = createCoordinateArray(n, L);
    const real = Float32Array.from({ length: n**3 }, (_, i) => Math.sin(2*Math.PI*grid[i%n]/L));
    const imag = new Float32Array(n**3);
    const display = { mode: 'slice', section: 0, axis: 'z', showPhase: true };
    volume.setDisplay(display);
    const { field, plane } = volume.mesh.material.uniforms;
    const release = vi.spyOn(plane.value, 'dispose');
    const point = { x: 0, y: 1, z: 0 };
    volume.update(real, imag);
    expect(volume.sampleSection(point).phase).toBeNull();
    expect(volume.sampleSection({ ...point, x: 1.25 }).density).toBeCloseTo(0.5, 6);
    volume.setDisplay({ ...display, showPhase: false });
    volume.update(real, imag, false);
    expect(plane.value.version).toBe(1);
    volume.setDisplay({ ...display, section: -0.25, axis: 'x' });
    volume.update(real, imag, false);
    expect(plane.value.version).toBe(2);
    expect(field.value.version).toBe(0);
    const reading = volume.sampleSection({ ...point, x: -2.5 });
    expect(reading.density).toBeCloseTo(1, 6);
    expect(Math.abs(reading.phase)).toBeCloseTo(Math.PI, 6);
    volume.setDisplay({ ...display, mode: 'volume' });
    volume.update(real, imag, false);
    expect(field.value.version).toBe(1);
    expect(volume.sampleSection(point)).toBeNull();
    volume.dispose();
    expect(release).toHaveBeenCalledOnce();
  });

  it('accumulates light depth in world units and resets it at the box boundary', () => {
    const n = 8, L = 4;
    const volume = createVolume(n, L);
    const real = new Float32Array(n ** 3).fill(0.5);
    const imag = new Float32Array(n ** 3);
    const { field } = volume.mesh.material.uniforms;
    volume.update(real, imag);
    const step = Math.sqrt(1.5) * L / n;
    for (let i = 0; i < n; i++) {
      // In the far corner the diagonal rays reach the top without lateral clipping.
      const index = (n - 1) + n * (n - 1 - i + n * (n - 1));
      const depth = DataUtils.fromHalfFloat(field.value.image.data[4 * index + 3]);
      expect(depth).toBeCloseTo(0.25 * step * (i + 0.5), 2);
    }
    volume.update(real.fill(0), imag);
    expect(field.value.image.data.every(v => v === 0)).toBe(true);
    volume.dispose();
  });

  it('does not upload unused volume data and reuses the current geometry across camera frames', () => {
    const n = 8;
    const volume = createVolume(n, 2);
    const options = { densityScale: 1, showPhase: true, contours: true, current: true, fraction: 0.2, section: 0 };
    const real = Float32Array.from({ length: n ** 3 }, (_, i) => Math.cos(i * 2 * Math.PI / n));
    const imag = Float32Array.from(real, (_, i) => Math.sin(i * 2 * Math.PI / n));
    const texture = volume.mesh.material.uniforms.field.value;
    volume.setDisplay({ ...options, mode: 'points' });
    expect(volume.update(real, imag).probability).toBeCloseTo(8);
    expect(texture.version).toBe(0);
    volume.setDisplay({ ...options, mode: 'current' });
    const result = volume.update(real, imag, false);
    const lines = volume.mesh.children[0];
    const { index, drawRange } = lines.geometry;
    expect(index.array.subarray(0, drawRange.count).every(i => i < result.currentVertices)).toBe(true);
    expect(drawRange.count).toBeGreaterThan(0);
    const version = index.version;
    expect(texture.version).toBe(1);
    expect(texture.image.data[3]).toBe(0);
    volume.setDisplay({ ...options, mode: 'volume' });
    volume.update(real, imag, false);
    // Enabling illumination populates the fourth channel once.
    expect(texture.image.data[3]).toBeGreaterThan(0);
    expect(texture.version).toBe(2);
    volume.update(real, imag, false);
    expect(index.version).toBe(version);
    expect(texture.version).toBe(2);
    volume.update(real.fill(0), imag.fill(0));
    expect(drawRange.count).toBe(0);
    expect(texture.version).toBe(3);
    const release = vi.spyOn(lines.geometry, 'dispose');
    volume.dispose();
    expect(release).toHaveBeenCalledOnce();
  });
});

describe('sampled slit wall', () => {
  it('preserves constant density across rapid phase rotation and suppresses an undefined phase', () => {
    const n = 32, volume = createVolume(n, 1);
    const angle = i => 2*Math.PI*(n/2-1)*(i % n)/n;
    const re = Float64Array.from({ length: n**3 }, (_, i) => Math.cos(angle(i)));
    const im = re.map((_, i) => Math.sin(angle(i)));
    volume.setDisplay({ mode: 'slice', axis: 'z', hardWall: true });
    volume.update(re, im);
    for (let i = 0; i <= 100; i++) {
      expect(volume.sampleSection({ x: (i-50)/125, y: 0, z: 0 }).density).toBeCloseTo(1, 14);
    }
    volume.update(re.map((_, i) => (-1) ** (i % n)), im.fill(0));
    expect(volume.sampleSection({ x: 0, y: 0, z: 0 })).toEqual({ density: 1, phase: null });
    volume.dispose();
  });

  it('switches from Fourier reconstruction to native Dirichlet samples and back on an unchanged field', () => {
    const n = 32, L = 4;
    const volume = createVolume(n, L);
    const re = new Float64Array(n**3).fill(1), im = new Float64Array(n**3);
    const { field, offset, cell, planePeak } = volume.mesh.material.uniforms;
    const options = { mode: 'slice', axis: 'z', section: 0 };
    const edge = { x: L / 2, y: 0, z: 0 };
    volume.setDisplay(options);
    volume.update(re, im);
    const periodic = field.value;
    expect(periodic.image.width).toBe(2*n);
    expect(volume.sampleSection(edge).density).toBeCloseTo(1, 6);
    volume.setDisplay({ ...options, hardWall: true });
    volume.setWall(null);
    const bounded = field.value;
    expect(bounded.image.width).toBe(n);
    expect([bounded.wrapS, bounded.wrapT, bounded.wrapR]).toEqual(Array(3).fill(ClampToEdgeWrapping));
    expect(offset.value).toBe(0);
    expect(cell.value).toBe(L / n);
    expect(volume.update(re, im, false).probability).toBe(L**3);
    expect(planePeak.value).toBe(1);
    expect(volume.sampleSection(edge)).toEqual({ density: 0, phase: null });
    volume.setDisplay({ ...options, hardWall: true, section: 0.5 });
    volume.update(re, im, false);
    expect(planePeak.value).toBe(0);
    expect(bounded.version).toBe(1);
    volume.setDisplay(options);
    volume.update(re, im, false);
    expect(field.value).toBe(periodic);
    expect(field.value.wrapS).toBe(RepeatWrapping);
    expect(offset.value).toBe(0.25/n);
    expect(volume.sampleSection(edge).density).toBeCloseTo(1, 6);
    const release = vi.spyOn(bounded, 'dispose');
    volume.dispose();
    expect(release).toHaveBeenCalledOnce();
  });

  it.each(['x', 'y', 'z'])('shows precisely the excluded cells in a %s-facing Dirichlet slab', axis => {
    const n = 64, L = 16, q = 'xyz'.indexOf(axis), u = (q+1) % 3;
    const volume = createVolume(n, L);
    const { field, barCount, barLo, barHi } = volume.mesh.material.uniforms;
    const coord = createCoordinateArray(n, L), mask = new Float64Array(n ** 3);
    buildPotential(mask, coord, 'doubleSlit', { axis, height: 1, openings: 'both', width: 1, slitWidth: 1, gap: 2 });
    const re = new Float64Array(n ** 3).fill(1), im = new Float64Array(n ** 3);
    const point = (a, b) => ({ x: 0, y: 0, z: 0, [axis]: a, ['xyz'[u]]: b });
    const options = { mode: 'slice', axis: 'xyz'[(q+2) % 3], hardWall: true };
    volume.setDisplay(options);
    volume.setWall(mask, axis);
    volume.update(re, im);
    expect(barCount.value).toBe(3);
    expect(barLo.value[1].getComponent(q)).toBe(30);
    expect(barHi.value[1].getComponent(q)).toBe(34);
    const packed = field.value.image.data;
    expect(mask.every((w, i) => w ? packed[4*i] === 0 && packed[4*i+1] === 0 : packed[4*i] !== 0)).toBe(true);
    expect(volume.sampleSection(point(0, 0))).toEqual({ density: 0, phase: null });
    expect(volume.sampleSection(point(0, 1.5))).toEqual({ density: 1, phase: 0 });
    expect(volume.sampleSection(point(0.5, 0))).toEqual({ density: 0, phase: null });
    expect(volume.sampleSection(point(0.5625, 0))).toEqual({ density: 0.25, phase: 0 });
    volume.setDisplay({ ...options, axis, section: 0.5/L });
    volume.update(re, im, false);
    expect(volume.mesh.children.filter(block => block.visible)).toHaveLength(3);
    expect(volume.sampleSection(point(0.5, 0)).density).toBe(0);
    volume.setDisplay({ ...options, mode: 'volume' });
    volume.update(re, im, false);
    expect(field.value.wrapS).toBe(ClampToEdgeWrapping);
    expect(mask.every((w, i) => !w || packed[4*i] === 0)).toBe(true);
    volume.dispose();
  });
  it.each(['x', 'y', 'z'])('matches every native cell for a shifted wall normal to %s', axis => {
    const n = 32, L = 10;
    const coord = createCoordinateArray(n, L);
    const V = new Float64Array(n**3);
    const volume = createVolume(n, L);
    const { mesh } = volume;
    const blocks = () => mesh.children.filter(child => child.geometry === mesh.geometry && child.visible);
    for (const [openings, count] of [['both', 3], ['negative', 2], ['positive', 2], ['closed', 1]]) {
      buildPotential(V, coord, 'doubleSlit', { axis, openings, width: 0.8 }, 1, [0.56, -0.32, 0.17]);
      volume.setWall(V, axis);
      const bars = blocks();
      expect(bars).toHaveLength(count);
      // 32³ fields are displayed on a 64³ lattice. Each block must still
      // start and end exactly on solver cell faces with no display offset.
      const mask = new Uint8Array(n**3);
      for (const bar of bars) {
        const ranges = ['x', 'y', 'z'].map(d => {
          const centre = (bar.position[d] / L + 0.5) * n;
          const half = bar.scale[d] * n / 2;
          expect(Number.isInteger(centre - half)).toBe(true);
          expect(Number.isInteger(centre + half)).toBe(true);
          return [centre - half, centre + half];
        });
        const [[x0, x1], [y0, y1], [z0, z1]] = ranges;
        for (let z = z0; z < z1; z++) for (let y = y0; y < y1; y++) {
          for (let x = x0; x < x1; x++) mask[x + n*(y + n*z)]++;
        }
      }
      expect(mask.every((v, i) => v === Number(V[i] !== 0))).toBe(true);
    }
    expect(mesh.children).toHaveLength(3);
    volume.setWall(V.fill(0), axis);
    expect(blocks()).toHaveLength(0);
    volume.dispose();
  });

  it('intersects the native wall with the displayed slice and registers the screen in world units', () => {
    const n = 16, L = 8;
    const coord = createCoordinateArray(n, L);
    const V = new Float64Array(n**3);
    buildPotential(V, coord, 'doubleSlit', { width: 1, slitWidth: 1, gap: 2 });
    const volume = createVolume(n, L);
    const { mesh } = volume;
    const { screenPosition, screenNormal } = mesh.material.uniforms;
    const count = () => mesh.children.filter(child => child.visible).length;
    const cut = (axis, depth) => volume.setDisplay({ mode: 'slice', axis, section: depth / L });
    cut('z', 0);
    volume.setWall(V, 'x', 2.25);
    expect(count()).toBe(3);
    expect(screenNormal.value).toBe(0);
    expect(screenPosition.value).toBe(0.5 + 2.25 / L);
    cut('x', -0.5);
    expect(count()).toBe(3);
    cut('x', 0.5);
    expect(count()).toBe(0);
    cut('y', -1.25);
    expect(count()).toBe(0);
    cut('y', 0);
    expect(count()).toBe(1);
    cut('z', L / 2);
    expect(count()).toBe(3);
    volume.setDisplay({ mode: 'surface' });
    expect(count()).toBe(0);
    volume.setDisplay({ mode: 'volume' });
    expect(count()).toBe(3);
    const material = mesh.children[0].material;
    expect(material.transparent).toBe(true);
    expect(material.depthWrite).toBe(false);
    const release = vi.spyOn(material, 'dispose');
    const releaseGeometry = vi.spyOn(mesh.geometry, 'dispose');
    volume.setWall(null);
    expect(count()).toBe(0);
    expect(screenNormal.value).toBe(-1);
    expect(() => volume.setWall(new Float64Array(1))).toThrow(RangeError);
    volume.dispose();
    expect(release).toHaveBeenCalledOnce();
    expect(releaseGeometry).toHaveBeenCalledOnce();
  });
});
