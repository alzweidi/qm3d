import { createSpectralCurrent } from './spectralCurrent.js';

// A fixed Halton sequence in probability coordinates follows the evolving
// distribution without drawing a new random set of seeds on every frame.
function radicalInverse(i, base) {
  let value = 0;
  for (let weight = 1 / base; i > 0; weight /= base) {
    value += weight * (i % base);
    i = Math.floor(i / base);
  }
  return value;
}

/**
 * Sample instantaneous streamlines, ordered in the direction of current.
 * update returns the number of active vertices for a LineSegments draw.
 * Both buffers are reused. Each world-space xyz has a matching taper.
 * The shader samples phase and intensity directly from the wave texture.
 *
 * The FFT lattice has power-of-two dimensions, x fastest, with cell centres
 * numbered 0 ... n-1. Coordinates on the box faces are -0.5 and n-0.5.
 */
export function createCurrentLines(n, L, count = 512, segments = 24) {
  const dx = L / n;
  const stride = n * n;
  const mask = n - 1;
  const step = Math.min(0.016 * n, 1);
  const seeds = new Float64Array(count * 3);
  for (let i = 0; i < count; i++) {
    seeds[3*i] = radicalInverse(i + 1, 2);
    seeds[3*i + 1] = radicalInverse(i + 1, 3);
    seeds[3*i + 2] = radicalInverse(i + 1, 5);
  }

  const size = n ** 3;
  const rho = new Float32Array(size);
  const jx = new Float32Array(size);
  const jy = new Float32Array(size);
  const jz = new Float32Array(size);
  const rows = new Float64Array(stride);
  const planes = new Float64Array(n);
  const cdf = new Float64Array(n + 1);
  const current = createSpectralCurrent(n, L);
  let confined = false;
  const cell = i => confined ? Math.max(0, Math.min(n-1, i)) : i & mask;

  // Form m j = Im(conj(ψ) ∇ψ) before interpolation. Unit tangents cancel m.
  function prepare(real, imag) {
    let peak = 0;
    for (let z = 0; z < n; z++) {
      let plane = 0;
      for (let y = 0; y < n; y++) {
        const start = z * stride + y * n;
        let row = 0;
        for (let x = 0; x < n; x++) {
          const i = start + x;
          const a = real[i], b = imag[i];
          rho[i] = a*a + b*b;
          peak = Math.max(peak, rho[i]);
          row += rho[i];
        }
        rows[z*n + y] = row;
        plane += row;
      }
      planes[z] = plane;
    }
    if (peak > 0 && !confined) {
      for (let a = 0; a < n; a++) {
        for (let b = 0; b < n; b++) {
          current(real, imag, a*stride + b*n, 1, jx);
          current(real, imag, a*stride + b, n, jy);
          current(real, imag, a*n + b, stride, jz);
        }
      }
    }
    return peak;
  }

  // Invert a conditional cumulative distribution along one axis. Bilinearly
  // interpolate adjacent rows so seeds can cross cell boundaries smoothly.
  function quantile(mass, q, y = 0, z = 0) {
    const y0 = cell(Math.floor(y)) * n, y1 = cell(Math.ceil(y)) * n;
    const z0 = cell(Math.floor(z)) * stride, z1 = cell(Math.ceil(z)) * stride;
    const v = y - Math.floor(y), w = z - Math.floor(z);
    for (let i = 0; i < n; i++) {
      const a = (1-v) * mass[z0+y0+i] + v * mass[z0+y1+i];
      const b = (1-v) * mass[z1+y0+i] + v * mass[z1+y1+i];
      cdf[i+1] = cdf[i] + (1-w) * a + w * b;
    }
    const target = q * cdf[n];
    let i = 0;
    while (i < n - 1 && cdf[i+1] <= target) i++;
    return i - 0.5 + (target - cdf[i]) / (cdf[i+1] - cdf[i]);
  }

  const path = new Float32Array(3 * (segments + 1));
  const positions = new Float32Array(3 * count * segments * 2);
  const tapers = new Float32Array(count * segments * 2);
  const middle = Math.floor(segments / 2);
  let tx, ty, tz;

  function update(real, imag, hardWall = false, wallCurrent) {
    confined = hardWall;
    const peak = prepare(real, imag);
    if (!(peak > 0)) return 0;
    const excluded = confined && wallCurrent(real, imag, jx, jy, jz);

    function sample(x, y, z, index = -1) {
      if (x < -0.5 || y < -0.5 || z < -0.5 || x > n-0.5 || y > n-0.5 || z > n-0.5) return false;
      if (excluded && excluded[cell(Math.round(x)) + n*cell(Math.round(y)) + stride*cell(Math.round(z))]) return false;
      const X = Math.floor(x), Y = Math.floor(y), Z = Math.floor(z);
      const u = x - X, v = y - Y, w = z - Z;
      const x0 = cell(X), x1 = cell(X+1);
      const y0 = cell(Y) * n, y1 = cell(Y+1) * n;
      const z0 = cell(Z) * stride, z1 = cell(Z+1) * stride;
      function interpolate(a) {
        const b = (1-v) * ((1-u) * a[z0+y0+x0] + u * a[z0+y0+x1])
          + v * ((1-u) * a[z0+y1+x0] + u * a[z0+y1+x1]);
        const t = (1-v) * ((1-u) * a[z1+y0+x0] + u * a[z1+y0+x1])
          + v * ((1-u) * a[z1+y1+x0] + u * a[z1+y1+x1]);
        return (1-w) * b + w * t;
      }
      const density = interpolate(rho);
      if (density <= peak * 1e-4) return false;
      const a = interpolate(jx), b = interpolate(jy), c = interpolate(jz);
      const length = Math.sqrt(a*a + b*b + c*c);
      if (!(length > density * 5e-7 / dx)) return false;
      tx = a / length;
      ty = b / length;
      tz = c / length;
      if (index >= 0) {
        const offset = index * 3;
        const re = interpolate(real), im = interpolate(imag);
        if (re*re + im*im < 0.01 * density) return false;
        path[offset] = (x + 0.5 - n/2) * dx;
        path[offset+1] = (y + 0.5 - n/2) * dx;
        path[offset+2] = (z + 0.5 - n/2) * dx;
      }
      return true;
    }

    function trace(x, y, z, direction) {
      let i = middle;
      if (!sample(x, y, z, i)) return i;
      while (direction > 0 ? i < segments : i > 0) {
        const a = tx, b = ty, c = tz;
        let h = direction * step;
        // Midpoint RK2 with shorter steps on tight bends. Break at a
        // stagnation point instead of tracing back over the last segment.
        if (!sample(x + h*a/2, y + h*b/2, z + h*c/2)) break;
        if (a*tx + b*ty + c*tz < 0.94) {
          h *= 0.5;
          if (!sample(x + h*a/2, y + h*b/2, z + h*c/2)) break;
          if (a*tx + b*ty + c*tz < 0.7) break;
        }
        x += h * tx;
        y += h * ty;
        z += h * tz;
        if (!sample(x, y, z, i + direction)) break;
        i += direction;
      }
      return i;
    }

    let vertices = 0;
    for (let seed = 0; seed < seeds.length; seed += 3) {
      const z = quantile(planes, seeds[seed+2]);
      const y = quantile(rows, seeds[seed+1], z);
      const x = quantile(rho, seeds[seed], y, z);
      const first = trace(x, y, z, -1);
      const last = trace(x, y, z, 1);
      if (last - first < 2) continue;
      for (let i = first; i <= last; i++) {
        const t = (i - first) / (last - first);
        const f = Math.min(t / 0.76, (1-t) / 0.24);
        const taper = f*f * (3 - 2*f);
        // Interior vertices occur twice in a LineSegments draw.
        const copies = i === first || i === last ? 1 : 2;
        for (let k = 0; k < copies; k++, vertices++) {
          positions[3*vertices] = path[3*i];
          positions[3*vertices+1] = path[3*i+1];
          positions[3*vertices+2] = path[3*i+2];
          tapers[vertices] = taper;
        }
      }
    }
    return vertices;
  }
  return { positions, tapers, update };
}
