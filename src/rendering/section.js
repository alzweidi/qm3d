import { fft1d } from '../physics/fft.js';

// use native cell centres and zero amplitude at every Dirichlet face, including
// blocked cells. the probe matches the shader interpolation at solver precision.
export function createWallSection(n) {
  let real, imaginary, depth, axis, bars, mask;
  const index = new Int32Array(3), fraction = new Float64Array(3);
  const point = new Float64Array(3);
  function sample(u, v) {
    point[axis] = depth;
    point[axis === 0 ? 1 : 0] = (u + 0.5) * n;
    point[axis === 2 ? 1 : 2] = (v + 0.5) * n;
    let amplitude = 1;
    for (let d = 0; d < 3; d++) {
      const x = point[d];
      if (x <= 0 || x >= n) return { real: 0, imaginary: 0, density: 0 };
      amplitude *= Math.min(1, 2*x, 2*(n-x));
      const s = Math.max(0, Math.min(n - 1, x - 0.5));
      index[d] = Math.min(n - 2, Math.floor(s));
      fraction[d] = s - index[d];
    }
    for (const { lo, hi } of bars) {
      let distance = 0;
      for (let d = 0; d < 3; d++) distance = Math.max(distance, lo[d] - point[d], point[d] - hi[d]);
      if (distance <= 0) return { real: 0, imaginary: 0, density: 0 };
      amplitude *= Math.min(1, 2*distance);
    }
    // average available neighbours before tapering. the last half-cell
    // must reach zero at the face.
    const base = index[0] + n * (index[1] + n * index[2]);
    let weight = 0, a = 0, b = 0, density = 0;
    for (let k = 0; k < 8; k++) {
      const x = k & 1, y = (k >> 1) & 1, z = k >> 2;
      const i = base + x + n * (y + n*z);
      if (mask?.[i]) continue;
      const w = (x ? fraction[0] : 1 - fraction[0]) * (y ? fraction[1] : 1 - fraction[1])
        * (z ? fraction[2] : 1 - fraction[2]);
      weight += w;
      a += w * real[i];
      b += w * imaginary[i];
      density += w * (real[i] ** 2 + imaginary[i] ** 2);
    }
    const scale = weight ? amplitude / weight : 0;
    return { real: a * scale, imaginary: b * scale, density: density * amplitude * scale };
  }
  function update(re, im, normal, section, blocks = [], excluded = null) {
    real = re;
    imaginary = im;
    axis = 'xyz'.indexOf(normal);
    depth = (section + 0.5) * n;
    bars = blocks;
    mask = excluded;
    let peak = 0;
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
      const p = sample((x + 0.5) / n - 0.5, (y + 0.5) / n - 0.5);
      peak = Math.max(peak, p.density);
    }
    return peak;
  }
  return { sample, update };
}

// restrict the wave to a plane before upsampling. both grids use cell
// centres measured in fractions of the box.
export function createSectionSampler(n, size = 256) {
  if (![n, size].every(m => Number.isInteger(m) && m >= 2 && !(m & (m - 1))) || size < n) {
    throw new RangeError('Expected power-of-two grids with size >= n');
  }
  const real = new Float32Array(size ** 2);
  const imaginary = new Float32Array(size ** 2);
  const planeRe = new Float32Array(n ** 2), planeIm = new Float32Array(n ** 2);
  const re = new Float32Array(n), im = new Float32Array(n);
  const outRe = new Float32Array(size), outIm = new Float32Array(size);
  const half = n / 2;
  const mode = i => i < half ? i : i - n;

  // correct for the first cell centre and the inverse FFT divisor. split
  // Nyquist equally between ±n/2 to interpolate a cosine about the first sample.
  const shiftRe = new Float64Array(n), shiftIm = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const angle = Math.PI * mode(i) * (1 / size - 1 / n);
    const scale = (i === half ? 0.5 : 1) * size / n;
    shiftRe[i] = Math.cos(angle) * scale;
    shiftIm[i] = Math.sin(angle) * scale;
  }

  function expandLine(start, stride) {
    let hasReal = false, hasImaginary = false;
    for (let i = 0; i < n; i++) {
      re[i] = real[start + stride * i];
      im[i] = imaginary[start + stride * i];
      hasReal ||= re[i] !== 0;
      hasImaginary ||= im[i] !== 0;
    }
    fft1d(re, im);
    outRe.fill(0, half + 1, size - half);
    outIm.fill(0, half + 1, size - half);
    for (let i = 0; i < n; i++) {
      const j = i < half ? i : i + size - n;
      outRe[j] = re[i] * shiftRe[i] - im[i] * shiftIm[i];
      outIm[j] = re[i] * shiftIm[i] + im[i] * shiftRe[i];
    }
    // the positive bin takes the opposite shift with the same half-amplitude,
    // even for complex coefficients
    outRe[half] = re[half] * shiftRe[half] + im[half] * shiftIm[half];
    outIm[half] = im[half] * shiftRe[half] - re[half] * shiftIm[half];
    fft1d(outRe, outIm, true);
    // keep a missing component exactly zero to avoid false phase near nodes
    for (let i = 0; i < size; i++) {
      real[start + stride * i] = hasReal ? outRe[i] : 0;
      imaginary[start + stride * i] = hasImaginary ? outIm[i] : 0;
    }
  }

  // one forward FFT gives the weights for every line on this axis. the Nyquist
  // halves sum to cos(πnt), keeping the slice and probe weights real.
  function weights(position) {
    const t = (position + 0.5) % 1 - 0.5 / n;
    for (let i = 0; i < n; i++) {
      const angle = 2 * Math.PI * mode(i) * t;
      re[i] = Math.cos(angle) / n;
      im[i] = i === half ? 0 : Math.sin(angle) / n;
    }
    fft1d(re, im);
  }

  function project(srcRe, srcIm, index, stride, dstRe, dstIm, target) {
    let a = 0, b = 0;
    for (let j = 0; j < n; j++, index += stride) {
      a += re[j] * srcRe[index];
      b += re[j] * srcIm[index];
    }
    dstRe[target] = a;
    dstIm[target] = b;
  }

  // keep the remaining axes in xyz order, the first along each row
  const strides = { x: [1, n, n*n], y: [n, 1, n*n], z: [n*n, 1, n] };
  function update(real3d, imaginary3d, axis, section) {
    const [depth, du, dv] = strides[axis];
    weights(section);
    for (let v = 0; v < n; v++) {
      for (let u = 0; u < n; u++) {
        const i = u + v * n;
        project(real3d, imaginary3d, u * du + v * dv, depth, planeRe, planeIm, i);
        real[u + v * size] = planeRe[i];
        imaginary[u + v * size] = planeIm[i];
      }
    }
    if (size === n) return;
    for (let v = 0; v < n; v++) expandLine(v * size, 1);
    for (let u = 0; u < size; u++) expandLine(u, size);
  }

  // probe the native plane independently of texture resolution.
  // the last projection can overwrite its first input.
  function sample(u, v) {
    weights(u);
    for (let j = 0; j < n; j++) project(planeRe, planeIm, j * n, 1, outRe, outIm, j);
    weights(v);
    project(outRe, outIm, 0, 1, outRe, outIm, 0);
    return { real: outRe[0], imaginary: outIm[0] };
  }

  return { size, real, imaginary, update, sample };
}
