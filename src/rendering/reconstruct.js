// Double the resolution of a periodic complex field by symmetric Fourier
// interpolation. Even texels coincide with the input samples. Subtract
// 1/(4n) from each texture coordinate to align the two cell-centred grids.
export function createReconstruction(n) {
  if (!Number.isInteger(n) || n < 2 || n % 2) throw new RangeError('Expected an even grid size');
  const size = 2 * n;
  const real = new Float32Array(size ** 3);
  const imaginary = new Float32Array(size ** 3);
  const re = new Float64Array(size);
  const im = new Float64Array(size);
  const half = n / 2;

  // Split the Nyquist coefficient equally between ±n/2. Its cosine is
  // zero at every midpoint. The remaining Fourier sum is a real kernel,
  // symmetric about each midpoint, for both components of the wave.
  const kernel = new Float64Array(half);
  for (let j = 0; j < half; j++) {
    kernel[j] = (j % 2 ? -1 : 1) / (n * Math.tan(Math.PI * (j + 0.5) / n));
  }

  function extend(inputRe, inputIm, start, step, target, stride) {
    // Cache a whole line with periodic padding so that y and z can be
    // filled in place and the convolution never needs to wrap an index.
    for (let j = 0; j < n; j++) {
      const k = start + j * step;
      const wrap = j < half ? j + half + n : j - half;
      re[j + half] = re[wrap] = inputRe[k];
      im[j + half] = im[wrap] = inputIm[k];
    }

    // Interpolate two adjacent midpoints together. The previous outer
    // samples become the inner ones, halving the number of loads per tap.
    for (let j = 0; j < n; j += 2) {
      const centre = j + half;
      let leftRe = re[centre + 1], leftIm = im[centre + 1];
      let rightRe = leftRe, rightIm = leftIm;
      let r1 = 0, i1 = 0, r2 = 0, i2 = 0;
      for (let p = 0; p < half; p++) {
        const a = centre - p, b = centre + p + 2;
        const ar = re[a], ai = im[a], br = re[b], bi = im[b];
        r1 += kernel[p] * (ar + rightRe);
        i1 += kernel[p] * (ai + rightIm);
        r2 += kernel[p] * (leftRe + br);
        i2 += kernel[p] * (leftIm + bi);
        leftRe = ar;
        leftIm = ai;
        rightRe = br;
        rightIm = bi;
      }
      const k = target + 2 * j * stride;
      real[k] = re[centre];
      imaginary[k] = im[centre];
      real[k + stride] = r1;
      imaginary[k + stride] = i1;
      real[k + 2 * stride] = re[centre + 1];
      imaginary[k + 2 * stride] = im[centre + 1];
      real[k + 3 * stride] = r2;
      imaginary[k + 3 * stride] = i2;
    }
  }

  function update(inputRe, inputIm) {
    // Interpolate x, then y in each even z plane. Fill odd planes last.
    for (let z = 0; z < n; z++) {
      const base = z * 2 * size * size;
      for (let y = 0; y < n; y++) {
        extend(inputRe, inputIm, (z * n + y) * n, 1, base + 2 * y * size, 1);
      }
      for (let x = 0; x < size; x++) {
        extend(real, imaginary, base + x, 2 * size, base + x, size);
      }
    }
    for (let xy = 0; xy < size * size; xy++) {
      extend(real, imaginary, xy, 2 * size * size, xy, size * size);
    }
  }

  return { real, imaginary, update };
}
