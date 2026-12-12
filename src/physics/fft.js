// fft implementations for quantum wave simulation
// complex number utilities and fast fourier transform functions

/**
 * complex number multiplication
 * @param {number} ar - real part of first complex number
 * @param {number} ai - imaginary part of first complex number  
 * @param {number} br - real part of second complex number
 * @param {number} bi - imaginary part of second complex number
 * @returns {number[]} [real, imaginary] result
 */
export const cMul = (ar, ai, br, bi) => [ar * br - ai * bi, ar * bi + ai * br];

/**
 * complex exponential: e^(i*theta) = cos(theta) + i*sin(theta)
 * @param {number} theta - angle in radians
 * @returns {number[]} [cos(theta), sin(theta)]
 */
export const cExp = (theta) => [Math.cos(theta), Math.sin(theta)];

function ensurePowerOfTwo(n) {
    if (!Number.isInteger(n) || n < 2 || (n & (n - 1)) !== 0) throw new Error('FFT requires power-of-two length >= 2');
}

function ensureSameLength(re, im, caller) {
    if (re.length !== im.length) {
        throw new Error(`${caller} requires re and im to have the same length; got re.length=${re.length}, im.length=${im.length}`);
    }
}

function ensureFft3dLengths(re, im, N, lineRe, lineIm) {
    ensureSameLength(re, im, 'fft3d');
    const expected = N * N * N;
    if (re.length !== expected) {
        throw new Error(`fft3d requires re/im length === N^3; got length=${re.length}, N=${N}`);
    }
    if (lineRe.length < N || lineIm.length < N) {
        throw new Error(`fft3d requires lineRe/lineIm length >= N; got lineRe.length=${lineRe.length}, lineIm.length=${lineIm.length}, N=${N}`);
    }
}

function bitReversePermutationInPlace(re, im) {
    const n = re.length;
    let j = 0;
    for (let i = 0; i < n; i++) {
        if (i < j) {
            const tr = re[i];
            const ti = im[i];
            re[i] = re[j];
            im[i] = im[j];
            re[j] = tr;
            im[j] = ti;
        }
        let m = n >> 1;
        while (m >= 1 && j >= m) {
            j -= m;
            m >>= 1;
        }
        j += m;
    }
}

function processBlocks(re, im, n, len, wlen_r, wlen_i) {
    for (let i = 0; i < n; i += len) {
        let wr = 1, wi = 0;
        const half = len >> 1;

        for (let k = 0; k < half; k++) {
            const a = i + k, b = a + half;
            const u_r = re[a], u_i = im[a];
            const v_r = re[b] * wr - im[b] * wi;
            const v_i = re[b] * wi + im[b] * wr;

            re[a] = u_r + v_r;
            im[a] = u_i + v_i;
            re[b] = u_r - v_r;
            im[b] = u_i - v_i;

            const nwr = wr * wlen_r - wi * wlen_i;
            wi = wr * wlen_i + wi * wlen_r;
            wr = nwr;
        }
    }
}

function applyStages(re, im, inverse) {
    const n = re.length;
    for (let len = 2; len <= n; len <<= 1) {
        const ang = (inverse ? +2 * Math.PI : -2 * Math.PI) / len;
        const wlen_r = Math.cos(ang);
        const wlen_i = Math.sin(ang);
        processBlocks(re, im, n, len, wlen_r, wlen_i);
    }
}

function normalizeInverse(re, im) {
    const n = re.length;
    for (let i = 0; i < n; i++) {
        re[i] /= n;
        im[i] /= n;
    }
}

/**
 * 1D fast fourier transform using Cooley-Tukey algorithm
 * @param {Float32Array} re - real part array (modified in place)
 * @param {Float32Array} im - imaginary part array (modified in place)
 * @param {boolean} inverse - whether to perform inverse FFT
 */
export function fft1d(re, im, inverse = false) {
    ensureSameLength(re, im, 'fft1d');
    ensurePowerOfTwo(re.length);
    bitReversePermutationInPlace(re, im);
    applyStages(re, im, inverse);
    if (inverse) {
        normalizeInverse(re, im);
    }
}

/**
 * create an fft plan for optimized repeated transforms
 * @param {number} n - size of transform (must be power of 2)
 * @returns {Object} fft plan with precomputed values
 */
export function makeFFTPlan(n) {
    ensurePowerOfTwo(n);

    // precompute bit-reversal pairs
    const pairs = [];
    let j = 0;
    for (let i = 0; i < n; i++) {
        if (i < j) pairs.push([i, j]);
        let m = n >> 1;
        while (m >= 1 && j >= m) {
            j -= m;
            m >>= 1;
        }
        j += m;
    }

    // precompute twiddle factors for each stage
    const stages = [];
    for (let len = 2; len <= n; len <<= 1) {
        const angF = -2 * Math.PI / len;
        const angI = +2 * Math.PI / len;
        stages.push({
            len,
            half: len >> 1,
            wlen_r_f: Math.cos(angF),
            wlen_i_f: Math.sin(angF),
            wlen_r_i: Math.cos(angI),
            wlen_i_i: Math.sin(angI)
        });
    }

    return { n, pairs, stages };
}

/**
 * planned 1d fft using precomputed plan for better performance
 * @param {Float32Array} re - real part array
 * @param {Float32Array} im - imaginary part array  
 * @param {boolean} inverse - whether to perform inverse fft
 * @param {Object} plan - precomputed fft plan
 */
export function fft1d_p(re, im, inverse, plan) {
    ensureSameLength(re, im, 'fft1d_p');
    const n = re.length;
    if (plan?.n !== n) {
        fft1d(re, im, inverse);
        return;
    }

    // apply bit-reversal using precomputed pairs
    for (const [a, b] of plan.pairs) {
        const tr = re[a], ti = im[a];
        re[a] = re[b];
        im[a] = im[b];
        re[b] = tr;
        im[b] = ti;
    }

    // apply stages using precomputed twiddle factors
    for (const st of plan.stages) {
        const wlen_r = inverse ? st.wlen_r_i : st.wlen_r_f;
        const wlen_i = inverse ? st.wlen_i_i : st.wlen_i_f;
        const len = st.len, half = st.half;

        for (let i = 0; i < n; i += len) {
            let wr = 1, wi = 0;
            for (let k = 0; k < half; k++) {
                const a = i + k, b = a + half;
                const u_r = re[a], u_i = im[a];
                const v_r = re[b] * wr - im[b] * wi;
                const v_i = re[b] * wi + im[b] * wr;

                re[a] = u_r + v_r;
                im[a] = u_i + v_i;
                re[b] = u_r - v_r;
                im[b] = u_i - v_i;

                const nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
        }
    }

    // normalise for inverse transform
    if (inverse) {
        for (let i = 0; i < n; i++) {
            re[i] /= n;
            im[i] /= n;
        }
    }
}

// Share precomputed twiddles and a single XZ plane across transforms of
// the same size. The dominant workspace remains the wave itself.
const plans = new Map();

function createLinePlan(n) {
  const reverse = new Uint32Array(n), cos = new Float64Array(n), sin = new Float64Array(n);
  for (let i = 1; i < n; i++) reverse[i] = (reverse[i >> 1] >> 1) | ((i & 1) * (n >> 1));
  // An odd number of binary stages starts with radix 2, otherwise radix 4.
  // Each remaining stage stores its three twiddles at h ... 4h-1.
  const base = Math.log2(n) % 2 ? 2 : 4;
  for (let h = base; h < n; h *= 4) {
    for (let j = 0; j < h; j++) {
      for (let k = 1; k <= 3; k++) {
        const angle = Math.PI * j * k / (2 * h);
        cos[k*h + j] = Math.cos(angle);
        sin[k*h + j] = Math.sin(angle);
      }
    }
  }
  return { n, base, reverse, cos, sin, planeRe: new Float64Array(n*n), planeIm: new Float64Array(n*n) };
}

function transformLine(real, imaginary, offset, stride, scale, re, im, plan) {
  const { n, base, reverse, cos, sin } = plan;
  // Gather the strided input in bit-reversed order and perform the
  // first butterfly before storing anything in the caller's line buffers.
  if (base === 2) {
    const half = stride * (n / 2);
    for (let j = 0; j < n; j += 2) {
      const idx = offset + reverse[j]*stride;
      const ar = real[idx], ai = imaginary[idx], br = real[idx+half], bi = imaginary[idx+half];
      re[j] = ar + br;
      im[j] = ai + bi;
      re[j+1] = ar - br;
      im[j+1] = ai - bi;
    }
  } else {
    const step = stride * (n / 4);
    for (let j = 0; j < n; j += 4) {
      const a = offset + reverse[j]*stride, b = a+step, c = b+step, d = c+step;
      const sr = real[a]+real[c], si = imaginary[a]+imaginary[c];
      const ur = real[a]-real[c], ui = imaginary[a]-imaginary[c];
      const tr = real[b]+real[d], ti = imaginary[b]+imaginary[d];
      const vr = real[b]-real[d], vi = imaginary[b]-imaginary[d];
      re[j] = sr + tr;
      im[j] = si + ti;
      re[j+1] = ur + vi;
      im[j+1] = ui - vr;
      re[j+2] = sr - tr;
      im[j+2] = si - ti;
      re[j+3] = ur - vi;
      im[j+3] = ui + vr;
    }
  }
  // Each butterfly combines four length-h transforms. Bit reversal
  // puts the frequency branches in the order 0, 2, 1, 3.
  for (let h = base; h < n; h *= 4) {
    for (let p = 0; p < n; p += 4*h) {
      for (let j = 0; j < h; j++) {
        const a = p+j, b = a+h, c = b+h, d = c+h;
        const c1 = cos[h+j], c2 = cos[2*h+j], c3 = cos[3*h+j];
        const s1 = sin[h+j], s2 = sin[2*h+j], s3 = sin[3*h+j];
        const br = re[b]*c2 + im[b]*s2, bi = im[b]*c2 - re[b]*s2;
        const cr = re[c]*c1 + im[c]*s1, ci = im[c]*c1 - re[c]*s1;
        const dr = re[d]*c3 + im[d]*s3, di = im[d]*c3 - re[d]*s3;
        const sr = re[a]+br, si = im[a]+bi, tr = cr+dr, ti = ci+di;
        const ur = re[a]-br, ui = im[a]-bi, vr = cr-dr, vi = ci-di;
        re[a] = sr + tr;
        im[a] = si + ti;
        re[b] = ur + vi;
        im[b] = ui - vr;
        re[c] = sr - tr;
        im[c] = si - ti;
        re[d] = ur - vi;
        im[d] = ui + vr;
      }
    }
  }
  for (let j = 0; j < n; j++) {
    const idx = offset + j*stride;
    real[idx] = re[j]*scale;
    imaginary[idx] = im[j]*scale;
  }
}

/**
 * In-place cubic FFT with x fastest. Each line uses precisely N values
 * from its scratch buffers, even if the caller supplied extra capacity.
 * Pass Float64Array scratch for double-precision wave functions.
 */
export function fft3d(re, im, N, inverse, lineRe, lineIm) {
  ensurePowerOfTwo(N);
  ensureFft3dLengths(re, im, N, lineRe, lineIm);
  if (!plans.has(N)) plans.set(N, createLinePlan(N));
  const plan = plans.get(N);
  // Swapping real and imaginary is S(v) = i·conj(v). The same forward
  // kernel therefore gives the inverse by applying S·FFT·S / N per axis.
  const scale = inverse ? 1 / N : 1;
  const a = inverse ? im : re, b = inverse ? re : im;
  for (let i = 0; i < N*N; i++) transformLine(a, b, i*N, 1, scale, lineRe, lineIm, plan);
  for (let z = 0; z < N; z++) {
    for (let x = 0; x < N; x++) transformLine(a, b, z*N*N + x, N, scale, lineRe, lineIm, plan);
  }

  // Direct z lines jump N² cells on every load, repeatedly evicting
  // the same cache lines. Transpose an XZ plane so z is contiguous.
  const { planeRe, planeIm } = plan;
  for (let y = 0; y < N; y++) {
    for (let z = 0; z < N; z++) {
      const base = z*N*N + y*N;
      for (let x = 0; x < N; x++) {
        planeRe[x*N + z] = a[base+x];
        planeIm[x*N + z] = b[base+x];
      }
    }
    for (let x = 0; x < N; x++) transformLine(planeRe, planeIm, x*N, 1, scale, lineRe, lineIm, plan);
    for (let z = 0; z < N; z++) {
      const base = z*N*N + y*N;
      for (let x = 0; x < N; x++) {
        a[base+x] = planeRe[x*N + z];
        b[base+x] = planeIm[x*N + z];
      }
    }
  }
}

/**
 * run self-tests for fft implementation
 * verifies round-trip accuracy and complex arithmetic
 */
export function runFFTSelfTests() {
  try {
        // test 1d fft round-trip
        const n = 32;
        const re = new Float32Array(n);
        const im = new Float32Array(n);

        for (let i = 0; i < n; i++) {
            re[i] = Math.random() * 2 - 1;
            im[i] = Math.random() * 2 - 1;
        }

        const r1 = re.slice(), i1 = im.slice();
        fft1d(re, im, false);
        fft1d(re, im, true);

        let err = 0, norm = 0;
        for (let i = 0; i < n; i++) {
            const dr = re[i] - r1[i], di = im[i] - i1[i];
            err += dr * dr + di * di;
            norm += r1[i] * r1[i] + i1[i] * i1[i];
        }
        const e1 = Math.sqrt(err / (norm + 1e-12));
        /* c8 ignore next */
        if (e1 >= 1e-5) throw new Error("FFT(1D) round‑trip error too large");

        // test complex multiplication
        const cm = cMul(1, 2, 3, 4);
        /* c8 ignore next */
        if (Math.abs(cm[0] + 5) >= 1e-6 || Math.abs(cm[1] - 10) >= 1e-6) throw new Error("cMul incorrect");

        // test complex exponential
        const dtt = 0.01, Vc = 2;
        const eh = cExp(-0.5 * dtt * Vc);
        /* c8 ignore next */
        if (Math.abs(eh[0] * eh[0] + eh[1] * eh[1] - 1) >= 1e-6) throw new Error("exp phase not unit magnitude");

        // test 3d fft round-trip
        const NN = 8;
        const sz = NN * NN * NN;
        const Re3 = new Float32Array(sz);
        const Im3 = new Float32Array(sz);

        for (let i = 0; i < sz; i++) {
            Re3[i] = Math.random() * 2 - 1;
            Im3[i] = Math.random() * 2 - 1;
        }

        const Re3b = Re3.slice(), Im3b = Im3.slice();
        const sRe = new Float32Array(NN), sIm = new Float32Array(NN);

        fft3d(Re3, Im3, NN, false, sRe, sIm);
        fft3d(Re3, Im3, NN, true, sRe, sIm);

        let e3 = 0, n3 = 0;
        for (let i = 0; i < sz; i++) {
            const dr = Re3[i] - Re3b[i], di = Im3[i] - Im3b[i];
            e3 += dr * dr + di * di;
            n3 += Re3b[i] * Re3b[i] + Im3b[i] * Im3b[i];
        }
        const e3rel = Math.sqrt(e3 / (n3 + 1e-12));
        /* c8 ignore next */
        if (e3rel >= 1e-5) throw new Error("FFT(3D) round‑trip error too large");

        console.log("✓ FFT self-tests passed");
    } catch (e) {
        console.error("FFT self‑tests failed:", e);
        throw e;
  }
}
