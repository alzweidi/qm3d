// compute one axis of m j = Re(conj(ψ) (−i ∂ψ)). only direction matters for
// streamlines, so 1/m cancels. multiply by 2πk/L with k ordered as
// 0 … n/2−1, 0, −n/2+1 … −1.
export function createSpectralCurrent(n, L) {
  const re = new Float64Array(n), im = new Float64Array(n);
  const cos = new Float64Array(n), sin = new Float64Array(n);
  const scale = Math.PI / L;

  // the forward FFT produces frequencies 0, 2, 1, 3 mod 4.
  // the inverse reads that order directly, saving two permutations.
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

  // the last group holds k + m·n/base, where k is its bit-reversed start
  // index. F† diag(2k/n) F combines the final forward butterfly, momentum
  // factor and first inverse butterfly. include the group offset in the diagonal.
  const diagonal = new Float64Array(n);
  for (let j = 0; j < n; j += base) {
    let bits = j, k = 0;
    for (let m = 1; m < n; m *= 2) {
      k = (k << 1) | (bits & 1);
      bits >>= 1;
    }
    diagonal[j] = 2 * base * k / n - 1;
  }

  return function current(real, imaginary, offset, stride, out) {
    for (let j = 0; j < n; j++) {
      re[j] = real[offset + j*stride];
      im[j] = imaginary[offset + j*stride];
    }

    // radix-4 decimation in frequency
    for (let h = n / 4; h >= base; h /= 4) {
      for (let p = 0; p < n; p += 4*h) {
        for (let j = 0; j < h; j++) {
          const a = p+j, b = a+h, c = b+h, d = c+h;
          const sr = re[a]+re[c], si = im[a]+im[c], tr = re[b]+re[d], ti = im[b]+im[d];
          const ur = re[a]-re[c], ui = im[a]-im[c], vr = re[b]-re[d], vi = im[b]-im[d];
          const c1 = cos[h+j], c2 = cos[2*h+j], c3 = cos[3*h+j];
          const s1 = sin[h+j], s2 = sin[2*h+j], s3 = sin[3*h+j];
          re[a] = sr + tr;
          im[a] = si + ti;
          re[b] = (sr-tr)*c2 + (si-ti)*s2;
          im[b] = (si-ti)*c2 - (sr-tr)*s2;
          re[c] = (ur+vi)*c1 + (ui-vr)*s1;
          im[c] = (ui-vr)*c1 - (ur+vi)*s1;
          re[d] = (ur-vi)*c3 + (ui+vr)*s3;
          im[d] = (ui+vr)*c3 - (ur-vi)*s3;
        }
      }
    }

    // the Nyquist signs sample identically and their derivatives average
    // to zero. remove the −n/2 term from the first butterfly.
    let nyRe = 0, nyIm = 0;
    for (let j = 0; j < base; j += 2) {
      nyRe += re[j] - re[j+1];
      nyIm += im[j] - im[j+1];
    }
    if (base === 2) {
      for (let j = 0; j < n; j += 2) {
        const ar = re[j], ai = im[j], br = re[j+1], bi = im[j+1], g = diagonal[j];
        re[j] = g*ar + br;
        im[j] = g*ai + bi;
        re[j+1] = g*br + ar;
        im[j+1] = g*bi + ai;
      }
    } else {
      // circulant matrix with first row [g, 1−i, −1, 1+i]
      for (let j = 0; j < n; j += 4) {
        const ar = re[j], ai = im[j], br = re[j+1], bi = im[j+1];
        const cr = re[j+2], ci = im[j+2], dr = re[j+3], di = im[j+3];
        const g = diagonal[j];
        re[j]   = g*ar - cr + (br+dr) + (bi-di);
        im[j]   = g*ai - ci + (bi+di) - (br-dr);
        re[j+1] = g*br - dr + (ar+cr) - (ai-ci);
        im[j+1] = g*bi - di + (ai+ci) + (ar-cr);
        re[j+2] = g*cr - ar + (br+dr) - (bi-di);
        im[j+2] = g*ci - ai + (bi+di) + (br-dr);
        re[j+3] = g*dr - br + (ar+cr) + (ai-ci);
        im[j+3] = g*di - bi + (ai+ci) - (ar-cr);
      }
    }

    for (let j = 0; j < base; j += 2) {
      re[j] += nyRe;
      im[j] += nyIm;
      re[j+1] -= nyRe;
      im[j+1] -= nyIm;
    }

    // undo the radix-4 stages in reverse order
    for (let h = base; h < n; h *= 4) {
      for (let p = 0; p < n; p += 4*h) {
        for (let j = 0; j < h; j++) {
          const a = p+j, b = a+h, c = b+h, d = c+h;
          const c1 = cos[h+j], c2 = cos[2*h+j], c3 = cos[3*h+j];
          const s1 = sin[h+j], s2 = sin[2*h+j], s3 = sin[3*h+j];
          const br = re[b]*c2 - im[b]*s2, bi = im[b]*c2 + re[b]*s2;
          const cr = re[c]*c1 - im[c]*s1, ci = im[c]*c1 + re[c]*s1;
          const dr = re[d]*c3 - im[d]*s3, di = im[d]*c3 + re[d]*s3;
          const sr = re[a]+br, si = im[a]+bi, tr = cr+dr, ti = ci+di;
          const ur = re[a]-br, ui = im[a]-bi, vr = cr-dr, vi = ci-di;
          re[a] = sr + tr;
          im[a] = si + ti;
          re[b] = ur - vi;
          im[b] = ui + vr;
          re[c] = sr - tr;
          im[c] = si - ti;
          re[d] = ur + vi;
          im[d] = ui - vr;
        }
      }
    }

    for (let j = 0; j < n; j++) {
      const p = offset + j*stride;
      out[p] = scale * (real[p]*re[j] + imaginary[p]*im[j]);
    }
  };
}
