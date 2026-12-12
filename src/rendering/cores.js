// Count signed crossings of the positive real axis by a complex line segment.
// The half-open convention counts a crossing at a vertex only once.
function crossing(ar, ai, br, bi) {
  if (ai <= 0 && bi > 0 && ar*bi > ai*br) return 1;
  if (bi <= 0 && ai > 0 && ar*bi < ai*br) return -1;
  return 0;
}

// Project the eight corners onto a constant and three independent slopes.
// Squared error lies in the remaining four (mixed) Walsh coefficients.
function slopes(field, i, n, stride, out) {
  const j = i + stride;
  const a = field[i], b = field[i+1], c = field[i+n], d = field[i+n+1];
  const e = field[j], f = field[j+1], g = field[j+n], h = field[j+n+1];
  const x = b-a + d-c + f-e + h-g;
  const y = c-a + d-b + g-e + h-f;
  const z = e-a + f-b + g-c + h-d;
  out[0] = x;
  out[1] = y;
  out[2] = z;
  return (a-b-c+d+e-f-g+h)**2 + (a-b+c-d-e+f-g+h)**2 +
    (a+b-c-d-e-f+g+h)**2 + (a-b-c+d-e+f+g-h)**2;
}

// A nodal sheet can give spurious winding when the phase flips by π.
// Both singular values of the local complex gradient must rise above the
// nonlinearity of the cell. Check positive definiteness of J Jᵀ − εI.
function resolved(real, imaginary, i, n, stride, r, s) {
  const error = slopes(real, i, n, stride, r) + slopes(imaginary, i, n, stride, s);
  const rr = r[0]**2 + r[1]**2 + r[2]**2;
  const ss = s[0]**2 + s[1]**2 + s[2]**2;
  const rs = r[0]*s[0] + r[1]*s[1] + r[2]*s[2];
  const threshold = 0.1 * error + 1e-6 * (rr + ss);
  return rr > threshold && (rr - threshold)*(ss - threshold) > rs*rs;
}

// A resolved phase singularity pierces a face with winding ±1. Locate the
// simultaneous real and imaginary zero of ψ = a + b·u + c·v + d·u·v.
function pierce(real, imag, i, du, dv, floor, hit) {
  const j = i + du, k = i + dv, l = j + dv;
  const ar = real[i], ai = imag[i], er = real[j], ei = imag[j];
  const fr = real[k], fi = imag[k], gr = real[l], gi = imag[l];
  const winding = crossing(ar, ai, er, ei) + crossing(er, ei, gr, gi)
    + crossing(gr, gi, fr, fi) + crossing(fr, fi, ar, ai);
  if (!winding) return 0;

  const signal = Math.max(ar*ar + ai*ai, er*er + ei*ei, fr*fr + fi*fi, gr*gr + gi*gi);
  if (signal < floor) return 0;
  const br = er - ar, bi = ei - ai, cr = fr - ar, ci = fi - ai;
  const dr = gr - fr - br, di = gi - fi - bi;
  // Eliminate v using det(a + b·u, c + d·u) = 0. The derivative of this
  // quadratic at a root is the Jacobian, whose sign is the winding.
  const A = br*di - bi*dr;
  const B = ar*di - ai*dr + br*ci - bi*cr;
  const C = ar*ci - ai*cr;
  const det2 = B*B - 4*A*C;
  if (det2 <= 1e-8 * signal*signal) return 0; // Rank-deficient standing waves.
  const det = winding * Math.sqrt(det2);
  const u = B*det >= 0 ? -2*C/(B + det) : (det - B)/(2*A);
  const x = cr + dr*u, y = ci + di*u;
  const v = -((ar + br*u)*x + (ai + bi*u)*y) / (x*x + y*y);
  // An edge zero leaves its phase jump ambiguous. Allow for Float32
  // rounding of a rotated complex field near a poorly conditioned root.
  const margin = 1e-4;
  if (!(u > margin && u < 1 - margin && v > margin && v < 1 - margin)) return 0;
  hit[0] = u;
  hit[1] = v;
  return winding;
}

// Trace only singly quantised cores supported by the local sampling.
// The line buffer uses world-space xyz pairs and update returns the active
// vertex count. Cores terminate at the last sample inside the domain.
export function createCoreLines(n, L) {
  const dx = L / n, origin = (0.5 - n/2) * dx;
  const stride = n*n;
  const signs = new Uint8Array(n**3);
  const positions = new Float32Array(6 * (n - 1)**3);
  const hit = new Float64Array(2);
  const gradRe = new Float64Array(3), gradIm = new Float64Array(3);
  const start = new Float64Array(3), end = new Float64Array(3);
  const axes = [1, n, stride];

  // Cells abut at shared grid samples. Both sides evaluate their shared
  // face in identical order so adjacent segments have matching endpoints.
  function update(real, imaginary) {
    let peak = 0;
    for (let i = 0; i < signs.length; i++) {
      const r = real[i], j = imaginary[i];
      signs[i] = (r > 0 ? 1 : 0) | (j > 0 ? 2 : 0);
      peak = Math.max(peak, r*r + j*j);
    }
    if (!peak) return 0;
    // Density grows quadratically with distance from a simple zero.
    // Scale the signal floor with the square of the sampling interval.
    const floor = Math.max(1e-12, peak / (2 * n*n));
    let offset = 0;
    for (let z = 0; z < n - 1; z++) {
      for (let y = 0; y < n - 1; y++) {
        for (let x = 0; x < n - 1; x++) {
          const i = x + n*y + stride*z, j = i + stride;
          // Both components must change sign in the cell.
          const a = signs[i], b = signs[i+1], c = signs[i+n], d = signs[i+n+1];
          const e = signs[j], f = signs[j+1], g = signs[j+n], h = signs[j+n+1];
          if ((a & b & c & d & e & f & g & h) || (a | b | c | d | e | f | g | h) !== 3) continue;
          if (!resolved(real, imaginary, i, n, stride, gradRe, gradIm)) continue;
          let from = 0, to = 0;
          for (let axis = 0; axis < 3; axis++) {
            const u = (axis + 1) % 3, v = (axis + 2) % 3;
            for (let side = 0; side <= 1; side++) {
              const w = pierce(real, imaginary, i + side*axes[axis], axes[u], axes[v], floor, hit);
              if (!w) continue;
              const inbound = side ? w < 0 : w > 0;
              const point = inbound ? start : end;
              point[axis] = side;
              point[u] = hit[0];
              point[v] = hit[1];
              if (inbound) from++;
              else to++;
            }
          }
          // Multiple cores within one cell cannot be paired reliably.
          if (from !== 1 || to !== 1) continue;
          positions[offset++] = origin + (x + start[0]) * dx;
          positions[offset++] = origin + (y + start[1]) * dx;
          positions[offset++] = origin + (z + start[2]) * dx;
          positions[offset++] = origin + (x + end[0]) * dx;
          positions[offset++] = origin + (y + end[1]) * dx;
          positions[offset++] = origin + (z + end[2]) * dx;
        }
      }
    }
    return offset / 3;
  }
  return { positions, update };
}
