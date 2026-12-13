import { checkedTime } from '../clock.js';
import { calculateNorm, createCoordinateArray } from '../../physics/quantum.js';
import { fft1d } from '../../physics/fft.js';
import { propagator } from '../wave.js';
import { precess, spinPair } from './models.js';

// Measurement is conditional on the preparation, survival and the chosen
// output. Never construct a normalised wave from a vanishing projection.
export const floor = 1e-12;
const clamp = p => Math.min(1, Math.max(0, p));

function basis(angle, sign) {
  const c = Math.cos(angle / 2), s = Math.sin(angle / 2);
  return sign === 1 ? [c, s] : [-s, c];
}

export function spinInput(settings) {
  const { up: [a, b], down: [c, d] } = precess(settings);
  return { up: a*a + b*b, down: c*c + d*d, re: a*c + b*d, im: b*c - a*d, pure: true, selected: 1 };
}

// Select an outcome for A, leaving the conditional 2 × 2 state of B.
// Contract the full mixed density matrix, including its noise population.
export function pairInput(settings, sign) {
  const { matrix } = spinPair(settings);
  const [a, b] = basis(settings.alpha, sign);
  const up = a*a * matrix[0][0][0] + b*b * matrix[2][2][0];
  const down = a*a * matrix[1][1][0] + b*b * matrix[3][3][0];
  const selected = up + down;
  if (selected <= floor) return null;
  const factor = a * b / selected;
  const pure = settings.visibility === 1 && (
    settings.rate * settings.t === 0 || Math.abs(a*b) < Number.EPSILON ||
    settings.theta === 0 || settings.theta === Math.PI / 2
  );
  return {
    up: up / selected, down: down / selected,
    re: factor * matrix[0][3][0], im: factor * matrix[0][3][1], selected, pure,
  };
}

// Fourier transform only z. Count weight shifted to or past Nyquist, plus
// the ambiguous original Nyquist bin. Include both signs independently.
function atLimit({ N, real, imaginary, model }, shift) {
  // For hard boundaries inspect the spectrum of the zero-extended orbital
  // rather than introducing a periodic seam between the two outer faces.
  const size = model?.hardWall ? 2*N : N;
  const delta = shift * size / N;
  const a = new Float64Array(size), b = new Float64Array(size);
  let total = 0, up = 0, down = 0;
  for (let i = 0; i < N*N; i++) {
    for (let z = 0; z < N; z++) {
      a[z] = real[i + z*N*N];
      b[z] = imaginary[i + z*N*N];
    }
    a.fill(0, N);
    b.fill(0, N);
    fft1d(a, b);
    for (let k = 0; k < size; k++) {
      const p = a[k]**2 + b[k]**2, j = k < size/2 ? k : k - size;
      total += p;
      if (k === size/2 || Math.abs(j + delta) >= size/2) up += p;
      if (k === size/2 || Math.abs(j - delta) >= size/2) down += p;
    }
  }
  return { up: up / total, down: down / total };
}

function kick({ N, L, real, imaginary }, shift) {
  const out = { real: new Float64Array(N**3), imaginary: new Float64Array(N**3) };
  const q = 2 * Math.PI * shift / L;
  let i = 0;
  for (const z of createCoordinateArray(N, L)) {
    const c = Math.cos(q * z), s = Math.sin(q * z);
    for (const end = i + N*N; i < end; i++) {
      out.real[i] = c * real[i] - s * imaginary[i];
      out.imaginary[i] = s * real[i] + c * imaginary[i];
    }
  }
  return out;
}

// Integrate the branch Gram matrix per z cell. Its off-diagonal entries
// retain interference when a later spin projection erases path labels.
function layers(N, dv, a, b) {
  const out = [];
  let i = 0;
  for (let z = 0; z < N; z++) {
    let up = 0, down = 0, re = 0, im = 0;
    for (const end = i + N*N; i < end; i++) {
      const x = a.real[i], y = a.imaginary[i], u = b.real[i], v = b.imaginary[i];
      up += x*x + y*y;
      down += u*u + v*v;
      re += x*u + y*v;
      im += y*u - x*v;
    }
    out.push({ up: up*dv, down: down*dv, re: re*dv, im: im*dv });
  }
  return out;
}

// U = exp(i q z σz) is exact for a zero-duration gradient with impulse q.
// Subsequent scalar propagation acts identically on both spin components.
export function pulse(snapshot, { shift, steps }, progress) {
  const { N, L, real, imaginary } = snapshot;
  const dx = L / N, dv = dx ** 3;
  if (!Number.isInteger(shift) || Math.abs(shift) > N / 4 ||
      !Number.isInteger(steps) || steps < 0 || steps > 128) throw new Error('invalid pulse settings');
  const initial = calculateNorm(real, imaginary, dv);
  if (!Number.isFinite(initial) || initial <= floor) throw new Error('too little probability remains. prepare a new wave.');
  const limit = atLimit(snapshot, shift);
  const up = kick(snapshot, shift), down = kick(snapshot, -shift);
  let time = snapshot.time;
  if (steps) {
    const evolution = propagator(snapshot);
    for (let step = 0; step < steps; step++) {
      checkedTime(time + snapshot.dt);
      const next = evolution.step(up.real, up.imaginary, time);
      evolution.step(down.real, down.imaginary, time);
      time = next;
      progress?.(step + 1);
    }
  }
  const cells = layers(N, dv, up, down);
  return { up, down, time, initial, cells, limit, dx, shift };
}

export function analyse(result, spin, angle) {
  const { cells, initial, limit, dx, shift } = result;
  const [a, b] = basis(angle, 1);
  let u = 0, d = 0, re = 0, im = 0, plus = 0, minus = 0;
  const profile = cells.map(cell => {
    u += cell.up;
    d += cell.down;
    re += cell.re;
    im += cell.im;
    const x = spin.up * cell.up, y = spin.down * cell.down;
    const cross = 2*a*b * (spin.re * cell.re - spin.im * cell.im);
    const p = Math.max(0, a*a*x + b*b*y + cross);
    const m = Math.max(0, b*b*x + a*a*y - cross);
    plus += p;
    minus += m;
    return [p, m, x + y];
  });
  const weight = spin.up*u + spin.down*d;
  if (!Number.isFinite(weight) || weight <= floor) return null;
  const reduced = {
    up: spin.up*u / weight, down: spin.down*d / weight,
    re: (spin.re*re - spin.im*im) / weight, im: (spin.im*re + spin.re*im) / weight,
  };
  const length = clamp(Math.hypot(2*reduced.re, 2*reduced.im, reduced.up - reduced.down));
  const small = (1 - length) / 2;
  const entropy = small === 0 ? 0 : -small*Math.log2(small) - (1-small)*Math.log2(1-small);
  return {
    reduced, purity: (1 + length*length) / 2, entropy,
    overlap: u > floor && d > floor ? clamp(Math.hypot(re, im) / Math.sqrt(u*d)) : null,
    atLimit: spin.up*limit.up + spin.down*limit.down,
    survival: weight / initial,
    plus: clamp(plus / weight), minus: clamp(minus / weight),
    canProject: spin.pure || shift === 0 || Math.abs(a*b) < Number.EPSILON,
    profile: profile.map(values => values.map(p => p / (weight * dx))),
  };
}

// A coherent orbital can return to the scalar solver. A general mixed
// postselection cannot. With q = 0 the branches coincide, and a z
// measurement selects one branch even for mixed input.
export function project(result, spin, angle, sign) {
  const data = analyse(result, spin, angle);
  if (!data || (sign === 1 ? data.plus : data.minus) <= floor) throw new Error('negligible outcome probability');
  if (!data.canProject) throw new Error('the selected orbital is mixed');
  const [a, b] = basis(angle, sign);
  const { up, down, dx, shift, time } = result;
  let x, y, u, v;
  if (!spin.pure) {
    x = shift === 0 || Math.abs(a) > Math.abs(b) ? 1 : 0;
    u = 1 - x;
    y = v = 0;
  } else if (spin.up >= spin.down) {
    const pivot = Math.sqrt(spin.up);
    x = a*pivot;
    y = 0;
    u = b*spin.re / pivot;
    v = -b*spin.im / pivot;
  } else {
    const pivot = Math.sqrt(spin.down);
    x = a*spin.re / pivot;
    y = a*spin.im / pivot;
    u = b*pivot;
    v = 0;
  }
  const real = new Float64Array(up.real.length), imaginary = new Float64Array(real.length);
  for (let i = 0; i < real.length; i++) {
    real[i] = x*up.real[i] - y*up.imaginary[i] + u*down.real[i] - v*down.imaginary[i];
    imaginary[i] = x*up.imaginary[i] + y*up.real[i] + u*down.imaginary[i] + v*down.real[i];
  }
  const norm = Math.sqrt(calculateNorm(real, imaginary, dx**3));
  if (!Number.isFinite(norm) || norm <= 0) throw new Error('unable to normalise the selected wave');
  for (let i = 0; i < real.length; i++) {
    real[i] /= norm;
    imaginary[i] /= norm;
  }
  return { wave: sign === 1 ? 'spin +' : 'spin −', time, real, imaginary };
}
