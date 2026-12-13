import { rustSpectrum } from '../../engine/methods.js';
import { fft3d } from '../../physics/fft.js';
import { createCoordinateArray, createKSpaceArrays, renormalize } from '../../physics/quantum.js';
import { createEvolution } from '../../physics/evolution.js';
import { createObservables } from '../../physics/observables.js';

// count repeated levels separately. any quantum number ≥ count already has
// at least count lower neighbours on its own axis.
function harmonicLevels(model, count) {
  if (model.id !== 'harmonic') return [];
  const { omegaX = 1, omegaY = 1, omegaZ = 1 } = model.params ?? {};
  if (Math.min(omegaX,omegaY,omegaZ) <= 0) return [];
  const energies = [];
  for (let x = 0; x < count; x++) for (let y = 0; y < count; y++) for (let z = 0; z < count; z++) {
    energies.push((x+0.5)*omegaX + (y+0.5)*omegaY + (z+0.5)*omegaZ);
  }
  return energies.sort((a,b) => a-b).slice(0,count);
}

// a small residual can still hide a coarse grid or a trap that feels the periodic boundary
function assessGrid(states, { N, L, model }) {
  const levels = harmonicLevels(model,states.length);
  const measure = createObservables(N,L);
  const zero = new Float64Array(N**3);
  for (const [i,state] of states.entries()) {
    state.highK = measure(state.values,zero).highK;
    if (levels.length) {
      state.reference = levels[i];
      state.deviation = (state.energy-levels[i])/levels[i];
    }
  }
}

function dot(x, y) {
  let s = 0;
  for (let i = 0; i < x.length; i++) s += x[i]*y[i];
  return s;
}

function add(x, a, y) {
  for (let i = 0; i < x.length; i++) x[i] += a*y[i];
}

function scale(x, a) {
  for (let i = 0; i < x.length; i++) x[i] *= a;
}

// all cells have equal volume, so use Euclidean norms and rescale once at the end
function append(basis, x) {
  const initial = Math.sqrt(dot(x, x));
  for (let pass = 0; pass < 2; pass++) {
    for (const y of basis) add(x, -dot(x, y), y);
  }
  const norm = Math.sqrt(dot(x, x));
  if (norm <= initial * 1e-10) return;
  scale(x, 1/norm);
  basis.push(x);
}

// cyclic Jacobi rotations on the symmetric Ritz matrix. columns hold
// eigenvectors in order of increasing energy.
function diagonalise(A) {
  const n = A.length;
  // scale the stopping criterion with the projected Hamiltonian
  let scale = 0;
  for (const row of A) for (const x of row) scale = Math.max(scale, Math.abs(x));
  const tolerance = 2*Number.EPSILON*scale;
  const columns = A.map((_, i) => {
    const v = new Float64Array(n);
    v[i] = 1;
    return v;
  });
  for (let sweep = 0; sweep < 50; sweep++) {
    let changed = false;
    for (let p = 0; p < n; p++) for (let q = p+1; q < n; q++) {
      const apq = A[p][q];
      if (Math.abs(apq) <= tolerance) continue;
      changed = true;
      const tau = (A[q][q] - A[p][p]) / (2*apq);
      const t = (tau < 0 ? -1 : 1) / (Math.abs(tau) + Math.hypot(1, tau));
      const c = 1/Math.hypot(1, t), s = t*c;
      A[p][p] -= t*apq;
      A[q][q] += t*apq;
      A[p][q] = A[q][p] = 0;
      for (let k = 0; k < n; k++) {
        if (k !== p && k !== q) {
          const x = A[p][k], y = A[q][k];
          A[p][k] = A[k][p] = c*x - s*y;
          A[q][k] = A[k][q] = s*x + c*y;
        }
        const x = columns[p][k], y = columns[q][k];
        columns[p][k] = c*x - s*y;
        columns[q][k] = s*x + c*y;
      }
    }
    if (!changed) break;
  }
  return columns.map((v, i) => ({ v, energy: A[i][i] })).sort((a,b) => a.energy-b.energy);
}

function sampleHamiltonian({ N, L, model, mass }) {
  if (!Number.isInteger(N) || N > 64 || N < 4 || (N & (N-1))) throw new RangeError('use a grid from 4³ to 64³');
  const coord = createCoordinateArray(N, L);
  const evolution = createEvolution(coord, L, { mass, model, dt: 1 });
  if (evolution.dynamic) throw new RangeError('choose a static potential. a field that depends on t has no fixed spectrum.');
  const V = evolution.sample(0);
  let low = Infinity, high = -Infinity;
  for (const v of V) {
    if (!Number.isFinite(v)) throw new RangeError('the potential must be finite');
    low = Math.min(low, v);
    high = Math.max(high, v);
  }
  return { evolution, V, low, high };
}

function operators({ N, L, model, mass }, { evolution, V, low, high }) {
  const { kx2 } = createKSpaceArrays(N, L);
  const T = new Float64Array(N**3);
  let j = 0;
  for (const z of kx2) for (const y of kx2) for (const x of kx2) T[j++] = (x+y+z)/(2*mass);

  // both operators preserve real vectors, so one complex FFT pair handles two
  // vectors. only the real-space V term contributes potential energy to H.
  const line = new Float64Array(N), imag = new Float64Array(N), pad = new Float64Array(N**3);
  function fourier(vectors, multiplier) {
    for (let i = 0; i < vectors.length; i += 2) {
      const x = vectors[i], y = vectors[i+1] ?? pad.fill(0);
      fft3d(x, y, N, false, line, imag);
      for (let k = 0; k < x.length; k++) {
        x[k] *= multiplier[k];
        y[k] *= multiplier[k];
      }
      fft3d(x, y, N, true, line, imag);
    }
  }
  const shift = Math.max(T[1], Math.min(1, (high - low)/10));
  const inverse = T.map(t => 1/(shift+t));
  const weight = V.map(v => 1/Math.sqrt(1 + (v-low)/(shift + T[N/2])));
  function weightField(x) {
    for (let k = 0; k < x.length; k++) x[k] *= model.hardWall && V[k] ? 0 : weight[k];
  }
  function precondition(vectors) {
    vectors.forEach(weightField);
    fourier(vectors, inverse);
    vectors.forEach(weightField);
  }
  function apply(vectors) {
    if (model.hardWall) return vectors.map(evolution.action);
    const images = vectors.map(x => x.slice());
    fourier(images, T);
    images.forEach((image, i) => {
      const x = vectors[i];
      for (let k = 0; k < x.length; k++) image[k] += V[k]*x[k];
    });
    return images;
  }
  return { apply, precondition, constant: low === high, mask: model.hardWall ? V : null };
}

function initialBlock(N, count, constant, mask) {
  // a repeatable perturbation breaks parity restrictions in asymmetric fields
  // and allows repeated eigenvalues in the same symmetry sector
  let seed = 127;
  const basis = [];
  for (let i = 0; i < count; i++) {
    const x = new Float64Array(N**3);
    const stride = i === 0 ? 1 : N**Math.floor((i-1)/2);
    const modes = [[1,1,1],[2,1,1],[1,2,1],[1,1,2],[2,2,1],[2,1,2],[1,2,2]];
    for (let k = 0; k < x.length; k++) {
      if (mask?.[k]) continue;
      if (mask && constant) {
        x[k] = modes[i].reduce((a, m, axis) =>
          a * Math.sin(Math.PI*m*((Math.floor(k/N**axis)%N)+0.5)/N), 1);
        continue;
      }
      const angle = 2*Math.PI*((Math.floor(k/stride)%N)+0.5)/N;
      seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
      const noise = constant ? 0 : 0.1*(seed/2**32 - 0.5);
      x[k] = (i === 0 ? 1 : i%2 ? Math.sin(angle) : Math.cos(angle)) + noise;
    }
    append(basis, x);
  }
  return basis;
}

// LOBPCG with orthogonalised trial basis [X, W, P]. recompute H X each step
// to measure the full residual even for nearly degenerate levels.
export function solveSpectrum(options, onProgress = () => {}) {
  const { N, L, count = 4, tolerance = 1e-5, maxIterations = 100 } = options;
  if (!Number.isInteger(count) || count < 1 || count > 7) throw new RangeError('choose one to seven states');
  if (!Number.isInteger(maxIterations) || maxIterations < 1 || !(tolerance > 0 && Number.isFinite(tolerance))) {
    throw new RangeError('check the solver settings');
  }
  const samples = sampleHamiltonian(options);
  const rust = rustSpectrum({ ...options, count, tolerance, maxIterations },samples.V,onProgress);
  if (rust) {
    assessGrid(rust.states,options);
    return rust;
  }
  const { apply, precondition, constant, mask } = operators(options,samples);
  let X = initialBlock(N, count, constant, mask);
  if (X.length < count) throw new RangeError('too few accessible cells on this grid');
  let P = [];
  for (let iteration = 0; ; iteration++) {
    const HX = apply(X);
    const energies = X.map((x, i) => dot(x, HX[i]));
    const W = HX.map((image, i) => {
      const r = image.slice();
      add(r, -energies[i], X[i]);
      return r;
    });
    const residuals = W.map(r => Math.sqrt(dot(r,r)));
    const worst = Math.max(...residuals);
    if (!Number.isFinite(worst)) throw new RangeError('the solver encountered a non-finite value');
    onProgress({ iteration, worst, energies, residuals });
    if (iteration === maxIterations || worst <= tolerance) {
      const states = X.map((values, i) => {
        let peak = 0;
        for (const v of values) if (Math.abs(v) > Math.abs(peak)) peak = v;
        scale(values, Math.sign(peak)/(L/N)**1.5);
        return { id: i, values, energy: energies[i], residual: residuals[i] };
      });
      states.sort((a,b) => a.energy - b.energy);
      assessGrid(states,options);
      return { states, iteration, converged: worst <= tolerance, tolerance };
    }

    precondition(W);
    const basis = X.slice();
    for (let i = 0; i < count; i++) if (residuals[i] > tolerance*0.01) append(basis, W[i]);
    for (const p of P) append(basis, p);
    const images = HX.concat(apply(basis.slice(count)));
    const A = basis.map(() => new Float64Array(basis.length));
    for (let i = 0; i < basis.length; i++) for (let j = 0; j <= i; j++) {
      A[i][j] = A[j][i] = dot(basis[i], images[j]);
    }
    const lowest = diagonalise(A).slice(0, count);
    P = lowest.map(({ v }) => {
      const p = new Float64Array(N**3);
      for (let j = count; j < basis.length; j++) add(p, v[j], basis[j]);
      return p;
    });
    X = lowest.map(({ v }, i) => {
      const x = P[i].slice();
      for (let j = 0; j < count; j++) add(x, v[j], basis[j]);
      return x;
    });
  }
}

export function superpose(states, coefficients, dv) {
  const real = new Float64Array(states[0].values.length), imaginary = new Float64Array(real.length);
  let weight = 0;
  states.forEach(({ values }, i) => {
    const { amplitude, phase } = coefficients[i];
    weight += amplitude*amplitude;
    add(real, amplitude*Math.cos(phase), values);
    add(imaginary, amplitude*Math.sin(phase), values);
  });
  if (!(weight > 0 && Number.isFinite(weight))) throw new RangeError('select at least one state');
  renormalize(real, imaginary, dv);
  return { real, imaginary };
}
