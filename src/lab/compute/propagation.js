import { createCoordinateArray } from '../../physics/quantum.js';
import { compilePotential } from '../../physics/expression.js';
import { createPotentialFunction } from '../../physics/potentials.js';
import { createEvolution } from '../../physics/evolution.js';
import { checkedTime } from '../clock.js';

export const grids = [32, 64, 128, 256];
export const free = { id: 'free', centre: [0, 0, 0], params: {} };
export const maxSteps = n => grids.includes(n) ? 256 : 0;

// A refinement can change the potential samples while preserving the
// integrator's physical step. The reference spacing affects Δt only.
export function stepSize({ L, N, dtScale, stepGrid = N }) {
  if (stepGrid !== N && !(N >= 128 && (stepGrid === 32 || stepGrid === 64)))
    throw new Error('choose the simulator grid or the current grid for the time step');
  return dtScale * (L / stepGrid) * (L / stepGrid);
}

export function runSettings(snapshot, source, choice, grid, dtScale) {
  const { N, L, mass, time, model, real, imaginary, order, absorbing, absorbFrac, absorbStrength } = snapshot;
  if (source === 'live') return {
    source, N, L, mass, model, time, real, imaginary, dtScale: snapshot.dtScale,
    order, absorbing, absorbFrac, absorbStrength,
  };
  return {
    source, N: grid, L, mass, model: source === 'benchmark' || choice === 'free' ? free : model,
    time: 0, dtScale, order: 2, absorbing: false,
  };
}

export function solver({ N, model, order = 2, absorbing, absorbFrac, absorbStrength }) {
  const dynamic = model.id === 'custom' && compilePotential(model.source).timeDependent;
  const width = absorbing && absorbFrac * N > 0.5 && absorbStrength > 0 ? absorbFrac : 0;
  const effective = dynamic || width || model.hardWall ? 2 : order;
  return { dynamic, width, order: effective, gpu: !model.hardWall && effective === 2 };
}

function packetSettings(L) {
  // The worker uses kx. The simulator uses k(x − x₀) + φ, with φ in degrees.
  return { x0: -L / 6, y0: 0, z0: 0, k0x: 8 * Math.PI / L, k0y: 0, k0z: 0,
    sigma: L / 14, widths: null, amp: 1, phase: 120 };
}

export function resultPatch({ source, N, L, model, mass, dtScale }, { real, imaginary, time }) {
  const patch = { real, imaginary, time, continuation: source === 'live' };
  if (patch.continuation) return patch;
  return {
    ...patch, N, L, model, mass, dtScale, absorbing: false, order: 2,
    ...(source === 'packet' ? packetSettings(L) : {}),
    wave: source === 'benchmark' ? 'two modes' : 'packet',
    mode: 'slice', axis: 'z', section: 0.5 / N, face: true,
  };
}

// Regression limits for this discrete solver. These do not bound splitting
// error, the effect of the boundary or the error in a continuum observable.
export function tolerance(job, gpu) {
  if (!gpu) return 1e-9;
  const cycles = job.model.id === 'free' && !solver(job).width ? 1 : job.steps;
  return Math.max(5e-6, cycles * 1e-6);
}

export function comparePrecision(result, reference) {
  const { real, imaginary } = result;
  if (!real || !imaginary || real.length !== reference.real?.length || imaginary.length !== reference.imaginary?.length ||
      result.time !== reference.time) throw new Error('incompatible reference wave');
  let norm = 0, error = 0;
  for (let i = 0; i < real.length; i++) {
    norm += reference.real[i] ** 2 + reference.imaginary[i] ** 2;
    error += (real[i] - reference.real[i]) ** 2 + (imaginary[i] - reference.imaginary[i]) ** 2;
  }
  // Uniform cell volumes cancel. Keep global phase and compare surviving
  // amplitudes without renormalising either state, even with an absorber.
  return Math.sqrt(error / norm);
}

export function unstableResult(result, width) {
  const limit = result.tolerance ?? 1e-9;
  const change = (result.probability - result.initial) / result.initial;
  return !Number.isFinite(change) || !(result.probability > 0) ||
    (width ? change : Math.abs(change)) > limit ||
    [result.error, result.cpuError].some(v => v != null && (!Number.isFinite(v) || v > limit));
}

// At 256³ the wave and any potential kick require separate 128 MiB
// bindings. Check the per-binding limits, gate on known hardware and
// memory, and still handle allocation failures at run time.
export function capabilities(adapter, { deviceMemory, hardwareConcurrency }) {
  const limits = adapter?.limits;
  const software = !!adapter?.info?.isFallbackAdapter;
  const big = deviceMemory >= 8 && hardwareConcurrency >= 8 && adapter?.info?.isFallbackAdapter === false;
  const gpu = grids.filter(n => limits && (n < 256 || big) &&
    (n <= 64 || !deviceMemory || deviceMemory >= 4) &&
    limits.maxStorageBufferBindingSize >= 8 * n ** 3 && limits.maxBufferSize >= 8 * n ** 3 &&
    limits.maxStorageBuffersPerShaderStage >= 3 &&
    limits.maxComputeWorkgroupSizeX >= n && limits.maxComputeInvocationsPerWorkgroup >= n &&
    limits.maxComputeWorkgroupStorageSize >= n * 8 && limits.maxComputeWorkgroupsPerDimension >= n);
  const cpu = grids.filter(n => n <= 64 || (n === 128 && deviceMemory >= 4 && hardwareConcurrency >= 4));
  return { gpu, cpu, software };
}

export function validateJob(job) {
  const { N, L, mass, dtScale, steps, source, real, imaginary, model, time } = job;
  if (!grids.includes(N) || !Number.isInteger(steps) || steps < 1 || steps > maxSteps(N) ||
    !Number.isFinite(mass) || mass <= 0 || !(L >= 4 && L <= 16) ||
    !(dtScale >= 0.001 && dtScale <= 0.15) || !Number.isFinite(time)) throw new Error('invalid run settings');
  if (N === 256 && job.allowLarge !== true) throw new Error('confirm the 256³ memory budget first');
  if (model.hardWall && source !== 'live') throw new Error('hard walls require the prepared simulator wave');
  if (!['live', 'packet', 'benchmark'].includes(source) ||
      (model.id !== 'free' && source === 'benchmark')) throw new Error('choose a supported field');
  if (![2, 4].includes(job.order ?? 2) || (source !== 'live' && (job.absorbing || job.order === 4)) ||
      (job.absorbing && (!(job.absorbFrac >= 0 && job.absorbFrac <= 0.3) ||
        !(job.absorbStrength >= 0 && job.absorbStrength <= 8)))) throw new Error('invalid integrator or absorbing layer');
  if (source === 'live' && (N > 64 || real?.length !== N ** 3 || imaginary?.length !== N ** 3)) {
    throw new Error('the live wave needs its original grid');
  }
  if (job.backend === 'gpu' && !solver(job).gpu) throw new Error('hard walls and fourth order require the cpu');
  if (N === 256 && job.backend === 'cpu') throw new Error('grid exceeds the cpu memory budget');
  const dt = stepSize(job);
  // Match both workers' repeated additions. Near the notebook limit,
  // time + steps * dt can round down even when the final clock exceeds it.
  let end = checkedTime(time);
  for (let i = 0; i < steps; i++) end += dt;
  checkedTime(end);
  return dt;
}

export function potentialField({ model, mass }) {
  if (model.id === 'free') return null;
  if (model.id !== 'custom') return createPotentialFunction(model.id, model.params, mass, model.centre);
  const field = compilePotential(model.source);
  return (x, y, z, t = 0) => {
    const v = field(x, y, z, t);
    if (!Number.isFinite(v) || Math.abs(v) > 1e6)
      throw new Error(`custom potential outside ±10⁶ at (${x}, ${y}, ${z}), t = ${t}`);
    return v;
  };
}

// Cell-centred coordinates, ħ = 1. For the benchmark,
// ψ = (1 + exp(i(k·r − Et))) / √(2L³), with k = (3,−2,1) 2π/L.
export function sourceWave(job, elapsed = 0) {
  const { N, L, source, mass } = job;
  const coord = createCoordinateArray(N, L);
  if (source === 'live') return (i, result) => {
    result[0] = job.real[i];
    result[1] = job.imaginary[i];
  };
  const k = 2 * Math.PI / L;
  if (source === 'benchmark') {
    const amplitude = 1 / Math.sqrt(2 * L ** 3);
    const phase = 7 * k ** 2 * elapsed / mass;
    return (i, result) => {
      const angle = k * (3 * coord[i % N] - 2 * coord[Math.floor(i / N) % N] + coord[Math.floor(i / (N * N))]) - phase;
      result[0] = amplitude * (1 + Math.cos(angle));
      result[1] = amplitude * Math.sin(angle);
    };
  }
  const { sigma, x0, k0x } = packetSettings(L);
  function factor(centre) {
    const values = coord.map(x => Math.exp(-(((x - centre) / sigma) ** 2) / 4));
    const norm = Math.sqrt(values.reduce((sum, v) => sum + v * v, 0) * L / N);
    return values.map(v => v / norm);
  }
  const x = factor(x0), radial = factor(0);
  const re = x.map((v, i) => v * Math.cos(k0x * coord[i]));
  const im = x.map((v, i) => v * Math.sin(k0x * coord[i]));
  return (i, result) => {
    const r = radial[Math.floor(i / N) % N] * radial[Math.floor(i / (N * N))];
    result[0] = re[i % N] * r;
    result[1] = im[i % N] * r;
  };
}

// Large results stay in the worker. Accumulate only diagnostics and one
// exact central slice, keeping full arrays exclusively on simulator grids.
export function collector(job, elapsed, reference) {
  const { N, L, source } = job;
  const count = N ** 3;
  const exact = source === 'benchmark' ? sourceWave(job, elapsed) : null;
  const pair = [0, 0];
  const slice = new Float32Array(N * N);
  const real = N <= 64 ? new Float64Array(count) : null;
  const imaginary = N <= 64 ? new Float64Array(count) : null;
  let weight = 0, error = 0, xMoment = 0, difference = 0, norm = 0;
  function sample(i, a, b) {
    const p = a * a + b * b;
    weight += p;
    xMoment += p * (i % N + 0.5 - N / 2);
    if (i >= count / 2 && i < count / 2 + N * N) slice[i - count / 2] = p;
    if (real) { real[i] = a; imaginary[i] = b; }
    if (reference) {
      const re = reference.real[i], im = reference.imaginary[i];
      difference += (a - re) ** 2 + (b - im) ** 2;
      norm += re * re + im * im;
    }
    if (exact) {
      exact(i, pair);
      error += (a - pair[0]) ** 2 + (b - pair[1]) ** 2;
    }
  }
  function finish(initial, time) {
    const dv = (L / N) ** 3;
    const probability = weight * dv;
    if (!Number.isFinite(probability) || !Number.isFinite(initial) || probability <= 0 || initial <= 0) {
      throw new Error('empty or non-finite wave. choose a fresh packet');
    }
    if (reference && (time !== reference.time || !(norm > 0) || !Number.isFinite(difference + norm)))
      throw new Error('invalid double-precision reference');
    return { slice, real, imaginary, initial, probability, elapsed, time, mean: xMoment * L / (weight * N),
      ...(reference && { cpuError: Math.sqrt(difference / norm) }),
      error: exact ? Math.sqrt(error * dv) : null };
  }
  return { sample, finish };
}

export function propagateCPU(job, progress) {
  const dt = validateJob(job);
  const { N, L, mass, model, steps } = job;
  if (N > 128) throw new Error('grid exceeds the cpu memory budget');
  const n = N ** 3;
  const real = new Float64Array(n), imaginary = new Float64Array(n);
  const make = sourceWave(job), pair = [0, 0];
  let initial = 0;
  for (let i = 0; i < n; i++) {
    make(i, pair);
    real[i] = pair[0];
    imaginary[i] = pair[1];
    initial += pair[0] ** 2 + pair[1] ** 2;
  }
  const { width, order } = solver(job);
  const engine = createEvolution(createCoordinateArray(N, L), L, {
    dt, mass, model, width, strength: job.absorbStrength, order,
  });
  let time = job.time;
  for (let i = 0; i < steps; i++) {
    time = engine.step(real, imaginary, time);
    progress(i + 1);
  }
  const result = collector(job, dt * steps);
  for (let i = 0; i < n; i++) result.sample(i, real[i], imaginary[i]);
  return result.finish(initial * (L / N) ** 3, time);
}
