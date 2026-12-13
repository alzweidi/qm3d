import { withBatches } from '../engine/simulation.js';
import { injectPacket, samplePotential } from '../engine/fields.js';
import { periodicStep } from '../engine/periodic.js';
import { compilePotential } from './expression.js';
import { buildPotential } from './potentials.js';
import { hardEvolution } from './walls.js';
import {
  createKSpaceArrays, createAbsorbingBoundary, buildKineticExponentials,
  buildPotentialExponentials, addPacket3D, calculateNorm, renormalize,
} from './quantum.js';

// reject invalid cell-centre samples before they reach a phase factor or the live wave
function sampleField(target, coord, field, t) {
  let i = 0;
  for (const z of coord) for (const y of coord) for (const x of coord) {
    const value = field(x, y, z, t);
    if (!Number.isFinite(value) || Math.abs(value) > 1e6) {
      throw new RangeError(`invalid V at (${x.toFixed(2)}, ${y.toFixed(2)}, ${z.toFixed(2)}), t = ${t.toPrecision(5)}. use finite values within ±10⁶.`);
    }
    target[i++] = value;
  }
}

// each propagator owns its scratch space. changing H, the absorber or Δt keeps ψ and t.
export function createEvolution(coord, L, {
  dt, mass = 1, model = { id: 'free' }, width = 0, strength = 0, order = 2,
}) {
  const n = coord.length, size = n**3;
  if (!Number.isFinite(dt) || dt === 0) throw new RangeError('choose a non-zero finite time step');
  if (!Number.isFinite(width) || width < 0 || !Number.isFinite(strength) || strength < 0) {
    throw new RangeError('absorber width and strength must be finite and non-negative');
  }
  const custom = model.id === 'custom' ? compilePotential(model.source) : null;
  const dynamic = !!custom?.timeDependent;
  const absorbing = width > 0 && strength > 0;
  if (absorbing && dt < 0) throw new RangeError('backward evolution would amplify the absorbing layer');
  if (order !== 2 && order !== 4) throw new RangeError('choose splitting order 2 or 4');
  if (order === 4 && (dynamic || absorbing || model.hardWall)) {
    throw new RangeError('fourth order requires a static field and periodic boundaries');
  }
  if (!Number.isFinite(mass) || mass <= 0) throw new RangeError('mass must be finite and positive');
  const settings = { dt, mass, model, width, strength, order };
  if (model.hardWall) return withBatches(hardEvolution(coord, L, model, mass, dt, width, strength), coord, L, settings);
  const V = new Float64Array(size);
  if (!custom) buildPotential(V, coord, model.id, model.params, mass, model.centre);
  else if (!dynamic && !samplePotential(V, coord, model, mass)) sampleField(V, coord, custom, 0);

  let cap, stages;
  const k = createKSpaceArrays(n, L);
  const re = new Float64Array(n), im = new Float64Array(n);
  function operators(h) {
    const kinetic = new Float64Array(2*size);
    const potential = new Float64Array(2*size);
    buildKineticExponentials(kinetic, k, n, h, mass);
    if (!dynamic) buildPotentialExponentials(potential, V, cap, h, strength);
    return { kinetic, potential };
  }

  // symmetric fourth-order split S(a h) S((1−2a) h) S(a h).
  // the negative middle step would turn absorption into gain.
  const a = 1 / (2 - Math.cbrt(2));

  const work = dynamic ? new Float64Array(size) : null;
  let sampledAt;
  function endpoint(t, values = work) {
    V.set(values);
    sampledAt = t;
  }
  function sample(t) {
    if (dynamic && sampledAt !== t) {
      if (!samplePotential(work, coord, model, mass, t)) sampleField(work, coord, custom, t);
      endpoint(t);
    }
    return V;
  }

  function step(real, imaginary, t, firstStep) {
    if (!stages) {
      cap = absorbing ? createAbsorbingBoundary(n, width) : null;
      const first = operators(order === 4 ? a * dt : dt);
      stages = order === 4 ? [first, operators((1 - 2*a) * dt), first] : [first];
    }
    if (dynamic) {
      if (firstStep && sampledAt !== t) sampleField(work, coord, custom, t);
      // both half-steps use the midpoint. keep the endpoint private until the batch succeeds.
      sampleField(work, coord, custom, t + dt / 2);
      buildPotentialExponentials(stages[0].potential, work, cap, dt, strength);
      sampleField(work, coord, custom, t + dt);
    }
    for (const { kinetic, potential } of stages) {
      periodicStep(real, imaginary, potential, kinetic, n, re, im, !dynamic);
    }
    return t + dt;
  }
  return withBatches({ sample, step, dynamic }, coord, L, settings, endpoint);
}

// σ is the standard deviation of the untruncated |ψ|². normalise the packet
// before applying its coefficient so changing its widths preserves its weight.
export function injectGaussian(real, imaginary, coord, L, { centre, widths, k, amplitude, phase }, blocked) {
  const result = injectPacket(real, imaginary, coord, L, { centre, widths, k, amplitude, phase }, blocked);
  if (result !== undefined) return result;
  const n = coord.length, dv = (L/n)**3;
  const a = new Float64Array(n**3), b = new Float64Array(n**3);
  const scratch = Array.from({ length: 6 }, () => new Float64Array(n));
  addPacket3D(a, b, coord, n, ...centre, ...widths.map(s => Math.SQRT2 * s), ...k, 1, ...scratch);
  if (blocked) {
    for (let i = 0; i < a.length; i++) if (blocked[i]) a[i] = b[i] = 0;
    if (calculateNorm(a, b, dv) < 1e-24) return false;
  }
  renormalize(a, b, dv);
  const c = amplitude * Math.cos(phase), s = amplitude * Math.sin(phase);
  for (let i = 0; i < a.length; i++) {
    const r = a[i], j = b[i];
    a[i] = real[i] + c*r - s*j;
    b[i] = imaginary[i] + c*j + s*r;
  }
  // exact cancellation leaves nothing to normalise. keep the old wave.
  if (!(calculateNorm(a, b, dv) > 1e-24)) return false;
  renormalize(a, b, dv);
  real.set(a);
  imaginary.set(b);
  return true;
}
