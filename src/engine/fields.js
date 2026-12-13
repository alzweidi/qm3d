import { potentialModels } from '../physics/potentials.js';
import { activeEngine } from './runtime.js';

// model index, centre, up to six parameters, then 256 UTF-16 code units
export const MODEL_SIZE = 266;
const options = {
  axis: ['x', 'y', 'z'],
  axes: [null, 'x', 'y', 'xy', 'z', 'xz', 'yz', 'xyz'],
  openings: ['closed', 'negative', 'positive', 'both'],
};
const seeds = ['trefoil', 'linked', 'vortex', 'orbital', 'collision', 'gaussian'];
const workspaces = new WeakMap();

function triple(values) {
  return values?.length === 3 && Array.from(values).every(Number.isFinite);
}

export function writeModel(data, { id, params = {}, centre = [0, 0, 0], source }) {
  if (data.length < MODEL_SIZE || !triple(centre)) return false;
  data.fill(0, 0, MODEL_SIZE);
  data.set(centre, 1);
  if (id === 'custom') {
    if (typeof source !== 'string' || source.length > 256 || source.includes('\0')) return false;
    data[0] = potentialModels.length;
    for (let i = 0; i < source.length; ++i) data[10+i] = source.charCodeAt(i);
    return true;
  }
  const index = potentialModels.findIndex(model => model.id === id);
  if (index < 0 || params === null) return false;
  data[0] = index;
  const spec = potentialModels[index].params;
  for (let i = 0; i < spec.length; ++i) {
    const p = spec[i], value = params[p.key] ?? p.value;
    if (p.options) {
      if (!p.options.includes(value)) return false;
      data[4+i] = options[p.key].indexOf(value);
    } else {
      if (!Number.isFinite(value) || value < p.min || value > p.max) return false;
      data[4+i] = value;
    }
  }
  return true;
}

function workspace(engine, count) {
  const prior = workspaces.get(engine.memory);
  if (prior?.count === count) return prior.ptr;
  if (prior) {
    engine.release(prior.ptr, prior.count);
    workspaces.delete(engine.memory);
  }
  const ptr = engine.alloc(count);
  if (ptr) workspaces.set(engine.memory, { count, ptr });
  return ptr;
}

// undefined keeps the reference implementation and its detailed error messages available.
export function samplePotential(out, coord, model, mass, time = 0) {
  const engine = activeEngine(), n = coord.length, size = n**3;
  if (!engine?.sample_field || n < 2 || n > 128 || !Number.isFinite(mass) ||
    !Number.isFinite(time) || out.length !== size || !out.set) return;
  const count = n + MODEL_SIZE + size, ptr = workspace(engine, count);
  if (!ptr) return;
  const data = new Float64Array(engine.memory.buffer, ptr, count);
  data.set(coord);
  if (!writeModel(data.subarray(n), model)) return;
  if (engine.sample_field(n, mass, time, ptr, count) !== 0) return;
  out.set(new Float64Array(engine.memory.buffer, ptr + (n + MODEL_SIZE)*8, size));
  return true;
}

function prepare(kind, real, imaginary, coord, length, params, blocked) {
  const engine = activeEngine(), n = coord.length, size = n**3;
  if (!engine?.prepare_wave || n < 2 || n > 128 || kind < 0 || !Number.isFinite(length) ||
    real.length !== size || imaginary.length !== size || real === imaginary || !real.set || !imaginary.set ||
    (blocked && blocked.length !== size)) return;
  const count = n + 11 + (blocked ? 3 : 2)*size;
  const ptr = workspace(engine, count);
  if (!ptr) return;
  const data = new Float64Array(engine.memory.buffer, ptr, count), offset = n + 11;
  data.set(coord);
  if (params) data.set(params, n);
  if (kind === 6) {
    data.set(real, offset);
    data.set(imaginary, offset + size);
    if (blocked) data.set(blocked, offset + 2*size);
  }
  const status = engine.prepare_wave(kind, n, length, ptr, count);
  if (status === 1) return false;
  if (status !== 0) return;
  const result = new Float64Array(engine.memory.buffer, ptr, count);
  real.set(result.subarray(offset, offset + size));
  imaginary.set(result.subarray(offset + size, offset + 2*size));
  return kind === 7 ? { energy: result[n], retained: result[n+1] } : true;
}

export function seedInitial(kind, real, imaginary, coord, length) {
  return prepare(seeds.indexOf(kind), real, imaginary, coord, length);
}

export function injectPacket(real, imaginary, coord, length, packet, blocked) {
  const { centre, widths, k, amplitude, phase } = packet;
  if (![centre, widths, k].every(triple) || ![amplitude, phase].every(Number.isFinite)) return;
  return prepare(6, real, imaginary, coord, length, [...centre, ...widths, ...k, amplitude, phase], blocked);
}

export function oscillatorInitial(real, imaginary, coord, mass, model, numbers) {
  if (model?.id !== 'harmonic' || !triple(numbers)) return;
  const { centre = [0, 0, 0], params = {} } = model;
  if (!triple(centre) || params === null) return;
  const { omegaX = 1, omegaY = 1, omegaZ = 1 } = params;
  return prepare(7, real, imaginary, coord, mass, [...centre, omegaX, omegaY, omegaZ, ...numbers]);
}
