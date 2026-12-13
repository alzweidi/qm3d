import { initialConditions, modelAtTime } from './wave.js';
import { MAX_TIME } from './clock.js';
import { potentialModels } from '../physics/potentials.js';
import { compilePotential } from '../physics/expression.js';
import { calculateNorm } from '../physics/quantum.js';

export const fileLimit = 16 * 64 ** 3 + 16384;
export const examples = ['trefoil', 'linked', 'vortex', 'orbital', 'collision', 'gaussian'];

function check(valid, name) {
  if (!valid) throw new Error('invalid ' + name + ' in experiment');
}
function number(x, a, b, name) {
  check(Number.isFinite(x) && x >= a && x <= b, name);
  return x;
}
function vector(values, lo, hi, name) {
  check(Array.isArray(values) && values.length === 3, name);
  return values.map(v => number(v, lo, hi, name));
}

export function validateModel(model, L) {
  const { id, params, source } = model ?? {};
  const centre = vector(model?.centre, -L / 2, L / 2, 'centre');
  if (model?.hardWall !== undefined)
    check(model.hardWall === true && (id === 'free' || id === 'doubleSlit'), 'hard wall');
  if (id === 'custom') {
    check(typeof source === 'string' && source.length <= 256, 'formula');
    return { id, centre, params: {}, source, dynamic: compilePotential(source).timeDependent };
  }
  const def = potentialModels.find(p => p.id === id);
  check(def && params && typeof params === 'object', 'potential');
  const checked = {};
  for (const { key, min, max, options } of def.params) {
    const v = params[key];
    if (options) check(options.includes(v), key);
    else number(v, min, max, key);
    checked[key] = v;
  }
  if (model.hardWall && id === 'doubleSlit') check(checked.height > 0, 'wall mask');
  return { id, params: checked, centre, ...(model.hardWall && { hardWall: true }) };
}

function validate(meta) {
  // v1 readers must reject a hard boundary instead of silently evolving
  // the saved wave with their periodic Fourier Hamiltonian.
  check(meta?.version === (meta?.model?.hardWall ? 2 : 1), 'version');
  const { N, L, dtScale } = meta;
  const out = {};
  for (const [key, choices] of Object.entries({
    N: [32, 64], order: [2, 4], axis: ['x', 'y', 'z'], mode: ['slice', 'volume', 'current', 'surface', 'points', 'vortices'],
    initialWave: examples, stepsPerFrame: [1, 2, 3, 4], rate: [0, 0.01, 0.05, 0.1, 0.25, 0.5, 1, 2],
  })) {
    check(choices.includes(meta[key]), key);
    out[key] = meta[key];
  }
  for (const [key, [min, max]] of Object.entries({
    L: [4, 16], mass: [0.25, 5], dtScale: [0.001, 0.15], absorbFrac: [0, 0.3], absorbStrength: [0, 8],
    phase: [-180, 180], sigma: [0.15, 2], amp: [0.1, 3], densityScale: [0.4, 2], unitLength: [0.001, 1000],
    time: [0, MAX_TIME], remaining: [0, 224], fraction: [0.01, 0.95], section: [-0.5, 0.5],
  })) out[key] = number(meta[key], min, max, key);
  for (const a of 'xyz') {
    out[a + '0'] = number(meta[a + '0'], -L / 2, L / 2, 'packet centre');
    const limit = 0.9 * Math.PI / (L / N) + 1e-10;
    out['k0' + a] = number(meta['k0' + a], -limit, limit, 'wave vector');
  }
  for (const key of ['absorbing', 'current', 'contours', 'grid', 'showPhase']) {
    check(typeof meta[key] === 'boolean', key);
    out[key] = meta[key];
  }
  const { axis, offset, flip } = meta.clip ?? {};
  check(['off', 'x', 'y', 'z'].includes(axis) && typeof flip === 'boolean', 'clip');
  out.clip = { axis, flip, offset: number(offset, -0.5, 0.5, 'cut') };
  out.widths = meta.widths === null ? null : vector(meta.widths, 0.15, 2, 'packet widths');
  out.camera = vector(meta.camera, -1e6, 1e6, 'camera');
  out.target = vector(meta.target, -1e6, 1e6, 'target');
  check(Math.hypot(...out.camera.map((v, i) => v - out.target[i])) > 0, 'view');
  check(meta.wave === null || (typeof meta.wave === 'string' && meta.wave.length > 0 && meta.wave.length <= 48), 'wave');
  out.wave = meta.wave;
  // Optional in older v1 files. Both belong to the evolved wave, never
  // to a fresh preparation made from a shared setup link.
  if (meta.initialPeak !== undefined)
    out.initialPeak = number(meta.initialPeak, 0, 1.001 * (N / L) ** 3, 'initial peak');
  if (meta.beamChanged !== undefined) {
    check(typeof meta.beamChanged === 'boolean' && (!meta.beamChanged || out.wave === 'beam'), 'beam history');
    out.beamChanged = meta.beamChanged;
  }
  out.model = validateModel(meta.model, L);
  check(Number.isInteger(out.remaining) && (!out.remaining || out.model.id === 'doubleSlit'), 'flight');
  out.dt = dtScale * (L / N) * (L / N);
  return out;
}

// Versioned little-endian binary. Checksum covers the metadata and both
// planes so that an interrupted write cannot silently change an experiment.
const magic = 0x44334d51; // QM3D
function checksum(bytes) {
  let hash = 2166136261;
  for (const byte of bytes) hash = Math.imul(hash ^ byte, 16777619);
  return hash >>> 0;
}
// A successful save must also be readable. Validate before writing any bytes,
// including the potential at the saved instant and hard-wall exclusions.
function checkWave(config, real, imaginary) {
  const probability = calculateNorm(real, imaginary, (config.L / config.N) ** 3);
  check(Number.isFinite(probability) && probability <= 1.001 && (config.wave !== null || probability === 0), 'probability');
  const field = modelAtTime(config);
  if (config.model.hardWall)
    check(!field.some((v, i) => v && (real[i] || imaginary[i])), 'wave inside wall');
}

export function encodeState({ real, imaginary, ...settings }) {
  const meta = { ...settings, version: settings.model?.hardWall ? 2 : 1 };
  const config = validate(meta);
  const { N } = config;
  check(real.length === N ** 3 && imaginary.length === real.length, 'wave size');
  checkWave(config, real, imaginary);
  const header = new TextEncoder().encode(JSON.stringify(meta));
  check(header.length < 16384, 'header');
  const buffer = new ArrayBuffer(12 + header.length + 16 * real.length);
  check(buffer.byteLength <= fileLimit, 'file size');
  const data = new DataView(buffer);
  data.setUint32(0, magic, true);
  data.setUint32(4, header.length, true);
  new Uint8Array(buffer, 12).set(header);
  let offset = 12 + header.length;
  for (const plane of [real, imaginary]) {
    for (let i = 0; i < plane.length; i++, offset += 8) data.setFloat64(offset, plane[i], true);
  }
  data.setUint32(8, checksum(new Uint8Array(buffer, 12)), true);
  return buffer;
}

export function decodeState(buffer) {
  check(buffer.byteLength >= 12 && buffer.byteLength <= fileLimit, 'file size');
  const data = new DataView(buffer), length = data.getUint32(4, true);
  check(data.getUint32(0, true) === magic && length < 16384 && length + 12 <= buffer.byteLength, 'header');
  check(data.getUint32(8, true) === checksum(new Uint8Array(buffer, 12)), 'checksum');
  const config = validate(JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 12, length))));
  const size = config.N ** 3;
  let offset = 12 + length;
  check(offset + 16 * size === buffer.byteLength, 'wave size');
  for (const key of ['real', 'imaginary']) {
    const values = config[key] = new Float64Array(size);
    for (let i = 0; i < size; i++, offset += 8) values[i] = data.getFloat64(offset, true);
  }
  checkWave(config, config.real, config.imaginary);
  return config;
}

export function setupHash(snapshot) {
  const { real, imaginary, ...config } = snapshot;
  if (!real || !imaginary || !examples.includes(config.wave) || config.model.hardWall) return null;
  if (config.model.id === 'custom') {
    // A valid driven field can still be singular at the restart instant.
    try { modelAtTime({ ...config, time: 0 }); } catch { return null; }
  }
  delete config.initialPeak;
  delete config.beamChanged;
  return '#setup=' + encodeURIComponent(JSON.stringify({ ...config, version: 1, time: 0, remaining: 0 }));
}
export function sharedSetup(hash) {
  check(hash.startsWith('#setup=') && hash.length < 10000, 'link');
  const config = validate(JSON.parse(decodeURIComponent(hash.slice(7))));
  check(examples.includes(config.wave) && !config.time && !config.remaining && !config.model.hardWall, 'starting wave');
  delete config.initialPeak;
  delete config.beamChanged;
  modelAtTime(config);
  return { ...config, ...initialConditions(config) };
}

// SI conversion using the CODATA electron mass and exact SI h and e.
// https://physics.nist.gov/cuu/Constants/Table/allascii.txt
export function units(nm) {
  const m = 9.1093837139e-31, hbar = 6.62607015e-34 / (2 * Math.PI);
  const length = nm * 1e-9, seconds = m * length ** 2 / hbar;
  return { length: nm, time: seconds * 1e15, energy: hbar / seconds / 1.602176634e-19, momentum: hbar / length };
}
