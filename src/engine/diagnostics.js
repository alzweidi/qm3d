import { writeModel, MODEL_SIZE } from './fields.js';
import { activeEngine } from './runtime.js';

// scratch belongs to one module instance. return fresh views after every
// call since the allocator and the transforms can both grow wasm memory.
let owner, ptr, capacity = 0;
function workspace(wasm, count) {
  if (!ptr || owner !== wasm || capacity !== count) {
    if (ptr) owner.release(ptr, capacity);
    ptr = wasm.alloc(count);
    if (!ptr) throw new Error('could not allocate measurement buffers');
    capacity = count;
    owner = wasm;
  }
  return new Float64Array(wasm.memory.buffer, ptr, count);
}

function putWave(input, real, imaginary, size) {
  if (real.length !== size || imaginary.length !== size) throw new RangeError('invalid wave grid');
  input.set(real);
  input.set(imaginary, size);
}

function grid(n) {
  return n >= 2 && n <= 64 && Number.isInteger(n) && !(n & (n-1)) && activeEngine();
}

export function measure(n, length, mass, real, imaginary, potential) {
  const wasm = grid(n);
  if (!wasm?.observables || n < 4) return;
  const size = n**3, count = (potential ? 3 : 2)*size;
  const input = workspace(wasm, count);
  putWave(input, real, imaginary, size);
  if (potential) {
    if (potential.length !== size) throw new RangeError('invalid potential grid');
    input.set(potential, 2*size);
  }
  const code = wasm.observables(n, length, mass, ptr, capacity);
  if (code === 1) return null;
  if (code !== 0) throw new RangeError('invalid measurement');
  const data = new Float64Array(wasm.memory.buffer, ptr, 17);
  const [probability, kinetic, energyV, energy, highK] = data;
  return {
    probability, kinetic, potential: energyV, energy, highK,
    position: Array.from(data.subarray(5,8)), momentum: Array.from(data.subarray(8,11)),
    sigmaX: Array.from(data.subarray(11,14)), sigmaP: Array.from(data.subarray(14)),
  };
}

export function current(n, length, real, imaginary, jx, jy, jz, mass = 1, mask, box = false) {
  const wasm = grid(n);
  if (!wasm?.probability_current) return false;
  const size = n**3, count = (mask ? 6 : 5)*size;
  const input = workspace(wasm, count);
  putWave(input, real, imaginary, size);
  if (mask) {
    if (mask.length !== size) throw new RangeError('invalid wall mask');
    input.set(mask, 5*size);
  }
  const code = wasm.probability_current(n, length, mass, ptr, capacity, mask ? (box ? 1 : 2) : 0);
  if (code !== 0) throw new RangeError('invalid current grid');
  const data = new Float64Array(wasm.memory.buffer, ptr, count);
  jx.set(data.subarray(2*size, 3*size));
  jy.set(data.subarray(3*size, 4*size));
  jz.set(data.subarray(4*size, 5*size));
  return true;
}

export function diffractionScreen(resolution, separation, phase, contrast) {
  const wasm = activeEngine();
  if (!wasm?.screen_diffraction || resolution % 2 || resolution > 256 || separation < 1 || separation > 10) return;
  const count = resolution*resolution/2;
  workspace(wasm, count);
  if (wasm.screen_diffraction(resolution, separation, phase, contrast, ptr, count)) {
    throw new RangeError('invalid diffraction screen');
  }
  return new Float64Array(wasm.memory.buffer, ptr, count).slice();
}

export function positionPixels(n, real, imaginary, horizontal, vertical, axis, slice, resolution) {
  const wasm = grid(n);
  if (!wasm?.screen_position) return;
  const size = n**3, count = 2*size + resolution**2;
  const input = workspace(wasm, count);
  putWave(input, real, imaginary, size);
  const axes = [horizontal, vertical, axis].map(a=>'xyz'.indexOf(a));
  if (wasm.screen_position(n, ...axes, slice ?? -1, resolution, ptr, count)) {
    throw new RangeError('invalid wave');
  }
  return new Float64Array(wasm.memory.buffer, ptr+16*size, resolution**2).slice();
}

export function fireBatch({ cumulative, columns }, run, efficiency, shots) {
  const wasm = activeEngine();
  if (!wasm?.screen_fire || shots > 1e6 || shots < 0 || !Number.isInteger(shots) || cumulative.length > 65536) return;
  if (run.counts.length !== cumulative.length || run.marginal.length !== columns) throw new RangeError('invalid detector run');
  const pixels = cumulative.length, count = pixels*2 + columns + 3;
  const input = workspace(wasm, count);
  input.set(cumulative);
  input.set(run.counts, pixels);
  input.set(run.marginal, 2*pixels);
  if (wasm.screen_fire(columns, pixels, run.state, efficiency, shots, ptr, count)) {
    throw new RangeError('invalid detector run');
  }
  const out = new Float64Array(wasm.memory.buffer, ptr, count);
  const [state, hits, latest] = out.subarray(-3);
  return {
    ...run, state, hits: run.hits + hits, latest, trials: run.trials + shots,
    counts: out.slice(pixels, 2*pixels), marginal: out.slice(2*pixels, -3),
  };
}

function copyCells(data, n) {
  let i = 4*n**3 + 3;
  return Array.from({ length:n }, () => ({
    up:data[i++], down:data[i++], re:data[i++], im:data[i++],
  }));
}

function putBranches(data, up, down) {
  const size = up.real.length;
  if (up.imaginary.length !== size || down.real.length !== size || down.imaginary.length !== size) {
    throw new RangeError('inconsistent spin branches');
  }
  data.set(up.real);
  data.set(up.imaginary, size);
  data.set(down.real, 2*size);
  data.set(down.imaginary, 3*size);
}

export function spinPulse({ N:n, L, real, imaginary, model }, shift, steps) {
  const wasm = grid(n);
  if (!wasm?.spin_pulse) return;
  const size = n**3, count = 4*size + 3 + 4*n;
  const input = workspace(wasm, count);
  putWave(input, real, imaginary, size);
  if (wasm.spin_pulse(n, L, shift, !!model?.hardWall, !!steps, ptr, count)) {
    throw new Error('too little probability remains. prepare a new wave.');
  }
  const data = new Float64Array(wasm.memory.buffer, ptr, count);
  const branch = i => ({ real:data.slice(i,i+size), imaginary:data.slice(i+size,i+2*size) });
  return {
    up:branch(0), down:branch(2*size), initial:data[4*size],
    limit:{ up:data[4*size+1], down:data[4*size+2] },
    cells:steps ? null : copyCells(data,n),
  };
}

export function spinLayers(n, dx, up, down) {
  const wasm = grid(n);
  if (!wasm?.spin_layers) return;
  if (up.real.length !== n**3) throw new RangeError('invalid spin grid');
  const count = 4*n**3 + 3 + 4*n;
  putBranches(workspace(wasm,count), up, down);
  if (wasm.spin_layers(n, dx, ptr, count)) throw new RangeError('invalid spin profiles');
  return copyCells(new Float64Array(wasm.memory.buffer, ptr, count), n);
}

export function spinProject(dx, up, down, a, b, c, d) {
  const wasm = activeEngine();
  const size = up.real.length;
  if (!wasm?.spin_project || size > 64**3) return;
  putBranches(workspace(wasm,4*size), up, down);
  if (wasm.spin_project(dx, a, b, c, d, ptr, 4*size)) throw new Error('unable to normalise the selected wave');
  const data = new Float64Array(wasm.memory.buffer, ptr, 2*size);
  return { real:data.slice(0,size), imaginary:data.slice(size) };
}

export function slitMeasure(real, imaginary, coord, model) {
  const n = coord.length, wasm = grid(n);
  if (!wasm?.slit_measure) return;
  const count = MODEL_SIZE+n+2*n**3;
  const input = workspace(wasm,count);
  if (!writeModel(input, model)) return;
  input.set(coord,MODEL_SIZE);
  putWave(input.subarray(MODEL_SIZE+n),real,imaginary,n**3);
  const code = wasm.slit_measure(n,ptr,count);
  if (code < 0) throw new RangeError('invalid slit measurement');
  const data = new Float64Array(wasm.memory.buffer,ptr,3+n);
  return {
    beyond:data[0], inside:data[1], screen:code ? null : data[2],
    values:code ? null : Array.from(data.subarray(3)),
  };
}
