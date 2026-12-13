import { MODEL_SIZE, writeModel } from './fields.js';
import { activeEngine } from './runtime.js';

function boundary(model) {
  return !model.hardWall ? 0 : model.id === 'free' ? 1 : 2;
}

function allocate(engine, count) {
  const ptr = engine.alloc(count);
  if (!ptr) throw new RangeError('could not allocate solver buffers');
  return ptr;
}

// a call can grow wasm memory. never retain a view across a call or report.
function read(engine, ptr, count) {
  return new Float64Array(engine.memory.buffer, ptr, count);
}

export function rustPolynomial({ N, L, mass, model }, field, h) {
  const engine = activeEngine();
  if (!engine?.chebyshev || N > 64 || (N & (N-1))) return;
  const size = N**3, count = 3*size;
  return ({ real, imaginary }) => {
    if (real.length !== size || imaginary.length !== size || field.length !== size) {
      throw new RangeError('wrong wave or potential length');
    }
    const ptr = allocate(engine,count);
    try {
      const data = read(engine,ptr,count);
      data.set(real);
      data.set(imaginary,size);
      data.set(field,2*size);
      if (engine.chebyshev(N,L,mass,boundary(model),h,ptr,count)) {
        throw new RangeError('invalid wave or chebyshev interval');
      }
      const output = read(engine,ptr,2*size);
      real.set(output.subarray(0,size));
      imaginary.set(output.subarray(size));
    } finally {
      engine.release(ptr,count);
    }
  };
}

export function rustSpectrum({ N, L, mass, model, count, tolerance, maxIterations }, field, report) {
  const engine = activeEngine();
  if (!engine?.spectrum_begin || maxIterations > 0xffffffff) return;
  const size = N**3, ptr = allocate(engine,size);
  try {
    read(engine,ptr,size).set(field);
    const status = engine.spectrum_begin(N,L,mass,boundary(model),count,tolerance,maxIterations,ptr,size);
    if (status === -3) throw new RangeError('too few accessible cells on this grid');
    if (status) throw new RangeError('invalid spectrum grid, mass or potential');
    for (let iteration=0; iteration<=maxIterations; iteration++) {
      const done = engine.spectrum_step(ptr,size);
      if (done < 0) throw new RangeError('the solver encountered a non-finite value or failed to diagonalise');
      const summary = read(engine,ptr,2*count);
      const energies = Array.from(summary.subarray(0,count));
      const residuals = Array.from(summary.subarray(count));
      const worst = Math.max(...residuals);
      report({ iteration, worst, energies, residuals });
      if (!done) continue;
      const states = energies.map((energy,id) => {
        if (engine.spectrum_state(ptr,size,id)) throw new RangeError('could not read the requested mode');
        return { id, energy, residual:residuals[id], values:read(engine,ptr,size).slice() };
      });
      states.sort((a,b) => a.energy-b.energy);
      return { states, iteration, converged:worst<=tolerance, tolerance };
    }
    throw new RangeError('eigensolver exceeded iteration limit');
  } finally {
    engine.spectrum_end(ptr);
    engine.release(ptr,size);
  }
}

export function rustAdaptive(snapshot, config, { steps, tolerance, maxAttempts }, report) {
  const engine = activeEngine();
  const { N, L, mass = 1, dt, time, model, real, imaginary } = snapshot;
  const { order, width, strength = 0 } = config;
  // a wasm integer argument would truncate a fractional order or wrap a large one
  if (order !== 2 && order !== 4) throw new RangeError('choose splitting order 2 or 4');
  if (!engine?.adaptive_begin || N > 64 || steps > 0xffffffff ||
      !Number.isInteger(maxAttempts) || maxAttempts < 0 || maxAttempts > 0xffffffff) return;
  const size = N**3, count = MODEL_SIZE + 2*size;
  const ptr = allocate(engine,count);
  try {
    const data = read(engine,ptr,count);
    if (!writeModel(data,model)) return;
    data.set(real,MODEL_SIZE);
    data.set(imaginary,MODEL_SIZE+size);
    const status = engine.adaptive_begin(N,L,mass,dt,order,width,width ? strength : 0,Number(!!model.hardWall),
      time,steps,tolerance,maxAttempts,ptr,count);
    // use the reference path for unsupported parameters or detailed input errors
    if (status) return;
    const trials = [];
    for (;;) {
      const done = engine.adaptive_step(ptr,count);
      const summary = read(engine,ptr,MODEL_SIZE);
      if (done === -2) throw new RangeError(String.fromCodePoint(...summary.subarray(0,summary.indexOf(0))));
      if (done < 0) throw new RangeError('adaptive session is no longer available');
      const [progress,h,error,accepted,doubled,checked,uneven,suspect,rejected,peak,minStep,maxStep] = summary;
      trials.push({ h, error, accepted:!!accepted, doubled, checked, uneven });
      report({ progress, stage:`${trials.length-rejected} accepted · ${rejected} rejected` });
      if (done) {
        const output = read(engine,ptr,count);
        return {
          real:output.slice(MODEL_SIZE,MODEL_SIZE+size), imaginary:output.slice(MODEL_SIZE+size),
          time:time+steps*dt, order, minStep, maxStep, peak, tolerance, trials, rejected, suspect:!!suspect,
        };
      }
    }
  } finally {
    engine.adaptive_end(ptr);
    engine.release(ptr,count);
  }
}

export function rustTransfer({ real, imaginary }, from, to) {
  const engine = activeEngine();
  if (!engine?.resample) return;
  const size = from**3, count = 2*(size+to**3);
  if (real.length !== size || imaginary.length !== size) throw new RangeError('wrong source grid size');
  const ptr = allocate(engine,count);
  try {
    const input = read(engine,ptr,2*size);
    input.set(real);
    input.set(imaginary,size);
    if (engine.resample(from,to,ptr,count)) throw new RangeError('invalid source wave or grid transfer');
    const output = read(engine,ptr,count);
    return { real:output.slice(2*size,2*size+to**3), imaginary:output.slice(2*size+to**3) };
  } finally {
    engine.release(ptr,count);
  }
}

export function rustAction({ N, L, mass, model }, field, real, imaginary, re, im) {
  const engine = activeEngine();
  if (!engine?.apply_hamiltonian || N > 64 || (N & (N-1))) return false;
  const size = N**3, count = 5*size;
  if (![field,real,imaginary,re,im].every(x => x.length===size)) throw new RangeError('wrong wave length');
  const ptr = allocate(engine,count);
  try {
    const data = read(engine,ptr,3*size);
    data.set(real);
    data.set(imaginary,size);
    data.set(field,2*size);
    if (engine.apply_hamiltonian(N,L,mass,boundary(model),ptr,count)) {
      throw new RangeError('invalid wave or hamiltonian');
    }
    const out = read(engine,ptr,count);
    re.set(out.subarray(3*size,4*size));
    im.set(out.subarray(4*size));
    return true;
  } finally {
    engine.release(ptr,count);
  }
}

export function rustEnergy({ N, L, mass, model }, field, real, imaginary) {
  const engine = activeEngine();
  if (!engine?.hamiltonian_energy || N > 64 || (N & (N-1))) return;
  const size = N**3, count = 3*size;
  if (field.length!==size || real.length!==size || imaginary.length!==size) throw new RangeError('wrong wave length');
  const ptr = allocate(engine,count);
  try {
    const data = read(engine,ptr,count);
    data.set(real);
    data.set(imaginary,size);
    data.set(field,2*size);
    if (engine.hamiltonian_energy(N,L,mass,boundary(model),ptr,count)) return;
    return read(engine,ptr,1)[0];
  } finally {
    engine.release(ptr,count);
  }
}
