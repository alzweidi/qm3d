import { timeStep } from '../physics/quantum.js';

// One reusable workspace per thread. A propagation call is synchronous and
// copies out before any other solver can reuse the scratch space.
let engine;
let scratch;
export function installEngine(wasm) {
  if (scratch) engine.release(scratch.ptr, scratch.count);
  scratch = null;
  engine = wasm;
}

export function periodicBackend(n) {
  return engine && n >= 2 && n <= 64 && !(n & (n-1)) ? 'rust / wasm' : 'javascript';
}

function workspace(count) {
  if (scratch?.count !== count) {
    if (scratch) engine.release(scratch.ptr,scratch.count);
    scratch = null;
    const ptr = engine.alloc(count);
    if (!ptr) throw new Error('could not allocate grid buffers');
    scratch = { ptr, count };
  }
}

export function confinedStep(real,imaginary,n,axis,lambda,mask,cap) {
  if (periodicBackend(n) === 'javascript') return false;
  const size = n**3, count = 4*size;
  if (real.length !== size || imaginary.length !== size || mask.length !== size || (cap && cap.length !== size)) {
    throw new RangeError('hard-wall grid has the wrong length');
  }
  workspace(count);
  const { ptr } = scratch;
  const data = new Float64Array(engine.memory.buffer, ptr, count);
  data.set(real);
  data.set(imaginary, size);
  data.set(mask, 2*size);
  if (cap) data.set(cap, 3*size);
  else data.fill(1, 3*size);
  if (engine.confined(n,axis,lambda,ptr,count) !== 0) throw new Error('invalid hard-wall propagation result');
  real.set(new Float64Array(engine.memory.buffer,ptr,size));
  imaginary.set(new Float64Array(engine.memory.buffer,ptr+8*size,size));
  return true;
}

export function periodicStep(real, imaginary, kick, drift, n, re, im, reuse = false) {
  if (periodicBackend(n) === 'javascript') return timeStep(real,imaginary,kick,drift,n,re,im);
  const size = n**3;
  if (real.length !== size || imaginary.length !== size || kick.length !== 2*size || drift.length !== 2*size) {
    throw new RangeError('periodic wave or phase grid has the wrong length');
  }
  const count = 6*size;
  workspace(count);
  const { ptr } = scratch;
  const data = new Float64Array(engine.memory.buffer, ptr, count);
  data.set(real);
  data.set(imaginary, size);
  // Only the solver may promise that both factors are immutable. Driven
  // kicks are regenerated in place, so they must be copied at every step.
  if (!reuse || scratch.kick !== kick) data.set(kick, 2*size);
  if (!reuse || scratch.drift !== drift) data.set(drift, 4*size);
  scratch.kick = reuse ? kick : null;
  scratch.drift = reuse ? drift : null;
  if (engine.periodic(n,ptr,count) !== 0) throw new Error('invalid rust propagation result');
  // The real and imaginary arrays remain unmodified if the solver fails.
  real.set(new Float64Array(engine.memory.buffer,ptr,size));
  imaginary.set(new Float64Array(engine.memory.buffer,ptr+8*size,size));
}
