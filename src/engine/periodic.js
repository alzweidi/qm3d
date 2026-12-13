import { engine, setEngine } from './runtime.js';
import { timeStep } from '../physics/quantum.js';

// each thread reuses one buffer. synchronous calls copy the result out before the next step.
let scratch;
export function installEngine(wasm) {
  if (scratch) engine.release(scratch.ptr, scratch.count);
  scratch = null;
  setEngine(wasm);
}

export function periodicBackend(n) {
  return engine && n >= 2 && n <= 128 && !(n & (n-1)) ? 'rust / wasm' : 'javascript';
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
  // driven kicks change in place. reuse only when the solver guarantees both factors are fixed.
  if (!reuse || scratch.kick !== kick) data.set(kick, 2*size);
  if (!reuse || scratch.drift !== drift) data.set(drift, 4*size);
  scratch.kick = reuse ? kick : null;
  scratch.drift = reuse ? drift : null;
  if (engine.periodic(n,ptr,count) !== 0) throw new Error('invalid rust propagation result');
  // copy back only on success
  real.set(new Float64Array(engine.memory.buffer,ptr,size));
  imaginary.set(new Float64Array(engine.memory.buffer,ptr+8*size,size));
}
