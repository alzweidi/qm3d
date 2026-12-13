import { activeEngine } from './runtime.js';
import { MODEL_SIZE, writeModel } from './fields.js';

export function rustProbe({ N, L, model, dt, time, real, imaginary }) {
  const wasm = activeEngine();
  if (!wasm?.probe_field || N<2 || N>128 || real.length!==N**3 || imaginary.length!==N**3) return;
  const count=MODEL_SIZE+2*N**3;
  const ptr=wasm.alloc(count);
  if (!ptr) return;
  try {
    const input=new Float64Array(wasm.memory.buffer,ptr,count);
    if (!writeModel(input,model)) return;
    input.set(real,MODEL_SIZE);
    input.set(imaginary,MODEL_SIZE+N**3);
    if (wasm.probe_field(N,L,dt,time,ptr,count)) return;
    const [sampleTime,cubes,invalid,peak,rms,suspect]=new Float64Array(wasm.memory.buffer,ptr,6);
    return { sampleTime, count:cubes, invalid, peak, rms:rms<0 ? null : rms, suspect:!!suspect };
  } finally {
    wasm.release(ptr,count);
  }
}
