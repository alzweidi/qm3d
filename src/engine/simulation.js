import { activeEngine } from './runtime.js';
import { MODEL_SIZE, writeModel } from './fields.js';

const header = MODEL_SIZE + 8;
const buffers = new WeakMap();

function workspace(engine, count) {
  const cached = buffers.get(engine.memory);
  if (cached?.count === count) return cached.ptr;
  if (cached) {
    engine.release(cached.ptr, cached.count);
    buffers.delete(engine.memory);
  }
  const ptr = engine.alloc(count);
  if (ptr) buffers.set(engine.memory, { ptr, count });
  return ptr;
}

// an edited wave or a restored frame may share both arrays and time with the last call.
// import it once per batch. only publish a result after the complete batch succeeds.
export function withBatches(solver, coord, length, { model, dt, mass, order, width, strength }, endpoint) {
  const n = coord.length, size = n**3, dx = length/n, start = -length/2 + dx/2;
  const settings = new Float64Array(header);
  const supported = n >= 2 && n <= 128 && !(n & (n - 1)) &&
    coord.every((v, i) => v === start + i*dx) && writeModel(settings, model);
  const layer = n >= 4 && width*n > 0.5 && strength > 0;
  settings.set([length, dt, mass, order, layer ? Math.min(width, 0.5) : 0, layer ? strength : 0,
    Number(!!model.hardWall)], MODEL_SIZE);
  const count = header + (solver.dynamic ? 3 : 2)*size;
  let stagedReal, stagedImaginary;

  function advance(real, imaginary, time, steps) {
    if (!Number.isSafeInteger(steps) || steps < 0 || steps > 8192) throw new RangeError('invalid step count');
    if (!steps) return time;
    if (real.length !== size || imaginary.length !== size ||
        !ArrayBuffer.isView(real) || !ArrayBuffer.isView(imaginary) ||
        (real.buffer === imaginary.buffer && real.byteOffset < imaginary.byteOffset + imaginary.byteLength &&
         imaginary.byteOffset < real.byteOffset + real.byteLength)) {
      throw new RangeError('expected two separate wave planes of grid size');
    }
    const engine = activeEngine();
    if (supported && engine?.evolve) {
      const ptr = workspace(engine, count);
      if (!ptr) throw new Error('could not allocate simulation buffers');
      const data = new Float64Array(engine.memory.buffer, ptr, count);
      settings[header - 1] = time;
      data.set(settings);
      data.set(real, header);
      data.set(imaginary, header + size);
      const status = engine.evolve(n, steps, ptr, count);
      if (status === 0) {
        const out = new Float64Array(engine.memory.buffer, ptr, count);
        real.set(out.subarray(header, header + size));
        imaginary.set(out.subarray(header + size, header + 2*size));
        const end = out[header - 1];
        if (solver.dynamic) endpoint(end, out.subarray(header + 2*size));
        return end;
      }
      if (status !== -3) throw new Error('invalid simulation buffer');
      const message = new Float64Array(engine.memory.buffer, ptr, header);
      throw new RangeError(String.fromCodePoint(...message.subarray(0, message.indexOf(0))));
    }
    // a later midpoint or endpoint can fail even after several valid steps.
    stagedReal ??= new Float64Array(size);
    stagedImaginary ??= new Float64Array(size);
    stagedReal.set(real);
    stagedImaginary.set(imaginary);
    for (let j = 0; j < size; j++) {
      if (!Number.isFinite(stagedReal[j]**2 + stagedImaginary[j]**2)) throw new RangeError('non-finite wave density');
    }
    for (let i = 0; i < steps; i++) {
      const end = time + dt;
      if (!Number.isFinite(end) || end === time ||
          (solver.dynamic && (time + dt/2 === time || time + dt/2 === end))) {
        throw new RangeError('time step outside representable range');
      }
      time = solver.step(stagedReal, stagedImaginary, time, i === 0);
      for (let j = 0; j < size; j++) {
        if (!Number.isFinite(stagedReal[j]) || !Number.isFinite(stagedImaginary[j])) {
          throw new RangeError('non-finite wave after propagation');
        }
      }
    }
    real.set(stagedReal);
    imaginary.set(stagedImaginary);
    if (solver.dynamic) endpoint(time);
    return time;
  }
  return { ...solver, step: (a, b, t) => advance(a, b, t, 1), advance };
}
