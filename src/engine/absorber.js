import { activeEngine } from './runtime.js';

export function absorberTrial({ N, L, mass, dt }, mode) {
  const engine = activeEngine();
  if (!engine?.absorber_trial || !Number.isInteger(N) || N < 4 || N > 128 || (N & (N-1))) return;
  return (width, strength) => {
    const ptr = engine.alloc(5);
    if (!ptr) throw new Error('could not allocate absorber trial');
    try {
      const values = new Float64Array(engine.memory.buffer, ptr, 5);
      values.set([L, mass, dt, width, strength]);
      if (engine.absorber_trial(N, mode, ptr) !== 0) throw new RangeError('invalid absorber trial');
      const [backward, forward, ambiguous] = new Float64Array(engine.memory.buffer, ptr, 3);
      return { backward, forward, ambiguous };
    } finally {
      engine.release(ptr, 5);
    }
  };
}
