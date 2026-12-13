import { bootEngine } from '../../engine/boot.js';
import { solveSpectrum } from './solver.js';

self.onmessage = async ({ data }) => {
  try {
    await bootEngine();
    const result = solveSpectrum(data, progress => self.postMessage({ progress }));
    self.postMessage({ result }, result.states.map(s => s.values.buffer));
  } catch (error) {
    self.postMessage({ error: error.message });
  }
};
