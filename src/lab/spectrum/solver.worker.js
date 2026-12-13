import { solveSpectrum } from './solver.js';

self.onmessage = ({ data }) => {
  try {
    const result = solveSpectrum(data, progress => self.postMessage({ progress }));
    self.postMessage({ result }, result.states.map(s => s.values.buffer));
  } catch (error) {
    self.postMessage({ error: error.message });
  }
};
