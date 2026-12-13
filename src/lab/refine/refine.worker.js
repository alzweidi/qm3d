import { loadEngine } from '../../engine/wasm.js';
import { runGrid, grids } from './model.js';

self.onmessage = async ({ data }) => {
  try {
    const engine = await loadEngine();
    const { openings, max, verify } = data;
    for (const n of grids.filter(n => n <= max)) {
      self.postMessage({ status:n + '³' });
      const base = runGrid(engine,{ openings,n });
      if (verify) {
        self.postMessage({ status:n + '³ · half step' });
        const fine = runGrid(engine,{ openings,n,half:true });
        self.postMessage({ row:{ ...fine, coarse:base } });
      } else self.postMessage({ row:base });
    }
    self.postMessage({ done:true });
  } catch (error) {
    self.postMessage({ error:error.message });
  }
};
